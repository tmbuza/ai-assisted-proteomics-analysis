"""Run an auditable two-group, observed-value proteomics teaching analysis."""
import argparse,json,platform,importlib.metadata
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from common import load_data,normalize,fit,sha
from plots import all_plots

def main():
    ap=argparse.ArgumentParser();ap.add_argument('data_dir');ap.add_argument('output_dir');args=ap.parse_args()
    d=Path(args.data_dir);out=Path(args.output_dir)
    if d.resolve()==out.resolve() or d.resolve() in out.resolve().parents:raise ValueError('Output must be outside the input directory.')
    raw,log,m,cfg,ann=load_data(d)
    coverage=pd.concat([log.loc[:,m.group==g].count(axis=1).rename(g) for g in [cfg['denominator'],cfg['numerator']]],axis=1)
    eligible=coverage.ge(cfg['min_per_group']).all(axis=1)
    norm,offsets=normalize(log,cfg['normalization'],eligible)
    res=fit(norm,m,cfg);other='none' if cfg['normalization']=='median' else 'median'
    alt,alt_offsets=normalize(log,other,eligible);altres=fit(alt,m,cfg)
    sensitivity=pd.DataFrame({'primary_log2_fold_change':res.log2_fold_change,'alternative_log2_fold_change':altres.log2_fold_change,'primary_q_value':res.q_value,'alternative_q_value':altres.q_value,'primary_highlight':res.highlight,'alternative_highlight':altres.highlight})
    qc=pd.DataFrame({'group':m.group,'detected':raw.count(),'missing_fraction':log.isna().mean(),'median_log2_before':log.median(),'median_log2_after':norm.median(),'subtracted_offset':offsets})
    complete=norm.dropna();complete=complete.loc[complete.var(axis=1)>0]
    scores=pd.DataFrame(columns=['PC1','PC2']);variance=np.array([0.,0.]);loadings=pd.DataFrame()
    if len(complete)>=2:
        pc=PCA(n_components=2,svd_solver='full');values=pc.fit_transform(complete.T);scores=pd.DataFrame(values,index=m.index,columns=['PC1','PC2']);variance=pc.explained_variance_ratio_
        loadings=pd.DataFrame(pc.components_.T,index=complete.index,columns=['PC1','PC2'])
    corr=complete.corr() if len(complete)>=2 else pd.DataFrame(np.nan,index=m.index,columns=m.index)
    heat_ids=complete.var(axis=1).sort_values(ascending=False,kind='stable').head(25).index
    heat=complete.loc[heat_ids];heat=heat.sub(heat.mean(axis=1),axis=0).div(heat.std(axis=1),axis=0)
    top=res[res.status=='tested'].sort_values(['q_value','p_value'],kind='stable').head(10)
    tab=out/'tables';fig=out/'figures';tab.mkdir(parents=True,exist_ok=True)
    def save(x,n):x.to_csv(tab/(n+'.tsv'),sep='\t',na_rep='NA',index_label=x.index.name or 'protein_id')
    save(raw,'input-abundance');save(log,'log2-abundance');save(norm,'normalized-abundance');save(res.join(ann),'differential-abundance');save(qc,'sample-qc');save(coverage,'coverage-by-group');save(sensitivity,'normalization-sensitivity');save(heat,'heatmap-display');save(top.join(ann),'top-proteins');save(complete,'pca-input');save(scores,'pca-scores');save(loadings,'pca-loadings');save(corr,'sample-correlation')
    pd.DataFrame({'component':['PC1','PC2'],'variance_fraction':variance}).to_csv(tab/'pca-variance.tsv',sep='\t',index=False)
    pd.DataFrame({'protein_id':log.index,'mean_observed_log2':log.mean(axis=1),'missing_fraction':log.isna().mean(axis=1),'standard_deviation':norm.std(axis=1)}).to_csv(tab/'abundance-missingness.tsv',sep='\t',index=False)
    summary={'title':cfg['title'],'proteins':len(raw),'samples':len(m),'groups':m.group.value_counts().to_dict(),'missing_fraction':float(log.isna().to_numpy().mean()),'coverage_eligible':int(eligible.sum()),'tested':int((res.status=='tested').sum()),'untested':int((res.status!='tested').sum()),'fdr_pass':int(res.fdr_pass.sum()),'highlighted':int(res.highlight.sum()),'higher':int((res.highlight&(res.log2_fold_change>0)).sum()),'lower':int((res.highlight&(res.log2_fold_change<0)).sum()),'complete_variable_proteins':len(complete),'pca_variance':variance.tolist(),'normalization':cfg['normalization'],'alternative_normalization':other,'alternative_highlighted':int(altres.highlight.sum()),'highlighted_overlap':int((res.highlight&altres.highlight).sum()),'contrast':cfg['numerator']+' minus '+cfg['denominator'],'method':'Two-sided Welch t-test on observed log2 values; BH across all valid tests','inference_scope':cfg.get('inference_scope','Independent simulated biological replicates')}
    (tab/'analysis-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (tab/'parameters.json').write_text(json.dumps(cfg,indent=2)+'\n')
    files=list(d.glob('*.tsv'))+[d/'study-metadata.json']
    record={'python':platform.python_version(),'packages':{n:importlib.metadata.version(n) for n in ['numpy','pandas','scipy','statsmodels','scikit-learn','matplotlib','seaborn']},'input_sha256':{f.name:sha(f) for f in files},'script_sha256':{f.name:sha(f) for f in Path(__file__).parent.glob('*.py')},'display':'PNG only; all tested proteins in effect plots; complete proteins only for PCA/correlation; no imputation','normalization_fit':'sample medians among coverage-eligible proteins; target is median of sample medians'}
    (tab/'run-record.json').write_text(json.dumps(record,indent=2)+'\n')
    tag=('SYNTHETIC • fictional proteins' if cfg.get('source','').startswith('Fictional') else ('PUBLISHED • Ubi4 versus Ctrl • exploratory' if cfg.get('source','').startswith('DEP UbiLength') else 'YOUR STUDY • '+cfg['numerator']+' versus '+cfg['denominator']))
    all_plots(fig,tag,raw,log,norm,m,cfg,res,qc,offsets,scores,variance,complete,corr,heat,top,sensitivity,ann)
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
