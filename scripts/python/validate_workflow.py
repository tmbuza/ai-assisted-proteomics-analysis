"""Validate saved results against SciPy APIs and exercise invalid input protections."""
from pathlib import Path
import json,shutil,tempfile,warnings
import numpy as np
import pandas as pd
from scipy import stats
from common import ROOT,load_data,sha

def main():
    checks={}
    for name in ['synthetic','ubiquitin']:
        d=ROOT/'data'/name;t=ROOT/'results'/name/'tables';raw,log,m,cfg,ann=load_data(d)
        norm=pd.read_csv(t/'normalized-abundance.tsv',sep='\t',index_col=0)
        result=pd.read_csv(t/'differential-abundance.tsv',sep='\t',index_col=0)
        assert norm.isna().equals(log.isna()),'Missingness changed'
        a=norm.loc[:,m.group==cfg['numerator']];b=norm.loc[:,m.group==cfg['denominator']]
        keep=result.status=='tested'
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            reference=stats.ttest_ind(a.loc[keep],b.loc[keep],axis=1,equal_var=False,nan_policy='omit')
        np.testing.assert_allclose(reference.pvalue,result.loc[keep,'p_value'],rtol=1e-8,atol=1e-14)
        np.testing.assert_allclose(reference.statistic,result.loc[keep,'t_statistic'],rtol=1e-8,atol=1e-12)
        np.testing.assert_allclose(reference.df,result.loc[keep,'degrees_freedom'],rtol=1e-8)
        ci=reference.confidence_interval();np.testing.assert_allclose(ci.low,result.loc[keep,'ci_low'],rtol=1e-8,atol=1e-10);np.testing.assert_allclose(ci.high,result.loc[keep,'ci_high'],rtol=1e-8,atol=1e-10)
        np.testing.assert_allclose(stats.false_discovery_control(reference.pvalue),result.loc[keep,'q_value'],rtol=1e-8,atol=1e-12)
        summary=json.loads((t/'analysis-summary.json').read_text());assert summary['tested']==keep.sum();assert summary['highlighted']==result.highlight.sum()
        record=json.loads((t/'run-record.json').read_text())
        for f,h in record['input_sha256'].items():assert sha(d/f)==h
        complete=pd.read_csv(t/'pca-input.tsv',sep='\t',index_col=0);assert not complete.isna().any().any()
        centered=complete.to_numpy().T-complete.mean(axis=1).to_numpy()
        singular=np.linalg.svd(centered,compute_uv=False);expected=singular[:2]**2/(singular**2).sum()
        np.testing.assert_allclose(expected,summary['pca_variance'],rtol=1e-8)
        assert len(list((t.parent/'figures').glob('*.png')))==14
        checks[name]={'all_welch_tests_checked':int(keep.sum()),'BH_family_checked':True,'nominal_intervals_checked':True,'pca_variance_checked':True,'missingness_preserved':True,'input_hashes_checked':True,'png_figures':14}
    # Deliberate malformed copies: reject rather than silently reinterpret them.
    cases=[]
    def expect_failure(label,mutator):
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)/'data';shutil.copytree(ROOT/'data/synthetic',d);mutator(d)
            try:load_data(d)
            except (ValueError,TypeError):cases.append(label)
            else:raise AssertionError('Invalid input accepted: '+label)
    def metadata(d,fn):
        f=d/'study-metadata.json';x=json.loads(f.read_text());fn(x);f.write_text(json.dumps(x))
    expect_failure('unsupported paired design',lambda d:metadata(d,lambda c:c.update(design='paired')))
    expect_failure('undeclared input scale',lambda d:metadata(d,lambda c:c.update(input_scale='unknown')))
    def duplicate(d):
        f=d/'sample-metadata.tsv';x=pd.read_csv(f,sep='\t');x.loc[1,'sample_id']=x.loc[0,'sample_id'];x.to_csv(f,sep='\t',index=False)
    expect_failure('duplicate sample',duplicate)
    def negative(d):
        f=d/'protein-abundance.tsv';x=pd.read_csv(f,sep='\t');x.iloc[0,1]=-1;x.to_csv(f,sep='\t',index=False)
    expect_failure('negative linear intensity',negative)
    def infinite(d):
        f=d/'protein-abundance.tsv';x=pd.read_csv(f,sep='\t');x.iloc[0,1]=np.inf;x.to_csv(f,sep='\t',index=False)
    expect_failure('infinite intensity',infinite)
    def batch(d):
        f=d/'sample-metadata.tsv';x=pd.read_csv(f,sep='\t');x['batch']=['B1']*8+['B2']*8;x.to_csv(f,sep='\t',index=False)
    expect_failure('multiple/confounded batches',batch)
    def subject(d):
        f=d/'sample-metadata.tsv';x=pd.read_csv(f,sep='\t');x['subject_id']=['P1']*16;x.to_csv(f,sep='\t',index=False)
    expect_failure('repeated subjects',subject)
    checks['invalid_inputs_rejected']=cases
    dest=ROOT/'data/provenance/workflow-validation.json';dest.write_text(json.dumps(checks,indent=2)+'\n');print(json.dumps(checks,indent=2))
if __name__=='__main__':main()
