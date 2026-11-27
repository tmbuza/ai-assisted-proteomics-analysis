"""Input contract, explicit preprocessing, and observed-value Welch inference."""
from pathlib import Path
import csv,hashlib,json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
ROOT=Path(__file__).resolve().parents[2]
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def load_data(folder):
    d=Path(folder)
    with open(d/'protein-abundance.tsv',newline='') as f: header=next(csv.reader(f,delimiter='\t'))
    if header[0]!='protein_id' or len(set(header))!=len(header):raise ValueError('First column must be protein_id; duplicate sample headers are forbidden.')
    a=pd.read_csv(d/'protein-abundance.tsv',sep='\t',index_col=0)
    m=pd.read_csv(d/'sample-metadata.tsv',sep='\t',dtype=str)
    cfg=json.loads((d/'study-metadata.json').read_text())
    if a.empty or a.index.hasnans or a.index.duplicated().any() or any(str(i).strip()=='' for i in a.index):raise ValueError('Empty or duplicate protein identifiers.')
    if not {'sample_id','group'}.issubset(m):raise ValueError('Metadata needs sample_id and group.')
    if m[['sample_id','group']].isna().any().any() or m.sample_id.duplicated().any():raise ValueError('Missing or duplicate metadata identifiers.')
    if set(a.columns)!=set(m.sample_id):raise ValueError('Sample identifiers do not match.')
    a=a.apply(pd.to_numeric,errors='raise');m=m.set_index('sample_id').loc[a.columns]
    if np.isinf(a.to_numpy()).any():raise ValueError('Infinite measurements are forbidden.')
    if cfg.get('input_scale') not in ['linear','log2']:raise ValueError('Declare input_scale as linear or log2.')
    if cfg.get('normalization') not in ['none','median']:raise ValueError('Declare normalization as none or median.')
    if type(cfg.get('zero_is_missing')) is not bool:raise ValueError('Explicit zero_is_missing true/false required.')
    if cfg.get('design')!='independent':raise ValueError('This workflow only supports independent, unpaired two-group designs.')
    if {'subject_id','batch'} & set(m):
        if 'subject_id' in m and m.subject_id.duplicated().any():raise ValueError('Repeated subjects require a paired/repeated-measures model.')
        if 'batch' in m and m.batch.nunique()>1:raise ValueError('Multiple batches need a reviewed covariate model; this simple workflow refuses them.')
    if 'biological_replicate' in m and m.biological_replicate.duplicated().any():raise ValueError('Technical replicates must not be counted as independent biological replicates.')
    if cfg.get('numerator')==cfg.get('denominator') or len(set(m.group))!=2 or set(m.group)!={cfg.get('numerator'),cfg.get('denominator')}:raise ValueError('Exactly the two declared groups are required.')
    minimum=cfg.get('min_per_group')
    if not isinstance(minimum,int) or isinstance(minimum,bool) or minimum<2:raise ValueError('min_per_group must be an integer >=2.')
    if m.group.value_counts().min()<minimum:raise ValueError('Insufficient group replicates for the declared threshold.')
    if not 0<cfg.get('fdr',0)<1 or not cfg.get('effect_threshold',-1)>=0:raise ValueError('Invalid FDR or effect threshold.')
    if cfg['input_scale']=='linear':
        if (a<0).any().any():raise ValueError('Linear intensities cannot be negative.')
        if cfg['zero_is_missing']:a=a.mask(a==0)
        elif (a==0).any().any():raise ValueError('Zeros cannot be logged; declare and justify their meaning.')
        log=np.log2(a)
    else:
        if cfg['zero_is_missing']:raise ValueError('zero_is_missing is only supported for linear input.')
        log=a.copy()
    if log.notna().sum().min()<2:raise ValueError('A sample has fewer than two observed proteins.')
    ann=pd.read_csv(d/'protein-annotation.tsv',sep='\t',dtype=str).fillna('') if (d/'protein-annotation.tsv').exists() else pd.DataFrame({'protein_id':a.index,'gene_symbol':a.index})
    if ann.protein_id.duplicated().any() or set(ann.protein_id)!=set(a.index):raise ValueError('Annotation identifiers must match abundances exactly.')
    if 'gene_symbol' not in ann:ann['gene_symbol']=ann.protein_id
    ann=ann.set_index('protein_id').loc[a.index]
    return a,log,m,cfg,ann

def normalize(log,method,mask):
    if not mask.any():raise ValueError('No proteins meet the per-group coverage threshold.')
    offsets=log.loc[mask].median(axis=0) if method=='median' else pd.Series(0.,index=log.columns)
    if method=='median':offsets=offsets-offsets.median()
    return log.subtract(offsets,axis=1),offsets

def fit(log,m,cfg):
    left=log.loc[:,m.group==cfg['numerator']];right=log.loc[:,m.group==cfg['denominator']]
    n1=left.count(axis=1);n0=right.count(axis=1)
    v1=left.var(axis=1,ddof=1);v0=right.var(axis=1,ddof=1)
    se2=v1/n1+v0/n0
    out=pd.DataFrame({'n_numerator':n1,'n_denominator':n0,'mean_numerator':left.mean(axis=1),'mean_denominator':right.mean(axis=1),'mean_log2':log.mean(axis=1)})
    out['log2_fold_change']=out.mean_numerator-out.mean_denominator
    eligible=(n1>=cfg['min_per_group'])&(n0>=cfg['min_per_group'])
    valid=eligible & (se2>0)&np.isfinite(se2)
    out['status']=np.where(~eligible,'insufficient_observations',np.where(valid,'tested','zero_or_invalid_variance'))
    out['standard_error']=np.sqrt(se2)
    df=se2**2/((v1/n1)**2/(n1-1)+(v0/n0)**2/(n0-1))
    out['degrees_freedom']=df.where(valid)
    t=(out.log2_fold_change/np.sqrt(se2)).where(valid)
    out['t_statistic']=t
    out['p_value']=np.where(valid,2*stats.t.sf(abs(t),df),np.nan)
    out['ci_low']=np.where(valid,out.log2_fold_change-stats.t.ppf(.975,df)*np.sqrt(se2),np.nan)
    out['ci_high']=np.where(valid,out.log2_fold_change+stats.t.ppf(.975,df)*np.sqrt(se2),np.nan)
    out['q_value']=np.nan
    if valid.any():out.loc[valid,'q_value']=multipletests(out.loc[valid,'p_value'],method='fdr_bh')[1]
    out['fdr_pass']=out.q_value.le(cfg['fdr'])
    out['highlight']=out.fdr_pass & out.log2_fold_change.abs().ge(cfg['effect_threshold'])
    return out
