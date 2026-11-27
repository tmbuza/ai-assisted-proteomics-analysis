"""Generate fictional LFQ-like abundances; the truth table never enters inference."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
def main():
    rng=np.random.default_rng(2711); d=ROOT/'data/synthetic';d.mkdir(parents=True,exist_ok=True)
    n=1200; groups=['Control']*8+['Treatment']*8; ids=[f'S{i+1:02d}' for i in range(16)]
    base=rng.normal(25,2.2,n); effect=np.zeros(n)
    effect[:100]=rng.uniform(1,2.5,100);effect[100:200]=-rng.uniform(1,2.5,100)
    effect[0]=1.55
    sd=rng.uniform(.18,.65,n)
    offsets=np.array([-.4,.15,.25,-.2,.4,0,-.1,.2,.1,-.25,.3,-.15,.35,-.3,.05,-.05])
    x=base[:,None]+effect[:,None]*np.array([0]*8+[1]*8)+rng.normal(size=(n,16))*sd[:,None]+offsets
    missing=rng.random(x.shape)<(.02+.35/(1+np.exp((x-22)*1.4)))
    # Condition-specific dropout for some true changes; sparse nulls teach test eligibility.
    missing[200:230,:]=rng.random((30,16))<.8
    x[missing]=np.nan
    x[0,:]=np.array([24.8,25,25.2,24.9,25.1,25.3,24.7,25,26.4,26.7,26.6,26.5,26.8,26.3,26.7,26.4])+offsets
    proteins=[f'SYN{i+1:05d}' for i in range(n)]
    pd.DataFrame(np.exp2(x),index=pd.Index(proteins,name='protein_id'),columns=ids).to_csv(d/'protein-abundance.tsv',sep='\t',na_rep='NA')
    pd.DataFrame({'sample_id':ids,'group':groups,'biological_replicate':ids}).to_csv(d/'sample-metadata.tsv',sep='\t',index=False)
    pd.DataFrame({'protein_id':proteins,'gene_symbol':proteins,'description':'Fictional protein'}).to_csv(d/'protein-annotation.tsv',sep='\t',index=False)
    pd.DataFrame({'protein_id':proteins,'simulated_log2_effect':effect,'simulation_role':['increased']*100+['decreased']*100+['null']*1000}).to_csv(d/'simulation-truth.tsv',sep='\t',index=False)
    (d/'study-metadata.json').write_text(json.dumps({'title':'Synthetic LFQ-like proteomics','input_scale':'linear','zero_is_missing':False,'normalization':'median','numerator':'Treatment','denominator':'Control','design':'independent','replicate_type':'biological (simulated)','min_per_group':3,'fdr':.05,'effect_threshold':1,'source':'Fictional simulation; seed 2711'},indent=2)+'\n')
    print(f'Created {n} fictional proteins and 16 samples.')
if __name__=='__main__':main()
