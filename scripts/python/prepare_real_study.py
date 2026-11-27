"""Recreate the six-sample Ubi4/Ctrl teaching subset from a pinned DEP data snapshot."""
from pathlib import Path
import hashlib,json,urllib.request
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
COMMIT='5e854380f98ce97dbc8cc7c860b44f2d9c2fa642'
def main():
    import pyreadr # Required only to recreate inputs; no R installation is needed.
    cache=ROOT/'source/dep';cache.mkdir(parents=True,exist_ok=True)
    records=[];objects={}
    for name in ['UbiLength','UbiLength_ExpDesign']:
        url=f'https://raw.githubusercontent.com/bioc/DEP/{COMMIT}/data/{name}.rda'
        dest=cache/f'{name}.rda'
        if not dest.exists():
            with urllib.request.urlopen(url,timeout=60) as response: dest.write_bytes(response.read())
        digest=hashlib.sha256(dest.read_bytes()).hexdigest()
        expected={'UbiLength': '8452e42419c79e3f299aad0dafccaacab8a60e5395e46f7dde7ef6f79b09605c','UbiLength_ExpDesign':'0a9f9ac38949822454c31d5c101c1abf8ec4bf689387161f126ec44fcafdc3ee'}[name]
        if digest!=expected:raise ValueError(f'Source checksum mismatch: {name}')
        records.append({'file':name+'.rda','url':url,'sha256':digest})
        objects[name]=pyreadr.read_r(str(dest))[name]
    raw=objects['UbiLength'];des=objects['UbiLength_ExpDesign'];d=ROOT/'data/ubiquitin';d.mkdir(parents=True,exist_ok=True)
    bad=(raw[['Reverse','Potential.contaminant','Only.identified.by.site']].fillna('')=='+').any(axis=1)
    audit=pd.DataFrame({'source_row':range(1,len(raw)+1),'protein_ids':raw['Protein.IDs'],'exclude_flag':bad})
    for c in ['Reverse','Potential.contaminant','Only.identified.by.site']:audit[c]=raw[c]
    audit.to_csv(d/'source-filter-audit.tsv',sep='\t',index=False)
    clean=raw.loc[~bad].copy()
    # Stable source-row IDs preserve complete protein groups without collapsing ambiguous gene symbols.
    clean['protein_id']=[f'UBI{i+1:05d}' for i in clean.index]
    des=des[des.condition.isin(['Ctrl','Ubi4'])].copy().sort_values(['condition','replicate'])
    ids=des.label.tolist();a=clean[['LFQ.intensity.'+s for s in ids]].copy();a.columns=ids
    a=a.mask(a==0);a.index=pd.Index(clean.protein_id,name='protein_id');a.to_csv(d/'protein-abundance.tsv',sep='\t',na_rep='NA')
    pd.DataFrame({'sample_id':ids,'group':des.condition.tolist(),'experimental_replicate':des.replicate.astype(int).tolist()}).to_csv(d/'sample-metadata.tsv',sep='\t',index=False)
    pd.DataFrame({'protein_id':clean.protein_id,'gene_symbol':clean['Gene.names'].fillna(''),'source_protein_ids':clean['Protein.IDs'],'description':clean['Protein.names'],'source_row':clean.index+1}).to_csv(d/'protein-annotation.tsv',sep='\t',index=False)
    meta={'title':'Ubiquitin affinity enrichment: Ubi4 versus Ctrl','input_scale':'linear','zero_is_missing':False,'normalization':'none','numerator':'Ubi4','denominator':'Ctrl','design':'independent','replicate_type':'experimental replicates; biological independence not established by DEP design table','inference_scope':'Exploratory Welch analysis conditional on independent replicates; not confirmatory biological inference','min_per_group':2,'fdr':.05,'effect_threshold':1,'source':'DEP UbiLength; Zhang et al. 2017; PXD004185','prior_normalization':'MaxQuant LFQ; no further centering in primary analysis','source_commit':COMMIT,'source_rows':len(raw),'excluded_flagged':int(bad.sum())}
    (d/'study-metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    prov=ROOT/'data/provenance/ubiquitin';prov.mkdir(parents=True,exist_ok=True)
    (prov/'source-record.json').write_text(json.dumps({'retrieved':'2026-11-27','sources':records,'prepared_proteins':len(a),'samples':ids,'selection':'All unflagged source protein groups; Ctrl and Ubi4 only; source zeros to missing; no intensity-based selection','terms':'DEP package Artistic-2.0; cite the original study and DEP; source provenance retained'},indent=2)+'\n')
    print(f'Prepared {len(a)} protein groups, six samples; excluded {bad.sum()} flagged source rows.')
if __name__=='__main__':main()
