"""Independent raw-input verification: no imports from the analysis engine."""
import argparse,csv,hashlib,json,math,statistics
from pathlib import Path
from scipy.stats import t as t_distribution

def read(path):
    with open(path,newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('data_dir');ap.add_argument('output_dir');ap.add_argument('protein_id');args=ap.parse_args()
    d=Path(args.data_dir);o=Path(args.output_dir)/'tables';cfg=json.loads((d/'study-metadata.json').read_text());record=json.loads((o/'run-record.json').read_text())
    for name,expected in record['input_sha256'].items():
        if hashlib.sha256((d/name).read_bytes()).hexdigest()!=expected:raise ValueError('Inputs changed since workflow run: '+name)
    samples=read(d/'sample-metadata.tsv');rows=read(d/'protein-abundance.tsv');norm={}
    def value(v):
        if v in ['NA','','NaN','nan']:return None
        x=float(v)
        if cfg['input_scale']=='linear':
            if x==0 and cfg['zero_is_missing']:return None
            return math.log2(x)
        return x
    transformed={r['protein_id']:{s['sample_id']:value(r[s['sample_id']]) for s in samples} for r in rows}
    eligible=[]
    for i,v in transformed.items():
        if all(sum(v[s['sample_id']] is not None for s in samples if s['group']==g)>=cfg['min_per_group'] for g in [cfg['numerator'],cfg['denominator']]):eligible.append(i)
    meds={s['sample_id']:statistics.median([transformed[i][s['sample_id']] for i in eligible if transformed[i][s['sample_id']] is not None]) for s in samples}
    target=statistics.median(meds.values())
    for i,v in transformed.items():norm[i]={s:(x-(meds[s]-target if cfg['normalization']=='median' else 0) if x is not None else None) for s,x in v.items()}
    def calc(i):
        vs=[[norm[i][s['sample_id']] for s in samples if s['group']==g and norm[i][s['sample_id']] is not None] for g in [cfg['numerator'],cfg['denominator']]]
        a,b=vs
        if min(len(a),len(b))<cfg['min_per_group']:return None
        va,vb=statistics.variance(a)/len(a),statistics.variance(b)/len(b)
        if va+vb<=0:return None
        effect=statistics.mean(a)-statistics.mean(b);se=math.sqrt(va+vb);df=(va+vb)**2/(va*va/(len(a)-1)+vb*vb/(len(b)-1));t=effect/se;p=2*t_distribution.sf(abs(t),df);delta=t_distribution.ppf(.975,df)*se
        return dict(log2_fold_change=effect,standard_error=se,degrees_freedom=df,t_statistic=t,p_value=p,ci_low=effect-delta,ci_high=effect+delta,n_numerator=len(a),n_denominator=len(b))
    all_tests={i:calc(i) for i in norm};ordered=sorted([(v['p_value'],i) for i,v in all_tests.items() if v is not None]);m=len(ordered);adjusted={};minimum=1.
    for rank in range(m,0,-1):
        pv,i=ordered[rank-1];minimum=min(minimum,pv*m/rank);adjusted[i]=minimum
    result=all_tests.get(args.protein_id)
    if result is None:raise ValueError('Protein is unknown or not testable; review differential-abundance.tsv status.')
    result['q_value']=adjusted[args.protein_id]
    saved=next(r for r in read(o/'differential-abundance.tsv') if r['protein_id']==args.protein_id)
    for k,v in result.items():
        if not math.isclose(v,float(saved[k]),rel_tol=1e-8,abs_tol=1e-10):raise AssertionError(f'{k}: {v} != {saved[k]}')
    for s,v in norm[args.protein_id].items():
        row=next(r for r in read(o/'normalized-abundance.tsv') if r['protein_id']==args.protein_id)
        if v is not None:assert math.isclose(v,float(row[s]),rel_tol=1e-10,abs_tol=1e-10)
    print('PASS: independently reproduced normalization, observed counts, effect, Welch test, interval and BH correction.')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
