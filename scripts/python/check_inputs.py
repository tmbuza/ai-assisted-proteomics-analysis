import argparse,json
from pathlib import Path
from common import load_data
p=argparse.ArgumentParser();p.add_argument('data_dir');p.add_argument('output_dir',nargs='?');a=p.parse_args()
x,l,m,c,ann=load_data(a.data_dir)
r={'proteins':len(x),'samples':len(m),'groups':m.group.value_counts().to_dict(),'missing_fraction':float(x.isna().to_numpy().mean()),'input_scale':c['input_scale'],'normalization':c['normalization'],'design':c['design'],'inference_scope':c.get('inference_scope','Independent simulated biological replicates')}
if a.output_dir:
 d=Path(a.output_dir);d.mkdir(parents=True,exist_ok=True);(d/'input-checks.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps(r,indent=2))
