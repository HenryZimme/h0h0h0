"""Per-target V/I epoch schedules for HST program 5397 from MAST (raw rootname rows only)."""
import numpy as np, csv
from astroquery.mast import Observations
from astropy.time import Time
from pathlib import Path
OUT=Path(__file__).resolve().parents[1]/'data'/'kp5397'
o=Observations.query_criteria(proposal_id="5397", obs_collection="HST")
o=o[[str(x).startswith('u') and len(str(x))==9 for x in o['obs_id']]]
o.sort('t_min')
o['obs_id','target_name','filters','t_min','t_exptime'].write(OUT/'kp5397_frames.csv',format='csv',overwrite=True)
def epochs(t,sep=0.5):
    ep=[]
    for j in sorted(t):
        if not ep or j-ep[-1]>sep: ep.append(j)
    return np.array(ep)
out=[]
for tg in sorted(set(o['target_name'])):
    s=o[o['target_name']==tg]
    V=epochs(s['t_min'][s['filters']=='F555W']); I=epochs(s['t_min'][s['filters']=='F814W'])
    other=sorted(str(f) for f in set(s['filters'])-{'F555W','F814W'})
    # split into seasons at gaps > 100 d
    seasons=np.split(V,np.where(np.diff(V)>100)[0]+1) if len(V) else []
    for k,ss in enumerate(seasons):
        tt=ss-ss[0]
        print(f"{tg:14s} season{k+1} start {Time(ss[0],format='mjd').iso[:10]} NV={len(ss):2d} T={tt[-1]:5.1f}  t-t0: {' '.join(f'{x:.1f}' for x in tt)}")
    print(f"{'':14s} NI={len(I)} other filters={other} frames={len(s)}")
    out.append(dict(target=tg,nV=len(V),nI=len(I),seasons=len(seasons),first=Time(V[0],format='mjd').iso[:10] if len(V) else '',other=';'.join(other)))
w=csv.DictWriter(open(OUT/'kp5397_summary.csv','w',newline=''),fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
