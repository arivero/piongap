"""Independent longer-run check of the sign of the three z=2 differences.

Uses two supplied compiled programs and temporary binary files. All seeds
and lengths below are distinct from the main measurements. The results
are reported separately and never used in the registered step.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from measure import blocked,fit as cluster_fit,integrated_time
from run import PLAN as ZERO
from volume_fit import fit as source_fit
from volumes import PLAN as FIELD

HERE = Path(__file__).resolve().parent
RESULTS = HERE/"crosscheck.json"
N=65536
CHAINS=4
BURN=1024
BASE=821314000


def draw(program,d,chain,positive,directory):
    pos=next(i for i in FIELD if i[:2]==(d,2))
    l=pos[1]*pos[2]
    neg=next(i for i in ZERO if i[:2]==(d,l))
    seed=BASE+1000*d+100*int(positive)+chain
    location=directory/str(seed)
    if positive:
        parameters=(d,l,pos[3],pos[4],seed,chain%2,max(3,pos[2]),BURN,N)
    else:
        parameters=(d,l,neg[2],seed,chain%2,neg[3],1,BURN,N)
    subprocess.run([program,*map(str,parameters),location],check=True)
    data=np.fromfile(location,dtype=np.float64).reshape(N,10 if positive else 6)
    assert np.isfinite(data).all() and data[:,-1].max()<1.e-8
    return data[:,:9 if positive else 4]


def fit_replica(d,positive,data):
    if positive:
        item=next(i for i in FIELD if i[:2]==(d,2))
        central,influence,wt,_=source_fit(data,(*item[:-1],N))
        idx=[0,1,4,5,11]
    else:
        item=next(i for i in ZERO if i[:2]==(d,16 if d==2 else 8))
        central,influence,wt,_=cluster_fit(data,(*item[:-1],N))
        idx=[0,1,2,3,7]
    se={str(b):blocked(influence,b)[idx].tolist() for b in (64,128,256,512)}
    return dict(central=central[idx].tolist(),errors=se,ess_fraction=1/np.mean(wt**2),
                tau_R=[integrated_time(v[:,idx[2]]) for v in influence])


def run(cluster,source,workers):
    out={"chains":CHAINS,"records":N,"burn":BURN,"base_seed":BASE,
         "columns":["beta","h","R","g4","longitudinal_ratio"],"results":{}}
    with TemporaryDirectory() as work,ThreadPoolExecutor(workers) as pool:
        for d in (2,3,4):
            pair={}
            for positive,program in ((False,cluster),(True,source)):
                futures=[pool.submit(draw,program,d,chain,positive,Path(work))
                         for chain in range(CHAINS)]
                data=np.stack([f.result() for f in futures])
                tag="source" if positive else "cluster"
                pair[tag]=fit_replica(d,positive,data)
                print(d,tag,"sampled and retuned",flush=True)
            out["results"][str(d)]=pair
    return out


def show(out):
    for d,pair in out["results"].items():
        readings=[]
        for tag in ("cluster","source"):
            a=pair[tag]
            g,se=a["central"][3],a["errors"]["128"][3]
            readings.append((g,se))
            assert 0<g<3*2**int(d)/4
            print(f"D{d} {tag:7} g4={g:.7f} +- {se:.7f}")
        (x,s),(y,t)=readings
        print(f"  source minus cluster {y-x:+.7f} +- {np.hypot(s,t):.7f} "
              f"pull {(y-x)/np.hypot(s,t):+.3f}")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cluster",type=Path)
    parser.add_argument("--source",type=Path)
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if args.cluster and args.source:
        data=run(args.cluster.resolve(),args.source.resolve(),args.workers)
        if args.output:
            args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    elif not args.cluster and not args.source:
        data=json.loads(RESULTS.read_text())
    else:
        parser.error("Provide both programs or neither")
    show(data)
