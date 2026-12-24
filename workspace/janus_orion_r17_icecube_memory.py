"""Chronological raw-count retrieval on pinned IC86 seasons; retrospective only."""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
PIN="ab448b21f7fa70232f3e50bfec9387b4811b20cbece5bb99cc54ed9596d70714"
def run(src):
    if hashlib.sha256(src.read_bytes()).hexdigest()!=PIN:raise ValueError("artifact hash")
    with zipfile.ZipFile(src) as z:
        f=np.load(io.BytesIO(z.read("fields.npz")),allow_pickle=False)
    romans=["I","II","III","IV","V","VI","VII","VIII","IX","X","XI"]
    names=[next(n for n in f.files if n.endswith("_IC86_"+r+"_exp.tab")) for r in romans]
    fields=[f[n] for n in names];rows=[]
    for j in range(1,len(fields)):
        a=fields[j];flat=a.ravel();high=flat>np.quantile(flat,.9);low=flat<np.quantile(flat,.1)
        hist=np.stack([rankdata(x.ravel(),method="average").reshape(x.shape)/(x.size+1) for x in fields[:j]])
        prior=hist.mean(axis=0);band=np.broadcast_to(prior.mean(axis=1,keepdims=True),a.shape).ravel()
        for cap in (60,120,240,480):
            for seed in (20261130,20261131,20261132):
                order=np.random.default_rng(seed).permutation(a.size)
                for method,score in [("UNIFORM",None),("DECLINATION_HISTORY",band),("FULL_MAP_HISTORY",prior.ravel())]:
                    if score is None:chosen=order[:cap]
                    else:
                        idx=order[np.argsort(score[order],kind="stable")]
                        chosen=np.r_[idx[:cap//2],idx[-(cap-cap//2):]]
                    rows.append(dict(season=romans[j],budget=cap,seed=seed,method=method,hot=float(high[chosen].sum()/high.sum()) if high.any() else None,cold=float(low[chosen].sum()/low.sum()) if low.any() else None))
    agg={}
    for b in (60,120,240,480):
        agg[str(b)]={m:{k:float(np.mean([r[k] for r in rows if r["budget"]==b and r["method"]==m and r[k] is not None])) for k in ("hot","cold")} for m in ("UNIFORM","DECLINATION_HISTORY","FULL_MAP_HISTORY")}
    return dict(schema="janus.orion.r17.icecube.temporal.descriptive.v1",artifact_sha256=PIN,seasons=names,rows=rows,aggregate=agg,scope="Retrospective chronological same-detector raw counts; not independent blind validation or exposure-corrected anomaly",physical_admission=False)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.write_text(json.dumps(run(a.archive),indent=2,allow_nan=False)+"\n")
