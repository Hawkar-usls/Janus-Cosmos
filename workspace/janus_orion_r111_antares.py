"""Fixed-coordinate independent ANTARES diagnostic; no physical admission."""
import argparse,csv,hashlib,io,json,math,urllib.parse,urllib.request
from pathlib import Path
import numpy as np
from scipy.stats import binom
TARGETS={"4FGL J1043.2+2408":(160.8052978515625,24.145999908447266),"4FGL J1054.5+2211":(163.62789916992188,22.191299438476562)}
def sep(a,b,r,d):
    a,b,r,d=map(np.deg2rad,(a,b,r,d))
    return np.rad2deg(np.arccos(np.clip(np.sin(b)*np.sin(d)+np.cos(b)*np.cos(d)*np.cos(a-r),-1,1)))
def main(out):
    out.mkdir(parents=True,exist_ok=True)
    query="SELECT id,raj2000,dej2000,n_hits,ang_error,epoch_mjd FROM antares.data"
    url="https://dc.g-vo.org/tap/sync?"+urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=10000,QUERY=query))
    res=dict(schema="janus.orion.r111.antares.fixed.v1",url=url,physical_admission=False,scope="historical ANTARES 2007-2012, not concurrent; conditional uniform RA diagnostic, not detector-calibrated source likelihood")
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"JANUS research"}),timeout=45) as h:raw=h.read(2*1024*1024+1)
        if len(raw)>2*1024*1024:raise ValueError("cap")
        rows=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))));res.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),rows=len(rows))
        if len(rows)!=5921 or len({r["id"] for r in rows})!=5921:raise ValueError("row count or duplicate")
        a=np.array([[float(r[k]) for k in ("raj2000","dej2000","n_hits","ang_error","epoch_mjd")] for r in rows])
        if not np.isfinite(a).all() or np.any(abs(a[:,0])>360) or np.any(abs(a[:,1])>90) or np.any(a[:,3]<0):raise ValueError("invalid data")
        a[:,0]%=360
        rng=np.random.default_rng(2026113011);observed=[];null=np.zeros((9999,2),int);targets=[]
        for r,d in TARGETS.values():observed.append(int(np.sum(sep(a[:,0],a[:,1],r,d)<=1)))
        for k in range(0,len(null),100):
            s=rng.uniform(0,360,(min(100,len(null)-k),len(a)))
            for j,(r,d) in enumerate(TARGETS.values()):null[k:k+len(s),j]=np.sum(sep(s,a[:,1][None,:],r,d)<=1,axis=1)
        stack=np.vstack([observed,null]);mu=stack.mean(0);sd=stack.std(0,ddof=1)
        z=np.divide(stack-mu,sd,out=np.zeros_like(stack,dtype=float),where=sd>0);mx=z.max(1)
        for j,(name,(r,d)) in enumerate(TARGETS.items()):
            dd=sep(a[:,0],a[:,1],r,d);i=int(np.argmin(dd));targets.append(dict(source=name,observed_1deg=observed[j],expected=float(mu[j]),p_upper=float(np.mean(stack[:,j]>=observed[j])),nearest_deg=float(dd[i]),nearest_angular_error_deg=float(a[i,3]),nearest_mjd=float(a[i,4])))
        res.update(status="PARSED",targets=targets,permutations=9999,conditional_max_p=float(np.mean(mx>=mx[0])),mjd_range=[float(a[:,4].min()),float(a[:,4].max())])
        (out/"antares.csv").write_bytes(raw)
    except Exception as e:res.update(status="HOLD",error_type=type(e).__name__,diagnostic=str(e) if isinstance(e,ValueError) else "provider or schema failure")
    (out/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n");print(json.dumps(res,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);main(p.parse_args().out)
