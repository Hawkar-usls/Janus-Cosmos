"""R1.21: descriptive L1 intra-DOM raw TDC pair histograms; no geometry transfer."""
import argparse, hashlib, json, zipfile, itertools
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.sparse.csgraph import connected_components
PIN="842dd3605235a6ac98f05d84e7e93605a78799bc53708252131be98f5612b454"
FILE="KM3NeT_00000267_00025291_L1.root"
FP="8cb79892eedc6d01aec743272ec7d8e47e880a8f9114508f7f307a03088a5718"
P=list(itertools.combinations(range(31),2)); PID=np.full((31,31),-1)
for i,(a,b) in enumerate(P):PID[a,b]=i
D=np.arange(-20,21)
def histogram(t,c):
    order=np.argsort(t,kind="stable");t=t[order];c=c[order]
    h=np.zeros((465,41),dtype=np.int64)
    for k in range(1,len(t)):
        d=t[k:]-t[:-k];mask=(d<=20)&(c[k:]!=c[:-k])
        if not np.any(d<=20):break
        a=c[:-k][mask];b=c[k:][mask];dt=d[mask]*np.where(a<b,1,-1)
        np.add.at(h,(PID[np.minimum(a,b),np.maximum(a,b)],dt+20),1)
    return h
def brute(t,c):
    h=np.zeros((465,41),int)
    for i,j in itertools.combinations(range(len(t)),2):
        if c[i]==c[j] or abs(t[i]-t[j])>20:continue
        a,b=sorted([c[i],c[j]]);d=(t[j]-t[i])*(1 if c[i]<c[j] else -1)
        h[PID[a,b],d+20]+=1
    return h
def fields(a,k):
    try:return np.asarray(a[k],dtype=np.int64)
    except (TypeError,KeyError,IndexError):return np.asarray(getattr(a,k),dtype=np.int64)
def main(archive,out,decoded):
    out.mkdir(parents=True,exist_ok=True)
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==PIN
    with zipfile.ZipFile(archive) as z:
        b=z.read(FILE);assert hashlib.sha256(b).hexdigest()==FP
        (out/FILE).write_bytes(b)
        geom=z.read("km3net_offline.detx").decode()
    assert next(l for l in geom.splitlines() if l.strip() and not l.startswith("#")).split()[0]=="44"
    rows=np.loadtxt(decoded,delimiter=',',skiprows=1,dtype=np.int64)
    assert rows.shape==(503333,5) and set(rows[:,0])=={0,1,2}
    order=np.lexsort((rows[:,1],rows[:,0]));rows=rows[order]
    allh=[];slices=[];n=0;checks=0
    for s in range(3):
        slab=rows[rows[:,0]==s]
        cuts=np.r_[0,np.flatnonzero(np.diff(slab[:,1]))+1,len(slab)]
        frames={int(slab[a,1]):slab[a:b,2:] for a,b in zip(cuts[:-1],cuts[1:])}
        hs={};raw=0;accepted=0;rejected=0
        for dom,a in sorted(frames.items()):
            c,t,q=a.T
            assert len(t)==len(c)==len(q)
            raw+=len(t);valid=(c>=0)&(c<=30)&(q>=4)&(q<=255)&(t>=0)&(t<100_000_000)
            rejected+=int((~valid).sum());t=t[valid];c=c[valid];accepted+=len(t)
            h=histogram(t,c);hs[int(dom)]=h
            if checks<30:
                assert np.array_equal(histogram(t[:100],c[:100]),brute(t[:100],c[:100]));checks+=1
        n+=raw;allh.append(hs);summed=sum(hs.values()).sum(axis=0)
        peak=int(summed[abs(D)<=5].sum());tail=int(summed[abs(D)>=15].sum())
        slices.append(dict(index=s,doms=len(hs),raw_hits=raw,accepted_hits=accepted,rejected_hits=rejected,pairs=int(summed.sum()),hist=summed.tolist(),central=peak,sideband=tail,central_to_sideband_density=(peak/11)/(tail/12) if tail else None))
    assert n==503333, f"hit count mismatch: {n}"
    folds=[]
    for s in range(3):
        tr=[allh[i] for i in range(3) if i!=s];te=allh[s];common=set(tr[0])&set(tr[1])&set(te)
        nfull=0;ne=0;support=0;w0=w1=0.;eligible_modules=0;graphs=[]
        for dom in sorted(common):
            a=(tr[0][dom]+tr[1][dom])[:,10:31];b=te[dom][:,10:31]
            na=a.sum(1);nb=b.sum(1);mask=(na>=20)&(nb>=5);adj=np.zeros((31,31),int)
            for j in np.flatnonzero(mask):
                u,v=P[j];adj[u,v]=adj[v,u]=1
            nc,labs=connected_components(adj,directed=False);nfull+=nc==1
            count=0
            for lab in np.unique(labs):
                nodes=np.flatnonzero(labs==lab)
                if len(nodes)<3:continue
                inds=[j for j in np.flatnonzero(mask) if labs[P[j][0]]==lab]
                B=np.zeros((len(inds),len(nodes)));lookup={v:k for k,v in enumerate(nodes)}
                for k,j in enumerate(inds):
                    u,v=P[j];B[k,lookup[u]]=-1;B[k,lookup[v]]=1
                y=(a[inds]@np.arange(-10,11))/na[inds];obs=(b[inds]@np.arange(-10,11))/nb[inds]
                w=np.sqrt(na[inds]);offset=np.linalg.lstsq(B*w[:,None],y*w,rcond=None)[0]
                pred=B@offset
                w0+=float(np.sum(nb[inds]*obs**2));w1+=float(np.sum(nb[inds]*(obs-pred)**2));support+=int(nb[inds].sum());ne+=len(inds);count+=len(inds)
            eligible_modules+=count>0
            graphs.append(dict(dom=dom,eligible_edges=int(mask.sum()),components=int(nc),full_rank=bool(nc==1)))
        folds.append(dict(heldout_slice=s,common_doms=len(common),fully_connected_31_channel=nfull,eligible_modules=eligible_modules,validated_edges=ne,heldout_pair_counts=support,rms_before_ns=float(np.sqrt(w0/support)) if support else None,rms_after_ns=float(np.sqrt(w1/support)) if support else None,graphs=graphs))
    gate=all(x["common_doms"]>0 and x["fully_connected_31_channel"]/x["common_doms"]>=.9 and x["rms_after_ns"] is not None and x["rms_after_ns"]<x["rms_before_ns"] for x in folds)
    report=dict(schema="janus.orion.r121.natural.calibration.v1",source_sha256=FP,raw_hits=n,geometry_detector=44,data_detector=267,geometry_veto=True,brute_force_checks=checks,slices=slices,folds=folds,graph_gate=gate,physical_admission=False,scope="L1-selected raw TDC; central excess is not proof of K40; no correct detector calibration, true clock labels or L0 rate")
    (out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    np.savez_compressed(out/"pair_histograms.npz",**{f"s{s}_dom{dom}":h for s,hs in enumerate(allh) for dom,h in hs.items()})
    print(json.dumps({**report,"folds":[{k:v for k,v in x.items() if k!="graphs"} for x in folds]},allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--decoded",type=Path,required=True);a=p.parse_args();main(a.archive,a.out,a.decoded)
