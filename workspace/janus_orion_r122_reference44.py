"""R1.22 reference44 diagnostic, never transfer detector offsets."""
import argparse,hashlib,itertools,json,zipfile
from pathlib import Path
import numpy as np
from janus_orion_r121_natural import histogram,brute,P,connected_components
PIN="842dd3605235a6ac98f05d84e7e93605a78799bc53708252131be98f5612b454"
DETX="af3b814cf6937fe6223641f993457bf000d642b652d008392f6ed377ce5d607f"
ROOT="5bd261b2463f1f1c3c52bfd23dd8f2334db2b12a96fee0f30a967897ba391b68"
def main(archive,decoded,out):
    out.mkdir(parents=True,exist_ok=True)
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==PIN
    with zipfile.ZipFile(archive) as z:
        g=z.read("km3net_offline.detx");assert hashlib.sha256(g).hexdigest()==DETX
        assert hashlib.sha256(z.read("km3net_online.root")).hexdigest()==ROOT
    lines=[l.split() for l in g.decode().splitlines() if l.strip() and not l.startswith("#")]
    assert lines[0]==["44","v2"] and float(lines[1][0])<=1573257651<=float(lines[1][1])
    n=int(lines[3][0]);assert n==90
    off={};k=4
    for _ in range(n):
        dom,du,floor,npmt=map(int,lines[k]);assert npmt==31;k+=1
        off[dom]=np.array([float(v[-1]) for v in lines[k:k+31]])
        k+=31
    assert k==len(lines)
    a=np.loadtxt(decoded,delimiter=",",skiprows=1,dtype=np.int64)
    assert a.shape==(147463,5) and set(a[:,0])=={0,1,2}
    allh=[];stats=[];controls=0
    for s in range(3):
        slab=a[a[:,0]==s];hs={};accepted=0
        for dom in np.unique(slab[:,1]):
            c,t,q=slab[slab[:,1]==dom,2:].T
            valid=(c>=0)&(c<=30)&(q>=4)&(q<=255)&(t>=0)&(t<100_000_000)
            t,c=t[valid],c[valid];accepted+=len(t);hs[int(dom)]=histogram(t,c)
            if controls<30:
                assert np.array_equal(histogram(t[:100],c[:100]),brute(t[:100],c[:100]));controls+=1
        stats.append(dict(slice=s,raw=len(slab),accepted=accepted,doms=len(hs),geometry_matched_doms=len(set(hs)&set(off)),pairs=int(sum(x.sum() for x in hs.values()))))
        allh.append(hs)
    folds=[]
    for s in range(3):
        tr=[allh[j] for j in range(3) if j!=s];te=allh[s]
        common=set(tr[0])&set(tr[1])&set(te)&set(off);full=0;eligible=0;support=0;before=after=ref=0.;modules=0
        for dom in sorted(common):
            h=(tr[0][dom]+tr[1][dom])[:,10:31];j=te[dom][:,10:31]
            na=h.sum(1);nb=j.sum(1);mask=(na>=20)&(nb>=5)
            adj=np.zeros((31,31),int)
            for p in np.flatnonzero(mask):
                u,v=P[p];adj[u,v]=adj[v,u]=1
            nc,lab=connected_components(adj,directed=False);full+=nc==1;found=False
            for z in np.unique(lab):
                nodes=np.flatnonzero(lab==z)
                if len(nodes)<3:continue
                inds=[p for p in np.flatnonzero(mask) if lab[P[p][0]]==z]
                B=np.zeros((len(inds),len(nodes)));lookup={v:k for k,v in enumerate(nodes)}
                for k,p in enumerate(inds):
                    u,v=P[p];B[k,lookup[u]]=-1;B[k,lookup[v]]=1
                y=(h[inds]@np.arange(-10,11))/na[inds];obs=(j[inds]@np.arange(-10,11))/nb[inds]
                w=np.sqrt(na[inds]);pred=B@np.linalg.lstsq(B*w[:,None],y*w,rcond=None)[0]
                expected=np.array([off[dom][P[p][0]]-off[dom][P[p][1]] for p in inds])
                before+=float(np.sum(nb[inds]*obs**2));after+=float(np.sum(nb[inds]*(obs-pred)**2));ref+=float(np.sum(nb[inds]*(obs-expected)**2));support+=int(nb[inds].sum());eligible+=len(inds);found=True
            modules+=found
        folds.append(dict(slice=s,common_matched_doms=len(common),full_graphs=full,eligible_modules=modules,validated_edges=eligible,pair_counts=support,rms_raw_ns=float(np.sqrt(before/support)) if support else None,rms_selfcal_ns=float(np.sqrt(after/support)) if support else None,rms_vs_historical_t0_ns=float(np.sqrt(ref/support)) if support else None))
    r=dict(schema="janus.orion.r122.reference44.v1",source=PIN,raw_hits=len(a),brute_force_checks=controls,slices=stats,folds=folds,scope="historical same detector DETX, not run-specific certified truth; no transfer, no standard JCalibrateK40 reproduction",autodidact_training=False,physical_admission=False)
    (out/"result.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print(json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--decoded",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();main(a.archive,a.decoded,a.out)
