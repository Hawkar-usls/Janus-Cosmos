"""Uniform Marching Squares/Cubes vs adaptive sampling with identical cell extractor."""
import itertools,json,math
from pathlib import Path
from statistics import mean
import numpy as np
from scipy.spatial import cKDTree
from skimage.measure import find_contours,marching_cubes
def field(p,case,dim):
    v=np.asarray(p);r=np.linalg.norm(v)
    if case=="GAP" and v[0]>.05 and abs(v[1])<.32:return None
    if case=="HIDDEN":return float(min(r-.52,np.linalg.norm(v-np.array([.78]+[.67]*(dim-1)))-.095))
    if case=="SHELL":return float(abs(r-.60)-.10)
    return float(r-.66)
def reference(case,dim):
    # Dense deterministic reference points, never used by sampling algorithms.
    if dim==2:
        t=np.linspace(0,2*np.pi,720,endpoint=False);u=np.stack([np.cos(t),np.sin(t)],axis=1)
    else:
        k=np.arange(2500);z=1-2*(k+.5)/len(k);phi=k*np.pi*(3-math.sqrt(5));v=np.sqrt(1-z*z);u=np.stack([v*np.cos(phi),v*np.sin(phi),z],axis=1)
    if case=="SHELL":p=np.concatenate([.5*u,.7*u])
    elif case=="HIDDEN":p=np.concatenate([.52*u,.095*u+np.array([.78]+[.67]*(dim-1))])
    else:p=.66*u
    return np.array([v for v in p if field(v,case,dim) is not None])
def corners(lo,step):
    return [tuple(a+step*b for a,b in zip(lo,bit)) for bit in itertools.product((0,1),repeat=len(lo))]
def cells(n,dim):
    s=64//(n-1)
    return [(tuple(k*s for k in idx),s) for idx in itertools.product(range(n-1),repeat=dim)]
def run(case,dim,budget,method):
    cache={};leaves=[];blocked=0; refinements=0
    def val(k):
        if k not in cache:
            if len(cache)>=budget:raise RuntimeError("budget overrun")
            cache[k]=field(np.asarray(k)/32-1,case,dim)
        return cache[k]
    def fill(cell):
        lo,s=cell;return [val(k) for k in corners(lo,s)]
    def crossing(vals):
        return None not in vals and min(vals)<0<max(vals)
    n=(5 if dim==2 else 3) if method=="ADAPTIVE" else (max(x for x in (3,5,9,17,33,65) if x**dim<=budget))
    if n**dim>budget:raise ValueError("initial grid")
    leaves=cells(n,dim)
    for cell in leaves:fill(cell)
    if method=="ADAPTIVE":
        # Prioritize coarsest crossing cell, or observed near-surface same-sign cells.
        queue=[]
        for c in leaves:
            vv=fill(c)
            if crossing(vv):queue.append(c)
        while queue:
            queue.sort(key=lambda c:(-c[1],c[0]));c=queue.pop(0);lo,s=c
            if s<=1:continue
            sub=[(tuple(a+b*s//2 for a,b in zip(lo,bit)),s//2) for bit in itertools.product((0,1),repeat=dim)]
            needed={k for child in sub for k in corners(*child)}-cache.keys()
            if len(cache)+len(needed)>budget:continue
            leaves.remove(c);leaves.extend(sub);refinements+=1
            for child in sub:
                if crossing(fill(child)):queue.append(child)
    points=[]
    for lo,s in leaves:
        vv=fill((lo,s))
        if None in vv:blocked+=1;continue
        if not crossing(vv):continue
        a=np.asarray(vv).reshape((2,)*dim);scale=s/32
        if dim==2:
            verts=[v for c in find_contours(a,0) for v in c]
        else:
            verts=marching_cubes(a,0,allow_degenerate=False,method="lewiner")[0]
        points.extend(np.asarray(verts)*scale+np.asarray(lo)/32-1)
    ref=reference(case,dim)
    if points:
        pts=np.array(points);d=cKDTree(pts).query(ref)[0];r=cKDTree(ref).query(pts)[0]
        metrics=dict(ref_to_mesh_mean=float(d.mean()),mesh_to_ref_mean=float(r.mean()),ref_within_0_1=float(np.mean(d<=.1)))
    else:metrics=dict(ref_to_mesh_mean=None,mesh_to_ref_mean=None,ref_within_0_1=0.)
    return dict(case=case,dimension=dim,method=method,budget=budget,queries=len(cache),vertices=len(points),
                masked_cells_skipped=blocked,refinements=refinements,**metrics,
                topology="UNKNOWN_UNSTITCHED_CELL_PATCHES",physical_admission=False)
def exam():
    return {"schema":"janus.orion.r12.marching.v1","rows":[run(c,d,b,m) for d,bs in [(2,(81,289)),(3,(125,729))]
        for b in bs for c in ("CIRCLE_SPHERE","SHELL","GAP","HIDDEN") for m in ("UNIFORM","ADAPTIVE")],
        "scope":"Identical per-cell skimage Marching Squares or Lewiner Marching Cubes; no stitching or watertight topology; missing corners excluded; reference distances use sampled vertices; cap matched, actual query use reported."}
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    r=exam();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r,allow_nan=False))
