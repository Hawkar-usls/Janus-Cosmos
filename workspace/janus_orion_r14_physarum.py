"""ORION R1.3: bounded surface homeostasis on analytic signed-distance fields.
Refinement policies share the same cell extractor, initial grid, sample cache and cap.
No stitched topology, no production or physical authority.
"""
import itertools,json,math,time,tracemalloc
from janus_orion_physarum_donor import TeroNetwork,JonesSwarm
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.spatial import cKDTree
from skimage.measure import find_contours,marching_cubes
from janus_orion_r12_marching import field,reference,corners,cells,run as prior_run
POLICIES=("HOMEOSTASIS","DIVERSITY","PHYSARUM","PHYSARIUS","FUSION")
CASES=("CIRCLE_SPHERE","SHELL","GAP","HIDDEN")
def choose_lane(policy,step,explore_streak,cross_count,unknown_count):
    if policy in ("DIVERSITY","PHYSARUM","PHYSARIUS","FUSION"):policy="HOMEOSTASIS"
    if policy=="FIXED_25":return "EXPLORE" if step%4==0 or not cross_count else "HOLD"
    if policy!="HOMEOSTASIS":raise ValueError("policy")
    # Hard exploration floor and bounded exploration streak; respond to lack of contact.
    if not cross_count:return "EXPLORE"
    if step%4==0:return "EXPLORE"
    if unknown_count>cross_count*2 and explore_streak<2 and step%2==0:return "EXPLORE"
    return "HOLD"
def run(case,dim,budget,policy):
    if policy not in POLICIES:raise ValueError("policy")
    started=time.perf_counter();tracemalloc.start()
    net=TeroNetwork() if policy in ("PHYSARUM","FUSION") else None
    swarm=JonesSwarm() if net else None
    visits=Counter();flow_steps=0
    def tile(c):
        lo,s=c
        return min(4,int((lo[0]+s/2)*5/64))+5*min(2,int((lo[1]+s/2)*3/64))
    cache={};leaves=set(cells(5 if dim==2 else 3,dim));counts=Counter()
    def val(k):
        if k not in cache:
            if len(cache)>=budget:raise RuntimeError("budget")
            cache[k]=field(np.asarray(k)/32-1,case,dim)
        return cache[k]
    def values(cell):return [val(k) for k in corners(*cell)]
    def classify(cell):
        v=values(cell);lo,s=cell
        if None in v:return "MASKED"
        if min(v)<0<max(v):return "CROSSING"
        # For a known 1-Lipschitz signed-distance-like field: every point is
        # within half a cell diagonal of some corner. Zero cannot be excluded
        # if even the closest sampled value is within that bound.
        if min(abs(x) for x in v)<=math.sqrt(dim)*s/64:return "POSSIBLE"
        return "EXCLUDED_BY_MODEL"
    for c in sorted(leaves):values(c)
    streak=step=0
    while True:
        crossing=[];possible=[]
        for c in sorted(leaves):
            lo,s=c
            if s<=1:continue
            typ=classify(c)
            if typ not in ("CROSSING","POSSIBLE"):continue
            children=[(tuple(a+b*s//2 for a,b in zip(lo,bit)),s//2) for bit in itertools.product((0,1),repeat=dim)]
            needed={k for child in children for k in corners(*child)}-cache.keys()
            if len(cache)+len(needed)>budget:continue
            (crossing if typ=="CROSSING" else possible).append((c,children,len(needed)))
        if not crossing and not possible:break
        lane=choose_lane(policy,step,streak,len(crossing),len(possible))
        choices=possible if lane=="EXPLORE" else crossing
        if not choices:
            if policy=="CROSSING_ONLY":break
            lane="HOLD" if lane=="EXPLORE" else "EXPLORE"
            choices=crossing if lane=="HOLD" else possible
        if not choices:break
        if policy in ("DIVERSITY","PHYSARUM","PHYSARIUS","FUSION") and lane=="EXPLORE":
            # One common observable novelty score, plus donor routing in Physarum arm.
            candidates={tile(x[0]) for x in choices}
            novelty=[1/(1+visits[i]) if i in candidates else 0. for i in range(15)]
            if net and len(candidates)>1:
                source=max(candidates,key=lambda i:(visits[i],-i))
                sink=max(candidates-{source},key=lambda i:(novelty[i],-i))
                net.step(source,sink);flow_steps+=1
                swarm.step([novelty[i:i+5] for i in range(0,15,5)])
            def score(x):
                i=tile(x[0]);bonus=0.
                if net:bonus=.05*sum(abs(q) for q in net.last[i])+.02*swarm.trail[i//5][i%5]
                rank=novelty[i]
                if policy in ("PHYSARIUS","FUSION"):
                    # Explicit spatial adapter of frozen metadata-only 5D weights.
                    # No hidden geometry or outcome label; score has routing authority only.
                    vv=values(x[0]);size=x[0][1]
                    rarity=1/math.sqrt(1+visits[i])
                    recurrence=min(1.,sum(tile(z[0])==i for z in choices)/8)
                    anomaly=min(1.,(max(vv)-min(vv))/(math.sqrt(dim)*size/32))
                    boundary=1. if min(abs(v) for v in vv)<size/64 else 0.
                    utility=1/(1+x[2]/(2**dim))
                    rank=.30*rarity+.25*recurrence+.20*anomaly+.05*boundary+.20*utility
                return (-x[0][1],-rank-bonus,min(abs(v) for v in values(x[0])),x[0][0])
            c,children,cost=min(choices,key=score)
        else:
            c,children,cost=min(choices,key=lambda x:(-x[0][1],min(abs(v) for v in values(x[0])),x[0][0]))
        visits[tile(c)]+=1
        leaves.remove(c);leaves.update(children)
        before=len(cache)
        for child in children:values(child)
        counts[lane+"_refinements"]+=1;counts[lane+"_samples"]+=len(cache)-before
        streak=streak+1 if lane=="EXPLORE" else 0;step+=1
    points=[];states=Counter()
    for lo,s in sorted(leaves):
        vv=values((lo,s));typ=classify((lo,s));states[typ]+=1
        if typ!="CROSSING":continue
        a=np.asarray(vv).reshape((2,)*dim)
        if dim==2:verts=[v for c in find_contours(a,0) for v in c]
        else:verts=marching_cubes(a,0,allow_degenerate=False,method="lewiner")[0]
        points.extend(np.asarray(verts)*s/32+np.asarray(lo)/32-1)
    ref=reference(case,dim)
    if points:
        pts=np.array(points);d=cKDTree(pts).query(ref)[0];r=cKDTree(ref).query(pts)[0]
        metrics=dict(ref_to_mesh_mean=float(d.mean()),mesh_to_ref_mean=float(r.mean()),ref_within_0_1=float(np.mean(d<=.1)))
    else:metrics=dict(ref_to_mesh_mean=None,mesh_to_ref_mean=None,ref_within_0_1=0.)
    elapsed=time.perf_counter()-started;_,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    return dict(runtime_s=elapsed,python_peak_bytes=peak,donor_flow_steps=flow_steps,visited_tiles=len(visits),case=case,dimension=dim,policy=policy,budget=budget,queries=len(cache),vertices=len(points),allocation=dict(counts),
        leaves=dict(states),unknown_cells=states["MASKED"]+states["POSSIBLE"],topology="UNKNOWN_UNSTITCHED_PATCHES",
        physical_admission=False,**metrics)
def exam():
    rows=[run(c,d,b,m) for d,bs in [(2,(81,289)),(3,(125,729))] for b in bs for c in CASES for m in POLICIES]
    return dict(schema="janus.orion.r14.physarum.v1",rows=rows,
        scope="R1.3 replay; same sample caps; 5x3 donor tile network (3D projection); diversity-only and PHYSARIUS-only ablations; measured Python allocation not process RSS; only fully observed corners extracted; no global topology")
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    r=exam();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r,allow_nan=False))
