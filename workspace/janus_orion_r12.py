"""ORION R1.2: adaptive adhesion, explicit uncertainty and matched-budget controls."""
import hashlib,heapq,json,math
from collections import Counter
from pathlib import Path
from statistics import mean
from janus_orion_r11 import N,make,neighbors,warm,cycle_rank,components
BUDGETS=(60,120,240)
METHODS=("FIFO_2OF3","FIFO_3OF3","ADAPTIVE_3OF3")
FAMILIES=("CLOSED","BRANCH","BROKEN","DYNAMIC","DECOY","COMMON_MODE","ALL_SHARED")
def witness(case,frame):
    truth,missing,decoy,base,seed=make(case,frame)
    family="ALL_SHARED" if case>=120 else FAMILIES[case%6]
    def obs(p):
        v=base(p)
        if v is None:return None
        h=hashlib.sha256(f"third:{case}:{frame}:{p}".encode()).digest()
        c=int(p in truth or (family=="ALL_SHARED" and p in decoy))
        if h[0]<3:c=1-c
        return (*v,c)
    return truth,missing,decoy,obs,seed,family
def topology(hit,seen):
    # Only a statement about observed support, never a certified physical loop.
    closed=0;unresolved=0
    for c in components(hit):
        safe=all(len(neighbors(p))==4 and all(v in seen and seen[v] is not None and (v in c or seen[v]==(0,0,0)) for v in neighbors(p)) for p in c)
        if safe and all(sum(v in c for v in neighbors(p))==2 for p in c):closed+=1
        else:unresolved+=1
    return dict(observed_cycle_rank=cycle_rank(hit),supported_closed_components=closed,unresolved_components=unresolved,
                global_topology="UNKNOWN")
def search(obs,seeds,budget,method):
    if method not in METHODS or not 0<=budget<=N*N:raise ValueError("method/budget")
    seen={};hit=set();todo=[];best={};serial=0;radii=Counter()
    global_order=iter(sorted(((x,y) for x in range(N) for y in range(N)),key=lambda p:((p[0]+2*p[1])%7,p[1],p[0])))
    adaptive=method.startswith("ADAPTIVE")
    threshold=2 if method=="FIFO_2OF3" else 3
    def offer(p,priority):
        nonlocal serial
        if p in seen or priority>=best.get(p,float("inf")):return
        best[p]=priority;serial+=1;heapq.heappush(todo,(priority,serial,p))
    for p in sorted(set(seeds)):offer(p,-100)
    while len(seen)<budget:
        p=None
        while todo:
            priority,_,q=heapq.heappop(todo)
            if q not in seen and priority==best[q]:p=q;break
        if p is None:
            p=next((q for q in global_order if q not in seen),None)
            if p is None:break
        value=obs(p);seen[p]=value
        strength=sum(value) if value is not None else 0
        adjacent=sum(q in hit for q in neighbors(p))
        if value is not None and strength>=threshold:
            hit.add(p)
            radius=1
            for q in neighbors(p):offer(q,-10-sum(v in hit for v in neighbors(q)) if adaptive else 0)
        elif adaptive and adjacent and (value is None or strength>0):
            # Weakened contact expands the search, but cannot create a measurement.
            radius=2 if strength==2 else 3
            for x in range(max(0,p[0]-radius),min(N,p[0]+radius+1)):
                for y in range(max(0,p[1]-radius),min(N,p[1]+radius+1)):
                    distance=abs(x-p[0])+abs(y-p[1])
                    if 1<=distance<=radius:offer((x,y),5+distance)
        else:radius=0
        radii[radius]+=1
    return hit,seen,dict(radii),topology(hit,seen)
def exam():
    rows=[]
    # 120 original cases for paired replay; 20 new all-shared cases use common-mode generator.
    ids=list(range(120))+[i for i in range(120,240) if i%6==5][:20]
    for b in BUDGETS:
        for case in ids:
            past={m:set() for m in METHODS}
            for frame in range(4):
                truth,missing,decoy,obs,seed,family=witness(case,frame)
                for m in METHODS:
                    seeds=[seed] if frame==0 else warm(past[m],seed)
                    hit,seen,radii,t=search(obs,seeds,b,m);past[m]=hit
                    tp=len(hit&truth)
                    rows.append(dict(budget=b,case=case,frame=frame,family=family,method=m,queries=len(seen),channel_reads=3*len(seen),
                       recall=tp/len(truth-missing),precision=tp/len(hit) if hit else None,false_points=len(hit-truth),
                       decoy_points=len(hit&decoy),missing_fabricated=len(hit&missing),radii=radii,topology=t,
                       truth_cycle_rank=cycle_rank(truth-missing)))
    def agg(rs):
        return {m:dict(n=len(a),recall=mean(r["recall"] for r in a),precision_nonempty=mean([r["precision"] for r in a if r["precision"] is not None] or [0]),
            empty_rate=mean(r["precision"] is None for r in a),false_points=mean(r["false_points"] for r in a),
            decoy_points=mean(r["decoy_points"] for r in a),missing_fabricated=sum(r["missing_fabricated"] for r in a),
            cycle_rank_match=mean(r["topology"]["observed_cycle_rank"]==r["truth_cycle_rank"] for r in a),
            supported_closed_components=sum(r["topology"]["supported_closed_components"] for r in a),
            radius_expansions=sum(sum(v for k,v in r["radii"].items() if k>1) for r in a))
            for m in METHODS for a in [[r for r in rs if r["method"]==m]]}
    return dict(schema="janus.orion.r12.adhesion.v1",cases=len(ids),frames=4,budgets=list(BUDGETS),methods=list(METHODS),
        totals={str(b):agg([r for r in rows if r["budget"]==b]) for b in BUDGETS},
        families={str(b):{f:agg([r for r in rows if r["budget"]==b and r["family"]==f]) for f in FAMILIES} for b in BUDGETS},
        rows=rows,physical_admission=False)
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    r=exam();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in r.items() if k not in ("rows","families")},allow_nan=False))
    print("ORION_R12_COMMON_MODE",json.dumps({b:{f:r["families"][b][f] for f in ("COMMON_MODE","ALL_SHARED")} for b in r["families"]}))
