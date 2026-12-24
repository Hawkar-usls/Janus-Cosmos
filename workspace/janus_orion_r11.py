"""ORION R1.1 discrete, budget-matched topology benchmark.
Synthetic observation masks, not a continuous surface solver or physical inference.
"""
import hashlib,json,random,math
from collections import deque
from statistics import mean
from pathlib import Path
N=49
BUDGET=400
FRAMES=4
FAMILIES=("CLOSED","BRANCH","BROKEN","DYNAMIC","DECOY","COMMON_MODE")
METHODS=("GLOBAL","FIFO","BIDIRECTIONAL")
def neighbors(p):
    x,y=p
    return [(a,b) for a,b in ((x+1,y),(x-1,y),(x,y+1),(x,y-1)) if 0<=a<N and 0<=b<N]
def path(points):
    out=set()
    for (x,y),(a,b) in zip(points,points[1:]):
        out.add((x,y))
        while (x,y)!=(a,b):
            if x!=a:x+=1 if a>x else -1
            elif y!=b:y+=1 if b>y else -1
            out.add((x,y))
    return out
def make(case,frame):
    rng=random.Random(20261130+case)
    x,y=rng.randint(10,17),rng.randint(10,17)
    w,h=rng.randint(13,20),rng.randint(12,18)
    family=FAMILIES[case%len(FAMILIES)]
    if family in ("DYNAMIC","COMMON_MODE"):
        x+=frame*(1 if case%2 else -1);y+=frame
    loop=path([(x,y),(x+w,y),(x+w,y+h),(x,y+h),(x,y)])
    truth=set(loop)
    if family in ("BRANCH","COMMON_MODE"):
        truth|=path([(x+w//2,y),(x+w//2,y-6),(x+w//2+7,y-6)])
        truth|=path([(x+w,y+h//2),(x+w+7,y+h//2)])
    missing=set()
    if family in ("BROKEN","COMMON_MODE"):
        missing={(a,b) for a,b in truth if x+3<=a<=x+6 and b==y}
    decoy=set()
    if family in ("DECOY","COMMON_MODE"):
        decoy=path([(x+2,y+3),(x+w-2,y+3),(x+w-2,y+h-3),(x+2,y+h-3),(x+2,y+3)])-truth
    common=family=="COMMON_MODE"
    def observation(p):
        if p in missing:return None
        # Reproducible per-site errors, independent of method/query order.
        q=hashlib.sha256(f"{case}:{frame}:{p[0]}:{p[1]}".encode()).digest()
        a,b=(1,1) if p in truth else (1,int(common)) if p in decoy else (0,0)
        if q[0]<3:a=1-a
        if q[1]<3:b=1-b
        return a,b
    return truth,missing,decoy,observation,(x,y)
def components(points):
    todo=set(points);out=[]
    while todo:
        p=min(todo);todo.remove(p);group={p};q=deque([p])
        while q:
            for v in neighbors(q.popleft()):
                if v in todo:todo.remove(v);group.add(v);q.append(v)
        out.append(group)
    return out
def cycle_rank(points):
    return sum(sum(v in points for v in neighbors(p)) for p in points)//2-len(points)+len(components(points))
def centroid(points):
    return tuple(mean(p[i] for p in points) for i in (0,1)) if points else None
def displacement_error(a,b,c,d):
    if any(v is None for v in (a,b,c,d)):return None
    return math.hypot(*[(b[i]-a[i])-(d[i]-c[i]) for i in (0,1)])
def scan(observe,method,seeds,budget=BUDGET):
    if method not in METHODS:raise ValueError("method")
    if budget<0 or budget>N*N:raise ValueError("budget")
    seen={};accepted=set();scheduled=set();q=[deque(),deque()]
    processed=[0,0];seed_set=set(seeds)
    # Same deterministic global discovery order for every method.
    order=sorted(((x,y) for x in range(N) for y in range(N)),key=lambda p:((p[0]+2*p[1])%7,p[1],p[0]))
    order=iter(order)
    def enqueue(p,side):
        if p not in scheduled and p not in seen:
            scheduled.add(p);q[side].append(p)
    for p in sorted(seed_set):enqueue(p,0)
    turn=0
    while len(seen)<budget:
        side=None;p=None
        if method!="GLOBAL" or len(seen)<len(seed_set):
            sides=(turn,1-turn) if method=="BIDIRECTIONAL" else (0,)
            for s in sides:
                while q[s] and q[s][0] in seen:q[s].popleft()
                if q[s]:
                    side=s;p=q[s].popleft();break
        if p is None:
            p=next((v for v in order if v not in seen),None)
            if p is None:break
        if side is not None:processed[side]+=1
        if method=="BIDIRECTIONAL":turn=1-(side if side is not None else turn)
        value=observe(p);seen[p]=value
        if value!=(1,1):continue
        accepted.add(p)
        if method=="GLOBAL":continue
        for v in neighbors(p):
            # Two wavefronts seeded in opposite local directions. At branches,
            # each side explores every connected neighbor, without invented jumps.
            s=0 if method=="FIFO" else (int(v<p) if p in seed_set or side is None else side)
            enqueue(v,s)
    return accepted,seen,processed
def warm(points,seed):
    if not points:return []
    p=sorted(points)
    return [p[i*(len(p)-1)//min(5,len(p)-1)] for i in range(min(5,len(p)-1)+1)] if len(p)>1 else p
def exam():
    rows=[]
    for case in range(120):
        past={m:set() for m in METHODS};last_truth=None
        for frame in range(FRAMES):
            truth,missing,decoy,obs,seed=make(case,frame)
            for m in METHODS:
                seeds=[seed] if frame==0 else warm(past[m],seed)
                hit,seen,sides=scan(obs,m,seeds)
                motion_error=displacement_error(centroid(past[m]),centroid(hit),last_truth,centroid(truth))
                past[m]=hit
                tp=len(hit&truth);fp=len(hit-truth)
                # Missing and rejected sites never become inferred contour points.
                assert all(seen[p]==(1,1) for p in hit)
                rows.append(dict(case=case,frame=frame,family=FAMILIES[case%6],method=m,queries=len(seen),
                    channel_reads=2*len(seen),recall=tp/len(truth),
                    observable_recall=tp/len(truth-missing),precision=tp/len(hit) if hit else None,
                    false_points=fp,decoy_points=len(hit&decoy),missing_fabricated=len(hit&missing),
                    components=len(components(hit)),true_components_observable=len(components(truth-missing)),
                    branch_nodes=sum(sum(v in hit for v in neighbors(p))>=3 for p in hit),
                    cycle_rank=cycle_rank(hit),truth_cycle_rank=cycle_rank(truth-missing),
                    displacement_error_grid=motion_error,
                    two_front_queries=sides))
            last_truth=centroid(truth)
    def aggregate(rs):
        return {m:{**{k:mean(r[k] for r in rs if r["method"]==m) for k in ("queries","recall","observable_recall","false_points","decoy_points","missing_fabricated")},
          "precision_nonempty":mean([r["precision"] for r in rs if r["method"]==m and r["precision"] is not None] or [0]),
          "empty_rate":mean(r["precision"] is None for r in rs if r["method"]==m),
          "cycle_rank_match":mean(r["cycle_rank"]==r["truth_cycle_rank"] for r in rs if r["method"]==m),
          "motion_error_grid":mean([r["displacement_error_grid"] for r in rs if r["method"]==m and r["displacement_error_grid"] is not None] or [0]),
          "motion_pairs":sum(r["displacement_error_grid"] is not None for r in rs if r["method"]==m)} for m in METHODS}
    return {"schema":"janus.orion.r11.synthetic.v1","cases":120,"frames_per_case":FRAMES,"budget_sites":BUDGET,
            "totals":aggregate(rows),"families":{f:aggregate([r for r in rows if r["family"]==f]) for f in FAMILIES},
            "rows":rows,"physical_admission":False,"scope":"2D discrete contour support; seed supplied only in first frame; no physical motion inferred"}
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    r=exam();a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in r.items() if k!="rows"},allow_nan=False))
