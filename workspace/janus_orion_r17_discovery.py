"""Budgeted discovery plus exact routing over observed cells; no teleport after initial placement."""
import argparse,json,math,time
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from janus_orion_r16_routing import dijkstra,route
from janus_orion_physarum_donor import TeroNetwork,JonesSwarm
MODES=("DIJKSTRA","PHYSARUM_DIJKSTRA","FUSION_DIJKSTRA","ADAPTIVE_FUSION","ADAPTIVE_NO_DONOR")
def run(field,mode,cap,seed):
    h,w=field.shape;size=h*w;cap=min(cap,size);rng=np.random.default_rng(seed)
    tile=lambda p:min(4,(p%w)*5//w)+5*min(2,(p//w)*3//h)
    groups=defaultdict(list)
    for p in range(size):groups[tile(p)].append(p)
    initial=[int(rng.choice(groups[t])) for t in sorted(groups)][:cap]
    def nbr(p):
        y,x=divmod(p,w)
        return [a*w+b for a,b in ((y-1,x),(y+1,x),(y,x-1),(y,x+1)) if 0<=a<h and 0<=b<w]
    seen={};visits=Counter();agents=set();travel=0;steps=0;pops=0;start=time.perf_counter()
    net=TeroNetwork() if mode in ("PHYSARUM_DIJKSTRA","FUSION_DIJKSTRA","ADAPTIVE_FUSION") else None;swarm=JonesSwarm() if net else None
    flow_steps=0;gate_calls=0;previous=None;stale=0
    def read(p):
        if p in seen or len(seen)>=cap:raise ValueError("budget")
        v=float(field.flat[p]);seen[p]=v if math.isfinite(v) else None;visits[tile(p)]+=1
    for p in initial:
        read(p)
        if seen[p] is not None:agents.add(p)
    # Known grid adjacency; unmeasured cells can only be terminal probes.
    while len(seen)<cap and agents:
        graph={-1:{p:0. for p in agents}}
        known={p for p,v in seen.items() if v is not None}
        frontier=set()
        for p in known:
            graph[p]={q:1. for q in nbr(p) if q in known or q not in seen}
            frontier.update(q for q in graph[p] if q not in seen)
        if not frontier:break
        dist,parents,n=dijkstra(graph,-1);pops+=n
        choices=[p for p in frontier if p in dist]
        if not choices:break
        sectors={tile(p) for p in choices}
        nov={t:1/(1+visits[t]) for t in sectors}
        adaptive=mode in ("ADAPTIVE_FUSION","ADAPTIVE_NO_DONOR")
        explore=len(seen)%4==0
        if net and len(sectors)>1:
            gate_calls+=1
            # Preserve state within a field/seed run; do not transfer across unrelated fields.
            # Only unknown frontier diversification invokes Physarum in adaptive mode.
            signature=tuple(sorted(sectors))
            if (not adaptive and steps%8==0) or (adaptive and explore and (signature!=previous or stale>=4 or previous is None)):
                src=max(sectors,key=lambda t:(visits[t],-t));dst=max(sectors-{src},key=lambda t:(nov[t],-t))
                limit=(1 if len(sectors)<5 else 2 if len(sectors)<10 else 4) if adaptive else 1
                for _ in range(limit):
                    net.step(src,dst);swarm.step([[nov.get(y*5+x,0.) for x in range(5)] for y in range(3)]);flow_steps+=1
                previous=signature;stale=0
            elif explore:stale+=1
        if net:steps+=1
        def score(p):
            d=dist[p][0];t=tile(p)
            if mode=="DIJKSTRA":return (-d,-p)
            bonus=(.05*sum(abs(q) for q in net.last[t])+.02*swarm.trail[t//5][t%5]) if net and (not adaptive or explore) else 0.
            utility=nov[t]+bonus
            if mode in ("FUSION_DIJKSTRA","ADAPTIVE_FUSION","ADAPTIVE_NO_DONOR"):
                v=[seen[q] for q in nbr(p) if q in known]
                spread=max(v)-min(v) if v else 0.
                utility=.30/math.sqrt(1+visits[t])+.25*min(1.,len(v)/4)+.20*spread/(1+spread)+.05*bool(v)+.20*nov[t]+bonus
            # Every fourth discovery prioritizes diversification; otherwise travel cost.
            if adaptive and not explore:return (-d,-p)
            return ((utility/(1+d) if explore else -d+.1*utility),-p)
        p=max(choices,key=score);path=route(parents,-1,p)
        if not path or path[1] not in agents or any(q not in known for q in path[1:-1]):raise ValueError("unobserved transit")
        travel+=len(path)-2;agents.remove(path[1]);read(p)
        # On missing terminal, retreat to last observed node; charge retreat.
        if seen[p] is None:
            agents.add(path[-2]);travel+=1
        else:agents.add(p)
    valid=np.flatnonzero(np.isfinite(field.ravel()));values=field.ravel()[valid]
    if not len(valid):raise ValueError("empty field")
    high=set(map(int,valid[values>np.quantile(values,.9)]));low=set(map(int,valid[values<np.quantile(values,.1)]))
    hit={p for p,v in seen.items() if v is not None}
    return dict(mode=mode,cap=cap,queries=len(seen),travel_steps=travel,heap_pops=pops,donor_decisions=steps,flow_steps=flow_steps,gate_calls=gate_calls,
                hot_recall=len(hit&high)/len(high) if high else None,cold_recall=len(hit&low)/len(low) if low else None,
                coverage=len(hit)/len(valid),runtime_s=time.perf_counter()-start,unknown_reads=len(seen)-len(hit),initial_sites=len(initial))
def main():
    p=argparse.ArgumentParser();p.add_argument("--fields",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    rows=[]
    with np.load(a.fields,allow_pickle=False) as f:
        for name in f.files:
            for cap in (60,120,240,480):
                for seed in (20261130,20261131,20261132):
                    for m in MODES:rows.append(dict(field=name,seed=seed,**run(f[name],m,cap,seed)))
    r=dict(schema="janus.orion.r17.discovery.v1",rows=rows,passes=len(rows),physical_admission=False,
           scope="Equal sampling caps, same starting probes, exact known-path unit grid costs; no physical distance or actual telescope slew model.")
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    summary={}
    for m in MODES:
        rr=[x for x in rows if x["mode"]==m]
        summary[m]={k:float(np.mean([x[k] for x in rr if x[k] is not None])) if any(x[k] is not None for x in rr) else None for k in ("queries","coverage","hot_recall","cold_recall","travel_steps","flow_steps","runtime_s")}
    r["aggregate"]=summary
    a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in r.items() if k!="rows"}),flush=True)
if __name__=="__main__":main()
