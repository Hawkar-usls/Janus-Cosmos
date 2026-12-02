"""Exact known-graph routing and source-pinned Physarum comparison.
No hidden edges or unmeasured weights admitted by Dijkstra."""
import heapq,math,random,time,json
from pathlib import Path
from janus_orion_physarum_donor import TeroNetwork
def dijkstra(graph,s,targets=None,secondary=None):
    for u,edges in graph.items():
        for v,w in edges.items():
            if not math.isfinite(w) or w<0:raise ValueError("invalid edge weight")
    dist={s:(0.,0.)};parent={};q=[(0.,0.,s)];pops=0
    while q:
        d,t,u=heapq.heappop(q)
        if dist[u]!=(d,t):continue
        pops+=1
        if targets is not None and u in targets:break
        for v,w in graph.get(u,{}).items():
            tie=0. if secondary is None else secondary.get((u,v),0.)
            if not math.isfinite(tie) or tie<0:raise ValueError("invalid secondary")
            z=d+w,t+tie
            if z<dist.get(v,(math.inf,math.inf)):
                dist[v]=z;parent[v]=u;heapq.heappush(q,(*z,v))
    return dist,parent,pops
def route(parent,s,t):
    if s==t:return [s]
    if t not in parent:return None
    out=[t];seen={t}
    while out[-1]!=s:
        u=parent[out[-1]]
        if u in seen:raise ValueError("cycle")
        seen.add(u);out.append(u)
    return out[::-1]
def path_cost(g,p):
    return sum(g[u][v] for u,v in zip(p,p[1:])) if p else None
def known_graph(seed):
    rng=random.Random(seed);g={i:{} for i in range(15)}
    edges=[(i,j) for i in g for j in g if i<j and abs(i%5-j%5)+abs(i//5-j//5)==1]
    for i,j in edges:
        w=float(rng.randint(1,30));g[i][j]=g[j][i]=w
    # Three topology families: full, obstacles, abruptly reweighted.
    if seed%3==1:
        for i,j in rng.sample(edges,5):
            w=g[i].pop(j);g[j].pop(i)
            d,_,_=dijkstra(g,0)
            if len(d)!=15:g[i][j]=g[j][i]=w
    if seed%3==2:
        for i,j in rng.sample(edges,5):g[i][j]=g[j][i]=g[i][j]*5
    return g
def donor(g,s,t,steps=12):
    net=TeroNetwork()
    for i in g:
        for j in g:
            if j not in g[i]:net.d[i][j]=0.
            else:net.length[i][j]=g[i][j]
    for _ in range(steps):net.step(s,t)
    return net
def solve(g,s,t,method,steps=12):
    start=time.perf_counter();net=None
    if method!="DIJKSTRA":net=donor(g,s,t,steps)
    if method=="PHYSARUM":
        # Decode the converged flow by inverse-flow path; measure original cost.
        # This is a finite-iteration decoder, not a proof of convergence.
        weighted={i:{j:1/(1e-12+abs(net.last[i][j])) for j in edges} for i,edges in g.items()}
        d,parents,pops=dijkstra(weighted,s,{t})
    elif method=="FUSION_DIJKSTRA":
        # Lexicographic tie-break only; no pheromone may change primary cost.
        secondary={(i,j):1/(1e-12+abs(net.last[i][j])) for i,edges in g.items() for j in edges}
        d,parents,pops=dijkstra(g,s,{t},secondary)
    elif method=="DIJKSTRA":d,parents,pops=dijkstra(g,s,{t})
    else:raise ValueError("method")
    p=route(parents,s,t)
    return dict(method=method,cost=path_cost(g,p),path=p,heap_pops=pops,flow_steps=steps if net else 0,runtime_s=time.perf_counter()-start)
def exam():
    rows=[]
    for seed in range(2026113000,2026113120):
        g=known_graph(seed);s,t=random.Random(seed+1).sample(range(15),2)
        exact=solve(g,s,t,"DIJKSTRA")
        for method in ("DIJKSTRA","PHYSARUM","FUSION_DIJKSTRA"):
            r=exact if method=="DIJKSTRA" else solve(g,s,t,method)
            rows.append(dict(seed=seed,family=seed%3,optimal_cost=exact["cost"],optimal=r["cost"]==exact["cost"],**r))
    result={}
    for m in ("DIJKSTRA","PHYSARUM","FUSION_DIJKSTRA"):
        q=[r for r in rows if r["method"]==m]
        result[m]=dict(n=len(q),optimal=sum(r["optimal"] for r in q),seconds=sum(r["runtime_s"] for r in q),mean_stretch=sum(r["cost"]/r["optimal_cost"] for r in q)/len(q))
    return dict(schema="janus.orion.r16.routing.v1",rows=rows,aggregate=result,physical_admission=False,scope="Known static graphs; finite native Physarum iterations; fusion exact primary metric, not a speed guarantee")
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    r=exam();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print(json.dumps(r["aggregate"]))
