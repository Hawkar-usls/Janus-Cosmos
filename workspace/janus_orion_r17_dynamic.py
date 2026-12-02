"""Exact A* and D* Lite on positive-cost undirected grids.
D* Lite retains g/rhs and lazy priority queue between graph updates."""
import heapq,math,random,time,json
from pathlib import Path
from janus_orion_r16_routing import dijkstra,route,path_cost
INF=math.inf
def heuristic(a,b,w):
    return abs(a//w-b//w)+abs(a%w-b%w)
def astar(g,s,t,w):
    d={s:0.};p={};q=[(heuristic(s,t,w),0.,s)];pops=0
    while q:
        _,v,u=heapq.heappop(q)
        if d[u]!=v:continue
        pops+=1
        if u==t:break
        for x,c in g[u].items():
            z=v+c
            if z<d.get(x,INF):
                d[x]=z;p[x]=u;heapq.heappush(q,(z+heuristic(x,t,w),z,x))
    return route(p,s,t),pops
class DStarLite:
    def __init__(self,g,s,t,w):
        self.graph={u:dict(e) for u,e in g.items()};self.s=s;self.t=t;self.w=w
        if any(c<1 or not math.isfinite(c) or self.graph[v].get(u)!=c or heuristic(u,v,w)!=1 for u,e in g.items() for v,c in e.items()):
            raise ValueError("expected symmetric cardinal grid edges >=1")
        self.g={};self.rhs={t:0.};self.km=0;self.q=[];self.active={};self.serial=0;self.pops=0
        self.push(t)
    def value(self,u):return self.g.get(u,INF)
    def one(self,u):return self.rhs.get(u,INF)
    def key(self,u):
        m=min(self.value(u),self.one(u))
        return m+heuristic(self.s,u,self.w)+self.km,m
    def push(self,u):
        self.serial+=1;k=self.key(u);self.active[u]=(k,self.serial)
        heapq.heappush(self.q,(*k,self.serial,u))
    def clean(self):
        while self.q:
            a,b,i,u=self.q[0]
            if self.active.get(u)==((a,b),i):break
            heapq.heappop(self.q)
    def update(self,u):
        if u!=self.t:self.rhs[u]=min((c+self.value(v) for v,c in self.graph[u].items()),default=INF)
        self.active.pop(u,None)
        if self.value(u)!=self.one(u):self.push(u)
    def move(self,s):
        self.km+=heuristic(self.s,s,self.w);self.s=s
    def edge(self,u,v,c):
        if heuristic(u,v,self.w)!=1 or (c is not None and (not math.isfinite(c) or c<1)):raise ValueError("invalid edge")
        if c is None:self.graph[u].pop(v,None);self.graph[v].pop(u,None)
        else:self.graph[u][v]=c;self.graph[v][u]=c
        self.update(u);self.update(v)
    def compute(self):
        before=self.pops
        while True:
            self.clean();top=self.q[0][:2] if self.q else (INF,INF)
            if not (top<self.key(self.s) or self.one(self.s)!=self.value(self.s)):break
            if not self.q:raise RuntimeError("inconsistent empty queue")
            a,b,i,u=heapq.heappop(self.q);self.active.pop(u);self.pops+=1
            if (a,b)<self.key(u):self.push(u)
            elif self.value(u)>self.one(u):
                self.g[u]=self.one(u)
                for p in self.graph[u]:self.update(p)
            else:
                self.g[u]=INF;self.update(u)
                for p in self.graph[u]:self.update(p)
        if self.one(self.s)==INF:return None,self.pops-before
        p=[self.s]
        while p[-1]!=self.t:
            u=p[-1];v=min(self.graph[u],key=lambda v:(self.graph[u][v]+self.value(v),v))
            if self.value(v)>=self.value(u) or v in p:raise RuntimeError("nondecreasing route")
            p.append(v)
        return p,self.pops-before
def grid(w,h,rng):
    g={i:{} for i in range(w*h)}
    for u in g:
        for v in (u+1 if u%w<w-1 else -1,u+w):
            if v in g:g[u][v]=g[v][u]=float(rng.randint(1,5))
    return g
def exam():
    rows=[]
    for case in range(48):
        rng=random.Random(202611300+case);w=h=(16,32,48)[case%3];g=grid(w,h,rng);s=0;t=w*h-1
        start=time.perf_counter();ds=DStarLite(g,s,t,w);init=time.perf_counter()-start
        edges=[(u,v) for u,e in g.items() for v in e if u<v]
        for step in range(12):
            changes=[];update_seconds=0.
            if step:
                # Same independent moving-start sequence for every strategy.
                s=min(t-1,step*w+step)
                for u,v in rng.sample(edges,1 if case%2==0 else 8):
                    c=None if rng.random()<.25 else float(rng.randint(1,12))
                    if c is None:g[u].pop(v,None);g[v].pop(u,None)
                    else:g[u][v]=g[v][u]=c
                    changes.append((u,v,c))
                start=time.perf_counter();ds.move(s)
                for u,v,c in changes:ds.edge(u,v,c)
                update_seconds=time.perf_counter()-start
            start=time.perf_counter();d,p,n=dijkstra(g,s,{t});p0=route(p,s,t);elapsed=time.perf_counter()-start;target=path_cost(g,p0)
            rows.append(dict(case=case,step=step,w=w,method="DIJKSTRA",cost=target,optimal=True,pops=n,seconds=elapsed))
            for method in ("ASTAR","DSTAR_LITE"):
                start=time.perf_counter();p,n=astar(g,s,t,w) if method=="ASTAR" else ds.compute()
                value=path_cost(g,p);seconds=time.perf_counter()-start+(update_seconds+(init if step==0 else 0.) if method=="DSTAR_LITE" else 0.)
                rows.append(dict(case=case,step=step,w=w,method=method,cost=value,optimal=value==target,pops=n,seconds=seconds))
    aggregate={}
    for m in ("DIJKSTRA","ASTAR","DSTAR_LITE"):
        r=[v for v in rows if v["method"]==m];aggregate[m]=dict(n=len(r),optimal=sum(v["optimal"] for v in r),pops=sum(v["pops"] for v in r),seconds=sum(v["seconds"] for v in r),unreachable=sum(v["cost"] is None for v in r))
    return dict(schema="janus.orion.r17.dynamic.v1",rows=rows,aggregate=aggregate,physical_admission=False)
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();r=exam()
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r["aggregate"]),flush=True)
