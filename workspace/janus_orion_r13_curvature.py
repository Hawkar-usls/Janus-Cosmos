"""Analytic Schwarzschild curvature benchmark; not a numerical relativity solver."""
import heapq,json,math
from pathlib import Path
M=1.
def curvature(r):
    if r<=0:raise ValueError("singularity")
    return 48*M*M/r**6
def exact(a,b):
    return 48*M*M/5*(a**-5-b**-5)
def uniform(a,b,n):
    h=(b-a)/(n-1)
    return h*(.5*curvature(a)+sum(curvature(a+i*h) for i in range(1,n-1))+.5*curvature(b)),n,h
def adaptive(a,b,n):
    if n<3 or n%2!=1:raise ValueError("odd budget >=3")
    cache={};heap=[];serial=0
    def f(x):
        if x not in cache:cache[x]=curvature(x)
        return cache[x]
    def cell(l,r):
        nonlocal serial
        m=(l+r)/2;w=r-l
        coarse=w*(f(l)+f(r))/2
        fine=w*(f(l)+2*f(m)+f(r))/4
        err=abs(fine-coarse)/3
        serial+=1;heapq.heappush(heap,(-err,serial,l,r,fine))
    cell(a,b)
    while len(cache)+2<=n:
        _,_,l,r,_=heapq.heappop(heap);m=(l+r)/2
        cell(l,m);cell(m,r)
    return sum(c[4] for c in heap),len(cache),min((c[3]-c[2])/2 for c in heap)
def exam():
    rows=[]
    for a,b in [(2,20),(2.01,8),(3,30)]:
        prev={}
        for n in (33,65,129,257):
            for name,fn in [("UNIFORM",uniform),("ADAPTIVE",adaptive)]:
                value,q,h=fn(a,b,n);target=exact(a,b);err=abs(value-target)/abs(target)
                ratio=prev[name]/err if name in prev and err else None;prev[name]=err
                rows.append(dict(interval=[a,b],method=name,budget=n,queries=q,estimate=value,exact=target,relative_error=err,
                    error_ratio_previous=ratio,min_spacing=h))
    return dict(schema="janus.orion.r13.curvature.v1",rows=rows,observable="Schwarzschild Kretschmann scalar K=48 M^2/r^6; radial coordinate integral, not invariant volume integral",
        units="G=c=M=1",scope="analytic quadrature only; no evolution equations, horizon finder, singularity or DSS claim",physical_admission=False)
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    r=exam();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r,allow_nan=False))
