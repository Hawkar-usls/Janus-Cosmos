"""Protected experimental AMR controls, no native spacetime evolution."""
import math,json,time,tracemalloc
from pathlib import Path
from janus_orion_r13_curvature import adaptive,uniform,exact
def kerr(r,theta,a,m=1.):
    z=a*math.cos(theta);s=r*r+z*z
    if s==0:raise ValueError("singularity")
    return 48*m*m*(r**6-15*r**4*z*z+15*r*r*z**4-z**6)/s**6
def prolong(mean,slope):
    # Equal-volume 1D children; conservative limited linear reconstruction.
    d=max(-abs(mean),min(abs(mean),slope/4))
    return mean-d,mean+d
def restrict(children):
    return math.fsum(children)/len(children)
def admit(receipt):
    # Experimental adapter must not grant write/production authority.
    return {"status":"HOLD_NATIVE_SOLVER_NOT_EXECUTED","missing":[k for k in ("metric_constraints","mass_budget","intergrid_convergence","curvature_cells") if receipt.get(k) is None],
        "production":False,"physical_admission":False,"native_write":False}
def exam():
    rows=[]
    for a,b in [(2,20),(2.01,8),(3,30)]:
        for n in (33,65,129,257):
            for name,fn in (("UNIFORM",uniform),("ADAPTIVE",adaptive)):
                tracemalloc.start();t=time.perf_counter();v,q,h=fn(a,b,n);elapsed=time.perf_counter()-t
                _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
                rows.append(dict(interval=[a,b],method=name,budget=n,queries=q,relative_error=abs(v-exact(a,b))/abs(exact(a,b)),runtime_s=elapsed,python_peak_bytes=peak))
    control=[]
    for a in (0.,.5,.9):
        for r in (2.,3.,10.):
            for theta in (0.,math.pi/4,math.pi/2):
                val=kerr(r,theta,a);control.append(dict(a=a,r=r,theta=theta,K=val,reflection_error=abs(val-kerr(r,math.pi-theta,a)),spin_sign_error=abs(val-kerr(r,theta,-a))))
    transfers=[abs(restrict(prolong(v,s))-v) for v in (.001,1.,3.,100.) for s in (-100.,-1.,0.,1.,100.)]
    return dict(schema="janus.orion.r14.amr.v1",quadrature=rows,kerr_controls=control,conservative_transfer_max_error=max(transfers),
        adapter=admit({}),scope="analytic Kerr scalar symmetry checks, Schwarzschild quadrature, 1D equal-volume conservative transfer only; no actual GR AMR solver",physical_admission=False)
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    r=exam();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print(json.dumps(r,allow_nan=False))
