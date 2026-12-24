"""ORION synthetic boundary-following comparison; not physical propagation."""
import math,random,json
from statistics import mean

def track(field, method, n=100):
    """Each x slice: max 8 field evaluations. No access to truth."""
    prev=0.;prev2=0.;points=[];queries=0
    for k in range(n):
        x=k/10; used=0
        def sample(y):
            nonlocal used,queries
            if used>=8:raise RuntimeError("budget")
            used+=1;queries+=1
            return field(x,y)
        # Both methods have the same search domain and may abstain.
        if method=="global":
            a,b=-3.,3.
        elif method=="orion":
            center=prev+(prev-prev2) if k>1 else prev
            a,b=max(-3.,center-.5),min(3.,center+.5)
        else:raise ValueError("method")
        fa,fb=sample(a),sample(b)
        if fa is None or fb is None:
            points.append(None);continue
        if fa*fb>0 and method=="orion":
            a,b=-3.,3.;fa,fb=sample(a),sample(b)
        if fa is None or fb is None or fa*fb>0:
            points.append(None);continue
        missing=False
        for _ in range(8-used):
            m=(a+b)/2;fm=sample(m)
            if fm is None:
                missing=True;break
            if fa*fm<=0:b,fb=m,fm
            else:a,fa=m,fm
        if missing:
            points.append(None);continue
        y=(a+b)/2
        points.append(y);prev2,prev=prev,y
    return points,queries

def exam():
    # Independent fixed seed generates different amplitudes, frequencies and phases.
    rng=random.Random(20261130);rows=[]
    for i in range(120):
        amp=rng.uniform(.2,1.5);freq=rng.uniform(.3,1.5);phase=rng.uniform(-math.pi,math.pi)
        family=i%4
        def truth(x):
            if family==0:return amp*math.sin(freq*x+phase)
            if family==1:return amp*math.tanh((x-5)*freq)
            if family==2:return amp*math.sin(freq*x+phase)*math.cos(.4*x)
            return amp*math.sin(freq*x+phase)+.35*math.sin(3*x)
        def field(x,y):
            if 4<=x<5 and i%5==0:return None
            return y-truth(x)+.025*math.sin(13*x+7*y+phase)
        rr={}
        for method in ("global","orion"):
            points,q=track(field,method)
            errors=[abs(v-truth(k/10)) for k,v in enumerate(points) if v is not None]
            rr[method]={"mae":mean(errors),"coverage":len(errors)/100,"queries":q,
                "within_0_1_all":sum(e<=.1 for e in errors)/100}
        rows.append({"id":i,"family":family,**rr})
    totals={m:{k:mean(r[m][k] for r in rows) for k in ("mae","coverage","queries","within_0_1_all")} for m in ("global","orion")}
    missing={m:sum(v is not None for v in track(lambda x,y:None,m)[0]) for m in ("global","orion")}
    flat={m:sum(v is not None for v in track(lambda x,y:1.,m)[0]) for m in ("global","orion")}
    return {"schema":"janus.hands.orion.synthetic.v1","cases":len(rows),"totals":totals,
        "flat_false_points":flat,"missing_false_points":missing,"per_case":rows,
        "scope":"single-valued 2D interfaces, fixed x traversal; not general 3D geometry or sky inference","physical_admission":False}
if __name__=="__main__":
    print(json.dumps(exam(),indent=2,allow_nan=False))
