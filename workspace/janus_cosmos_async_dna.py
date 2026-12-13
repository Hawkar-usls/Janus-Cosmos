"""Five-source asynchronous pilot; distinct calibration/evaluation sources."""
import argparse,hashlib,json,sys
from pathlib import Path
from janus_cosmos_source_identity import SOURCES,fetch
PINS={"topa_capsule_gravity.py":"c2c9b9a91941ed621c7d76bf57550b5825c435d1","topa_capsule_relativistic.py":"1fbab9b4cf17129ca4e56978083317c678ffa710","topa_capsule_photon_history.py":"896bf8bb8b859266c86b92c9cfc3d32fac767082","topa_capsule_light_dna.py":"362f40a66929fb39827780f1c6abe9cfe16e491b","topa_capsule_async_dna.py":"f99af58b4a45b0da71e8b95cc2ae47f5d26d8844"}
REV="506f60e4899a1ed083fe153672972009b5d37d69"
CAL=("RXJ1131","HE0435","J1001")
TEST=("J1206","HS2209")
def bind(shared):
    p=Path(shared).resolve()
    for name,sha in PINS.items():
        b=(p/name).read_bytes()
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=sha:raise ValueError("shared drift")
    sys.path.insert(0,str(p))
    import topa_capsule_async_dna as m
    if Path(m.__file__).resolve()!=p/"topa_capsule_async_dna.py":raise ValueError("wrong module")
    return m
def windows(images,m):
    lo=min(v[0,0] for v in images.values());hi=max(v[-1,0] for v in images.values())
    a=lo+.4*(hi-lo);b=lo+.6*(hi-lo)
    out={}
    for label,v in images.items():
        early=v[v[:,0]<=a];late=v[v[:,0]>=b]
        out[label]={"early":m.features(early) if len(early)>=40 else {"status":"HOLD_EPOCHS"},"late":m.features(late) if len(late)>=40 else {"status":"HOLD_EPOCHS"},"early_epochs":len(early),"late_epochs":len(late),"early_end":float(early[-1,0]) if len(early) else None,"late_start":float(late[0,0]) if len(late) else None}
    return out
def refs(store,keys,label):
    ref="B" if label=="A" else "A"
    return {k:store[k][ref]["early"] for k in keys}
def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    store={};receipts={}
    for k in CAL+TEST:
        data,receipts[k]=fetch(SOURCES[k]);store[k]=windows(data,m)
    pos=[];neg=[];calrows=[]
    for k in CAL:
        for label,w in store[k].items():
            for other,r in refs(store,CAL,label).items():
                d=m.distance(w["late"],r)
                calrows.append({"query":k+":"+label,"reference":other,"same":k==other,"distance":d})
                if d is not None:(pos if k==other else neg).append(d)
    policy=m.calibrate(pos,neg)
    rows=[]
    for k in TEST:
        for label,w in store[k].items():
            for mode in ("known","absent"):
                keys=CAL+TEST if mode=="known" else tuple(x for x in CAL+TEST if x!=k)
                r=m.decide(w["late"],refs(store,keys,label),policy["threshold"])
                expected=k if mode=="known" else None
                outcome="HOLD" if r["status"].startswith("HOLD") else ("CORRECT" if r["candidate"]==expected else "ERROR")
                rows.append({"query":k+":"+label,"mode":mode,"expected":expected,"outcome":outcome,"decision":r,"fusion":m.fusion("CONSISTENT" if r["candidate"] else None)})
    counts={mode:{v:sum(r["mode"]==mode and r["outcome"]==v for r in rows) for v in ("CORRECT","ERROR","HOLD")} for mode in ("known","absent")}
    result={"schema":"JANUS.COSMOS.ASYNC_DNA.R53","canonical_revision":REV,"receipts":receipts,"calibration_sources":CAL,"evaluation_sources":TEST,"calibration":policy,"calibration_pairs":calrows,"fingerprints":store,"queries":rows,"counts":counts,"spectral_memory":"NOT_ACQUIRED","geometry_real":"NOT_EVALUATED","aladin_scale":"NOT_RUN","native_training":False,"scientific_verdict":"HOLD","scope":"same-source pairs use disjoint early/late windows; different images; two held-out source families; correlated queries; no calibrated probability"}
    (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in result.items() if k not in ("fingerprints","calibration_pairs")},allow_nan=False))
if __name__=="__main__":main()
