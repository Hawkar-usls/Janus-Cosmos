"""LIGHT DNA pilot: two known lenses, source retrieval on chronological holdout."""
import argparse,hashlib,json,sys
from pathlib import Path
from urllib.request import Request,build_opener
import numpy as np
from janus_cosmos_aladin import NoRedirect,run
from janus_cosmos_relativistic import URL,parse
PINS={"topa_capsule_gravity.py":"c2c9b9a91941ed621c7d76bf57550b5825c435d1","topa_capsule_relativistic.py":"1fbab9b4cf17129ca4e56978083317c678ffa710","topa_capsule_photon_history.py":"896bf8bb8b859266c86b92c9cfc3d32fac767082","topa_capsule_light_dna.py":"362f40a66929fb39827780f1c6abe9cfe16e491b"}
REV="bbd4235b29f71956dfc2015083ade5af4c23278e"
SOURCES={"RXJ1131":URL,"HE0435":"https://www.epfl.ch/labs/lastro/wp-content/uploads/2019/08/HE0435_Bonvin2016.rdb_.txt"}

def bind(shared):
    p=Path(shared).resolve()
    for name,sha in PINS.items():
        b=(p/name).read_bytes()
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=sha:raise ValueError("shared drift")
    sys.path.insert(0,str(p))
    import topa_capsule_light_dna as m
    if Path(m.__file__).resolve()!=p/"topa_capsule_light_dna.py":raise ValueError("wrong module")
    return m

def fetch(url):
    with build_opener(NoRedirect()).open(Request(url,headers={"User-Agent":"JANUS bounded research"}),timeout=30) as r:
        b=r.read(1048577)
        if r.status!=200 or len(b)>1048576:raise ValueError("transport")
    return parse(b),hashlib.sha256(b).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    data={};receipts={}
    for key,url in SOURCES.items():
        arr,sha=fetch(url);data[key]=arr;receipts[key]={"url":url,"sha256":sha,"epochs":len(arr)}
    lo=max(v[0,0] for v in data.values());hi=min(v[-1,0] for v in data.values())
    cut=lo+2*(hi-lo)/3
    train={k:v[(v[:,0]>=lo)&(v[:,0]<cut)] for k,v in data.items()}
    test={k:v[(v[:,0]>=cut)&(v[:,0]<=hi)] for k,v in data.items()}
    refs_train={k:v[:,[0,3]] for k,v in train.items()};refs_test={k:v[:,[0,3]] for k,v in test.items()}
    records=[]
    for key in data:
        for label,col in (("A",1),("C",5),("D",7)):
            q=train[key][:,[0,col]]
            fits={k:m.fit(q,v)[:8] for k,v in refs_train.items()}
            if any(not f for f in fits.values()):
                result={"status":"HOLD_TRAIN_SUPPORT","scores":{}}
            else:
                result=m.compare(test[key][:,[0,col]],refs_test,{k:f[0]["lag_days"] for k,f in fits.items()})
            winner=result.get("ranking",[None])[0]
            records.append({"query":key+":"+label,"expected_reference":key,"prediction":winner,"correct":winner==key if winner else None,"fit_alternatives":fits,"evaluation":result,"fingerprint":m.fingerprint(provenance={**receipts[key],"image":label},temporal={"fit_alternatives":fits,"evaluation":result})})
    evaluated=[x for x in records if x["correct"] is not None]
    # Existing known lens control; no inferred geometric identity or cross-band feature match.
    r=run(172.9647446,-12.5329767,.005,root/"aladin")
    aladin={"receipt_sha256":hashlib.sha256((root/"aladin/receipt.json").read_bytes()).hexdigest(),"transport_validated":sum(x["status"]=="TRANSPORT_VALIDATED" for x in r["receipts"]),"source_count":len(r["receipts"])}
    report={"schema":"JANUS.COSMOS.LIGHT_DNA.R51","canonical_revision":REV,"receipts":receipts,"split":{"common_start_mhjd":float(lo),"cut_mhjd":float(cut),"end_mhjd":float(hi),"train_epochs":{k:len(v) for k,v in train.items()},"holdout_epochs":{k:len(v) for k,v in test.items()}},"queries":records,"evaluated":len(evaluated),"correct":sum(x["correct"] for x in evaluated),"wrong":sum(not x["correct"] for x in evaluated),"abstained":len(records)-len(evaluated),"aladin":aladin,"scope":"two known sources; retrospective ranking, not calibrated identity probability; no independent blind exam","scientific_verdict":"HOLD","native_training":False}
    (root/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({**{k:v for k,v in report.items() if k!="queries"},"queries":[{k:x[k] for k in ("query","expected_reference","prediction","correct","evaluation")} for x in records]},allow_nan=False))
    if aladin["transport_validated"]!=aladin["source_count"]:raise SystemExit(1)
if __name__=="__main__":main()
