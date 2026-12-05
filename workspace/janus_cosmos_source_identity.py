"""Open-set pilot with published light curves. Fixed thresholds, not independent blind test."""
import argparse,hashlib,json,sys
from pathlib import Path
from urllib.request import Request,build_opener
import numpy as np
from janus_cosmos_aladin import NoRedirect,run
from janus_cosmos_light_dna import SOURCES as BASE
SOURCES={**BASE,"J1001":"https://www.epfl.ch/labs/lastro/wp-content/uploads/2019/08/J1001_Rathnakumar2013.rdb_-1.txt","J1206":"https://www.epfl.ch/labs/lastro/wp-content/uploads/2019/08/J1206_Eulaers2013.rdb_-1.txt","HS2209":"https://www.epfl.ch/labs/lastro/wp-content/uploads/2019/08/HS2209_Eulaers2013.rdb_-1.txt"}
PINS={"topa_capsule_gravity.py":"c2c9b9a91941ed621c7d76bf57550b5825c435d1","topa_capsule_relativistic.py":"1fbab9b4cf17129ca4e56978083317c678ffa710","topa_capsule_photon_history.py":"896bf8bb8b859266c86b92c9cfc3d32fac767082","topa_capsule_light_dna.py":"362f40a66929fb39827780f1c6abe9cfe16e491b","topa_capsule_source_identity.py":"0d2e1423bd3cb59070d6702f35bf3a0e0600631b"}
REV="950eab82f093cd78b69dd55e4f4e4f9865538001"
def bind(shared):
    p=Path(shared).resolve()
    for name,sha in PINS.items():
        b=(p/name).read_bytes()
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=sha:raise ValueError("shared drift")
    sys.path.insert(0,str(p))
    import topa_capsule_source_identity as m
    import topa_capsule_light_dna as dna
    if Path(m.__file__).resolve()!=p/"topa_capsule_source_identity.py":raise ValueError("module path")
    return m,dna

def fetch(url):
    with build_opener(NoRedirect()).open(Request(url,headers={"User-Agent":"JANUS bounded research"}),timeout=30) as r:
        b=r.read(1048577)
        if r.status!=200 or len(b)>1048576:raise ValueError("transport")
    lines=b.decode("utf-8-sig").splitlines()
    header=lines[0].split()
    names=[x[4:] for x in header if x.startswith("mag_") and "magerr_"+x[4:] in header]
    if "mhjd" not in header or len(names)<2:raise ValueError("header: "+repr(header))
    curves={}
    for name in names:
        t,m,e=[header.index(x) for x in ("mhjd","mag_"+name,"magerr_"+name)]
        data=[]
        for line in lines[2:]:
            fields=line.split()
            try:
                a=[float(fields[i]) for i in (t,m,e)]
                if np.isfinite(a).all() and 0<a[2]<1:data.append(a[:2])
            except (ValueError,IndexError):continue
        arr=np.array(sorted(data))
        if len(arr)>=60:
            _,idx=np.unique(arr[:,0],return_index=True);curves[name]=arr[idx]
    if len(curves)<2:raise ValueError("insufficient images")
    return curves,{"url":url,"sha256":hashlib.sha256(b).hexdigest(),"epochs_by_image":{k:len(v) for k,v in curves.items()}}

def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m,dna=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    data={};receipts={};errors={}
    for key,url in SOURCES.items():
        try:data[key],receipts[key]=fetch(url)
        except Exception as e:errors[key]=str(e)
    if not all(k in data for k in ("RXJ1131","HE0435")):raise ValueError("reference source unavailable: "+repr(errors))
    library={k:data[k]["B"] for k in ("RXJ1131","HE0435")}
    records=[]
    for key,images in data.items():
        for label,q in images.items():
            if key in library and label=="B":continue
            lo=max(q[0,0],*(v[0,0] for v in library.values()));hi=min(q[-1,0],*(v[-1,0] for v in library.values()));cut=lo+2*(hi-lo)/3
            train=q[(q[:,0]>=lo)&(q[:,0]<cut)];test=q[(q[:,0]>=cut)&(q[:,0]<=hi)]
            tr={k:v[(v[:,0]>=lo)&(v[:,0]<cut)] for k,v in library.items()};te={k:v[(v[:,0]>=cut)&(v[:,0]<=hi)] for k,v in library.items()}
            fits={}
            if min(len(train),len(test),*(len(v) for v in tr.values()),*(len(v) for v in te.values()))<30:
                result={"decision":{"status":"HOLD_EPOCHS","candidate":None}}
            else:
                fits={k:dna.fit(train,v)[:8] for k,v in tr.items()}
                result=m.assess(test,te,{k:v[0]["lag_days"] for k,v in fits.items()}) if all(fits.values()) else {"decision":{"status":"HOLD_TRAIN_SUPPORT","candidate":None}}
            d=result["decision"];expected=key if key in library else None
            outcome="HOLD" if d["status"].startswith("HOLD") else ("CORRECT" if d["candidate"]==expected else "ERROR")
            records.append({"query":key+":"+label,"expected":expected,"outcome":outcome,"decision":d,"comparison":result.get("comparison"),"alternatives":fits,"fingerprint":dna.fingerprint(provenance={**receipts[key],"image":label},temporal=result)})
    counts={s:{o:sum((r["expected"] is not None)==(s=="known") and r["outcome"]==o for r in records) for o in ("CORRECT","ERROR","HOLD")} for s in ("known","unknown")}
    r=run(172.9647446,-12.5329767,.005,root/"aladin")
    aladin={"transport_validated":sum(x["status"]=="TRANSPORT_VALIDATED" for x in r["receipts"]),"source_count":len(r["receipts"]),"receipt_sha256":hashlib.sha256((root/"aladin/receipt.json").read_bytes()).hexdigest(),"scope":"one known lens control; no skywide identity classification"}
    report={"schema":"JANUS.COSMOS.SOURCE_IDENTITY.R52","canonical_revision":REV,"receipts":receipts,"unavailable":errors,"library":list(library),"counts":counts,"queries":records,"aladin":aladin,"scope":"fixed thresholds; unknown sources absent from reference library; same query epochs; retrospective test, no blind claim","spectral_real":False,"geometry_real":False,"native_training":False,"scientific_verdict":"HOLD"}
    (root/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({**{k:v for k,v in report.items() if k!="queries"},"queries":[{k:r[k] for k in ("query","expected","outcome","decision","comparison")} for r in records]},allow_nan=False))
    if aladin["transport_validated"]!=aladin["source_count"] or not any(k not in library for k in data):raise SystemExit(1)
if __name__=="__main__":main()
