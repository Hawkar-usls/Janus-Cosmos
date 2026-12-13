"""Sky-field held-out reconstruction pilot; extra blur is simulated, not instrument PSF."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
from janus_cosmos_aladin import run
from janus_cosmos_aladin_r2 import BANDS,read_bound,load_image,analyze
PINS={"topa_capsule_hyper_retina.py":"2e22a0cb798c3ccfa6db4fb5ebca408de027590c","topa_capsule_spectral.py":"a0ea80f0fc4f4cc6855b74bd4aff7bc4d86571c6"}
REV="38deda947d1ccd03af9a72cf9aa3ec6142b6347c"
FIELDS=[("M31_CONTROL",10.684,41.269,"train"),("ORION_CONTROL",83.822,-5.391,"train"),("IR001",84.8018891,35.0074540,"test"),("RXJ1131",172.9647446,-12.5329767,"test")]
def bind(shared):
    p=Path(shared).resolve()
    for n,s in PINS.items():
        b=(p/n).read_bytes()
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=s:raise ValueError("shared drift")
    sys.path.insert(0,str(p));import topa_capsule_hyper_retina as m
    if Path(m.__file__).resolve()!=p/"topa_capsule_hyper_retina.py":raise ValueError("module path")
    return m
def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    data={};receipts={};fusion={}
    for name,ra,dec,split in FIELDS:
        dest=root/name;packet=run(ra,dec,.05,dest);data[name]={};receipts[name]={}
        for i,band in enumerate(BANDS):
            try:
                r=next(x for x in packet["receipts"] if x["source"]==f"hips_{i}")
                raw=read_bound(dest,r,f"hips_{i}.raw");v,w,meta=load_image(raw)
                if not np.isfinite(v).all():raise ValueError("nonfinite grid")
                data[name][band]=v[:v.shape[0]//2*2,:v.shape[1]//2*2]
                receipts[name][band]={"sha256":r["sha256"],"shape":list(v.shape),"status":"LOADED"}
            except Exception as e:receipts[name][band]={"status":"HOLD","error":str(e)[:180]}
        try:
            packet2=analyze(dest);fusion[name]={"status":packet2["status"],"native_candidate_records":len(packet2["candidates"]),"multi_band_coincidences":sum(x["coincidences_within_10_arcsec"]==2 for x in packet2["candidates"]),"psf_matched":False,"authority":"NATIVE_GRID_SCREENING_ONLY"}
        except Exception as e:fusion[name]={"status":"HOLD","error":str(e)[:180]}
    trials=[]
    for band in BANDS:
        train=[data[n][band] for n,_,_,s in FIELDS if s=="train" and band in data[n]]
        for n,_,_,s in FIELDS:
            if s!="test" or band not in data[n] or len(train)!=2:continue
            r=m.benchmark(train,data[n][band])
            trials.append({"field":n,"band":band,"methods":r})
    result={"schema":"JANUS.COSMOS.HYPER_RETINA.R56","canonical_revision":REV,"receipts":receipts,"fields":[{"id":n,"split":s} for n,_,_,s in FIELDS],"trials":trials,"native_fusion":fusion,"nvidia":{"status":"HOLD_HOSTED_VSR_AND_METER_UNVERIFIED","requests":0,"prior_key_receipt":"https://github.com/Hawkar-usls/Janus-Demiurge/blob/b76cf7ee3e81aceb1b2f9d58c36208530093c97f/key-history/metabolism/47562452047-nvidia.json","prior_model":"nvidia/nemotron-3.5-embed-1b","prior_meter":"UNAVAILABLE","paid_fallback":False},"scope":"two disjoint training fields and two held-out fields; extra Gaussian PSF sigma .65 native pixels plus 2x box sampling; MLP trained from scratch per band/trial; no actual instrument PSF, physical resolution or native JANUS weight change","scientific_verdict":"HOLD"}
    (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False));print(json.dumps(result,allow_nan=False))
    if len(trials)!=6:raise SystemExit(1)
if __name__=="__main__":main()
