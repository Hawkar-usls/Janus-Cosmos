"""R5.7 split by field, stored weights, calibration-only route and spectral pilot."""
import argparse,hashlib,json,sys,time
from pathlib import Path
from io import BytesIO
from urllib.request import Request,build_opener
import numpy as np
from astropy.io import fits
from janus_cosmos_aladin import run,NoRedirect
from janus_cosmos_aladin_r2 import BANDS,read_bound,load_image,features
from janus_cosmos_spectral_recovery import IDS,BASES
REV="9f175d3a5e599a20a6404f8697e7dd9418a9883b"
PINS={"topa_capsule_hyper_retina.py":"2e22a0cb798c3ccfa6db4fb5ebca408de027590c","topa_capsule_spectral.py":"a0ea80f0fc4f4cc6855b74bd4aff7bc4d86571c6","topa_capsule_super_vision.py":"d9b4c62daf113386e59d5d5b8bba1f9b507bb6b1"}
FIELDS=[("M31",10.684,41.269,"train"),("PLEIADES",56.75,24.12,"train"),("M33",23.462,30.66,"cal"),("IR001",84.8018891,35.0074540,"test"),("RXJ1131",172.9647446,-12.5329767,"test")]
SIGMA=.65
def bind(shared):
    p=Path(shared).resolve()
    for name,sha in PINS.items():
        b=(p/name).read_bytes()
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=sha:raise ValueError("shared drift")
    sys.path.insert(0,str(p));import topa_capsule_super_vision as m
    if Path(m.__file__).resolve()!=p/"topa_capsule_super_vision.py":raise ValueError("wrong module")
    return m
def spec(sid,m):
    url=BASES[0]+sid.split("-")[0]+"/spec-"+sid+".fits"
    try:
        with build_opener(NoRedirect()).open(Request(url,headers={"User-Agent":"JANUS bounded public science"}),timeout=20) as r:
            raw=r.read(4194305)
            if r.status!=200 or len(raw)>4194304:raise ValueError("transport")
        with fits.open(BytesIO(raw),memmap=False) as h:
            h.verify("exception");d=h["COADD"].data
            w=10**np.asarray(d["loglam"],float);f=np.asarray(d["flux"],float);iv=np.asarray(d["ivar"],float)
            if "and_mask" in d.names:iv=np.where(d["and_mask"]==0,iv,0.)
            peaks=m.broad_peaks(w,f,iv);pred=m.redshift(peaks)
            ref=next((e for e in h if hasattr(e,"columns") and {"Z","ZWARNING","CLASS"}.issubset({n.upper() for n in e.columns.names}) and len(e.data)==1),None)
            z=float(ref.data[0]["Z"]) if ref is not None else None
            zw=int(ref.data[0]["ZWARNING"]) if ref is not None else None
        if z is not None and not np.isfinite(z):z=None
        best=pred["alternatives"][0]["z"] if pred["alternatives"] else None
        return {"id":sid,"url":url,"sha256":hashlib.sha256(raw).hexdigest(),"samples":len(w),"peaks":peaks,"prediction":pred,"reference_z":z,"zwarning":zw,"absolute_z_error":abs(best-z) if best is not None and z is not None and zw==0 else None,"scope":"previously used sources, not blind"}
    except Exception as e:return {"id":sid,"status":"HOLD","error":str(e)[:250]}
def score(a,model,m):
    low=m.h.forward(a,SIGMA);result={}
    for k in ("bilinear","bicubic","psf_inverse","mlp"):
        start=time.perf_counter()
        if k=="bilinear":v=m.h.upsample(low,2)
        elif k=="bicubic":v=m.zoom(low,2,order=3,grid_mode=True,mode="reflect")
        elif k=="psf_inverse":v=m.h.inverse(low,SIGMA)
        else:v=m.h.predict(low,model)
        sec=time.perf_counter()-start
        result[k]={**m.h.evaluate(a,low,v,SIGMA),"seconds":sec}
    return result
def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    data={};receipts={};screen={}
    for name,ra,dec,split in FIELDS:
        dest=root/name;packet=run(ra,dec,.05,dest);data[name]={};receipts[name]={};screen[name]={}
        for i,band in enumerate(BANDS):
            try:
                r=next(x for x in packet["receipts"] if x["source"]==f"hips_{i}")
                raw=read_bound(dest,r,f"hips_{i}.raw");v,w,meta=load_image(raw)
                crop,box=m.finite_crop(v);data[name][band]=crop
                receipts[name][band]={"sha256":r["sha256"],"crop_yxhw":box,"valid_fraction":float(np.isfinite(v).mean()),"status":"LOADED"}
                if split=="test":
                    f,status=features(v,w);screen[name][band]={"status":status,"records":f,"authority":"ORIGINAL_FITS_SCREENING_ONLY","physical_origin":"UNKNOWN"}
            except Exception as e:receipts[name][band]={"status":"HOLD","error":str(e)[:200]}
    bands={}
    for band in BANDS:
        try:
            if any(band not in data[n] for n,_,_,_ in FIELDS):raise ValueError("field coverage")
            train=[n for n,_,_,s in FIELDS if s=="train"]
            start=time.perf_counter()
            model=m.h.train([(m.h.forward(data[n][band],SIGMA),data[n][band]) for n in train])
            training_seconds=time.perf_counter()-start
            record=m.pack(model,band,[receipts[n][band]["sha256"] for n in train])
            path=root/("weights_"+band+".json");path.write_text(json.dumps(record,allow_nan=False))
            model=m.unpack(json.loads(path.read_text()),band)
            cal=score(data["M33"][band],model,m);route=m.route(cal)
            test={n:score(data[n][band],model,m) for n,_,_,s in FIELDS if s=="test"}
            bands[band]={"status":"EVALUATED","weights_sha256":record["sha256"],"training_seconds":training_seconds,"calibration":cal,"route":route,"test":test,"psf":"SIMULATED_EXTRA_GAUSSIAN_NOT_INSTRUMENT_CALIBRATION"}
        except Exception as e:bands[band]={"status":"HOLD","error":str(e)[:200]}
    result={"schema":"JANUS.COSMOS.SUPER_VISION.R57","canonical_revision":REV,"receipts":receipts,"bands":bands,"native_screen":screen,"spectra":[spec(s,m) for s in IDS],"nvidia_requests":0,"paid_fallback":False,"scientific_verdict":"HOLD","native_training":False,"scope":"stored research MLP weights; separate train/calibration/test fields, finite crops only; no instrument PSF calibration, independent blind spectral exam, all-sky autonomy or new measured resolution"}
    (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False));print(json.dumps({**result,"native_screen":{n:{b:{"status":v["status"],"records":len(v["records"])} for b,v in q.items()} for n,q in screen.items()}},allow_nan=False))
    if any(v["status"]!="EVALUATED" for v in bands.values()):raise SystemExit(1)
if __name__=="__main__":main()
