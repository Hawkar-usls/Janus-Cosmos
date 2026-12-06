"""R5.5 native SDSS spectra and real FITS spatial upsampling controls."""
import argparse,hashlib,json,sys
from pathlib import Path
from io import BytesIO
from urllib.request import Request,build_opener
import numpy as np
from astropy.io import fits
from janus_cosmos_aladin import NoRedirect,run
from janus_cosmos_aladin_r2 import read_bound,load_image,BANDS
REV="ebbaca393e24960720ce420bc624e89e9c459d27"
PIN="a0ea80f0fc4f4cc6855b74bd4aff7bc4d86571c6"
IDS=("3586-55181-0016","3609-55201-0646","3661-55614-0020")
BASES=("https://dr17.sdss.org/sas/dr17/eboss/spectro/redux/v5_13_2/spectra/lite/","https://data.sdss3.org/sas/dr12/boss/spectro/redux/v5_7_0/spectra/lite/")
def sha(b):return hashlib.sha256(b).hexdigest()
def bind(shared):
    p=Path(shared).resolve()/"topa_capsule_spectral.py";b=p.read_bytes()
    if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=PIN:raise ValueError("shared drift")
    sys.path.insert(0,str(p.parent));import topa_capsule_spectral as m
    if Path(m.__file__).resolve()!=p:raise ValueError("module path")
    return m
def spectrum(sid,m,root):
    errors=[]
    for base in BASES:
        url=base+sid.split("-")[0]+"/spec-"+sid+".fits"
        try:
            with build_opener(NoRedirect()).open(Request(url,headers={"User-Agent":"JANUS bounded public science"}),timeout=15) as r:
                raw=r.read(4194305)
                if r.status!=200 or len(raw)>4194304:raise ValueError("transport budget")
            with fits.open(BytesIO(raw),memmap=False) as h:
                h.verify("exception");d=h["COADD"].data
                w=10**np.asarray(d["loglam"],float);f=np.asarray(d["flux"],float);iv=np.asarray(d["ivar"],float)
                if "and_mask" in d.names:iv=np.where(d["and_mask"]==0,iv,0.)
                peaks=m.spectral_peaks(w,f,iv);pred=m.redshift(peaks)
                # Pipeline labels accessed only after spectral candidate computation.
                ref=next((e for e in h if hasattr(e,"columns") and {"Z","ZWARNING","CLASS"}.issubset({n.upper() for n in e.columns.names}) and len(e.data)==1),None)
                if ref is not None:
                    row=ref.data[0];z=float(row["Z"]);zw=int(row["ZWARNING"]);kind=str(row["CLASS"]).strip()
                    if not np.isfinite(z):z=None
                else:z=zw=kind=None
                hdus=[e.name for e in h]
            best=pred["alternatives"][0]["z"] if pred["alternatives"] else None
            (root/("spec-"+sid+".fits")).write_bytes(raw)
            return {"id":sid,"status":"RETRIEVED","url":url,"sha256":sha(raw),"bytes":len(raw),"samples":len(w),"peaks":peaks,"prediction":pred,"pipeline_reference":{"z":z,"zwarning":zw,"class":kind,"hdus":hdus},"absolute_z_error":abs(best-z) if best is not None and z is not None and zw==0 else None,"previous_errors":errors}
        except Exception as e:errors.append({"url":url,"error":str(e)[:250]})
    return {"id":sid,"status":"HOLD_TRANSPORT","errors":errors}
def image_trial(a,m):
    if not np.isfinite(a).all():return {"status":"HOLD_NONFINITE"}
    h,w=a.shape;truth=a[:h//2*2,:w//2*2];h,w=truth.shape
    low=truth.reshape(h//2,2,w//2,2).mean((1,3))
    nearest=np.repeat(np.repeat(low,2,0),2,1);bilinear=m.upsample(low,2)
    norm=max(float(np.sqrt(np.mean((truth-np.median(truth))**2))),1e-12)
    score=lambda x:float(np.sqrt(np.mean((x-truth)**2))/norm)
    return {"status":"EVALUATED","native_shape":list(truth.shape),"degraded_shape":list(low.shape),"nearest_nrmse":score(nearest),"bilinear_nrmse":score(bilinear),"audit":m.audit(low,bilinear,2),"scope":"synthetic 2x block degradation of real FITS; native grid reference, no claim of new physical resolution"}
def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    specs=[spectrum(s,m,root) for s in IDS]
    packet=run(84.8018891,35.0074540,.05,root/"aladin")
    bands={}
    for i,name in enumerate(BANDS):
        try:
            r=next(q for q in packet["receipts"] if q["source"]==f"hips_{i}")
            raw=read_bound(root/"aladin",r,f"hips_{i}.raw");data,w,meta=load_image(raw)
            bands[name]={"sha256":sha(raw),"trial":image_trial(data,m),"metadata":meta}
        except Exception as e:bands[name]={"status":"HOLD","error":str(e)[:250]}
    result={"schema":"JANUS.COSMOS.SPECTRAL_RECOVERY.R55","canonical_revision":REV,"spectra":specs,"bands":bands,"nvidia":{"status":"HOLD_HOSTED_ENDPOINT_UNVERIFIED","requests":0,"paid_authorized":False,"candidate":"NVIDIA Video Super Resolution NIM","authority":"VISUALIZATION_ONLY"},"spectral_identity":"NOT_EVALUATED","scientific_verdict":"HOLD","native_training":False}
    (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps(result,allow_nan=False))
if __name__=="__main__":main()
