"""Empirical effective image PSF proxies. Not an instrument kernel calibration."""
import argparse,hashlib,json,sys
from pathlib import Path
from io import BytesIO
import numpy as np
from astropy.io.votable import parse_single_table
from astropy.wcs.utils import proj_plane_pixel_scales
from janus_cosmos_aladin import run,fetch
from janus_cosmos_aladin_r2 import BANDS,read_bound,load_image
from janus_cosmos_capsule_r3 import stamps
REV="fc8e3a2547c60cefdb2935a5efccbb0a514fe2ea"
PIN="c2c9b9a91941ed621c7d76bf57550b5825c435d1"
FIELDS=(("M33",23.462,30.66),("IR001",84.8018891,35.0074540))
def bind(shared):
    p=Path(shared).resolve()/"topa_capsule_gravity.py";b=p.read_bytes()
    if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=PIN:raise ValueError("shared drift")
    sys.path.insert(0,str(p.parent));import topa_capsule_gravity as g
    if Path(g.__file__).resolve()!=p:raise ValueError("module path")
    return g
def catalog(ra,dec):
    r,raw=fetch("vizier_gaia","https://vizier.cfa.harvard.edu/viz-bin/votable",{"-source":"I/355/gaiadr3","-c":f"{ra} {dec}","-c.rs":180,"-out.max":2000,"-out":"Source,RA_ICRS,DE_ICRS,Gmag,pmRA,pmDE"})
    if raw is None:return r,[]
    rows=[]
    for a in parse_single_table(BytesIO(raw)).to_table(use_names_over_ids=True):
        try:
            vals=[float(a[k]) for k in ("RA_ICRS","DE_ICRS","Gmag","pmRA","pmDE")]
            if np.isfinite(vals).all() and np.hypot(*vals[3:])<=10:rows.append((str(a["Source"]),*vals[:3]))
        except (TypeError,ValueError):continue
    return r,rows
def summary(star_rows,w):
    a=np.asarray([s["moments"]["moment_sigma_px"] for s in star_rows],float)
    if len(a)==0:return {"status":"HOLD_NO_STARS","n":0}
    pix=np.asarray(proj_plane_pixel_scales(w),float)*3600
    return {"status":"EFFECTIVE_PSF_PROXY" if len(a)>=5 else "HOLD_LOW_SUPPORT","n":len(a),"median_moment_sigma_px":np.median(a,axis=0).tolist(),"q16_px":np.quantile(a,.16,axis=0).tolist(),"q84_px":np.quantile(a,.84,axis=0).tolist(),"pixel_scales_arcsec":pix.tolist(),"scope":"resampled survey images; no saturation or epoch calibration; not full PSF kernel"}
def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    g=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False);results={}
    for name,ra,dec in FIELDS:
        packet=run(ra,dec,.05,root/name);rec,stars=catalog(ra,dec);bands={}
        for i,band in enumerate(BANDS):
            try:
                row=next(q for q in packet["receipts"] if q["source"]==f"hips_{i}")
                raw=read_bound(root/name,row,f"hips_{i}.raw");v,w,meta=load_image(raw)
                measurements=stamps(v,w,stars,g)
                bands[band]={"image_sha256":row["sha256"],"summary":summary(measurements,w),"stars":measurements}
            except Exception as e:bands[band]={"status":"HOLD","error":str(e)[:180]}
        results[name]={"catalog_receipt":rec,"low_pm_catalog_rows":len(stars),"bands":bands}
    result={"schema":"JANUS.COSMOS.EFFECTIVE_PSF.R57","canonical_revision":REV,"fields":results,"scientific_verdict":"HOLD","admission":"PROXY_ONLY","restoration_kernel_authorized":False}
    (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps({**result,"fields":{n:{"catalog_rows":x["low_pm_catalog_rows"],"bands":{b:v.get("summary",v) for b,v in x["bands"].items()}} for n,x in results.items()}},allow_nan=False))
if __name__=="__main__":main()
