"""R3: gravity-aware research gate; empirical stellar stamp moments and injection pilot."""
import argparse,hashlib,json,sys
from pathlib import Path
from io import BytesIO
import numpy as np
from janus_cosmos_aladin import run,fetch
from janus_cosmos_aladin_r2 import read_bound,load_image,BANDS

RA,DEC=84.8018891,35.0074540
PIN="c2c9b9a91941ed621c7d76bf57550b5825c435d1"
REV="ac6f05eeb9ab588bc7b7c51859afe566585487ff"

def bind(shared):
    p=Path(shared).resolve()/"topa_capsule_gravity.py"
    b=p.read_bytes()
    if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=PIN:raise ValueError("shared module drift")
    sys.path.insert(0,str(p.parent))
    import topa_capsule_gravity as g
    if Path(g.__file__).resolve()!=p:raise ValueError("module mismatch")
    return g

def gaia():
    from astropy.io.votable import parse_single_table
    r,raw=fetch("vizier_gaia","https://vizier.cfa.harvard.edu/viz-bin/votable",{"-source":"I/355/gaiadr3","-c":f"{RA} {DEC}","-c.rs":180,"-out.max":2000,"-out":"Source,RA_ICRS,DE_ICRS,Gmag,pmRA,pmDE"})
    if raw is None:return r,[]
    t=parse_single_table(BytesIO(raw)).to_table(use_names_over_ids=True)
    rows=[]
    for a in t:
        try:
            v=[float(a[k]) for k in ("RA_ICRS","DE_ICRS","Gmag")]
            if np.isfinite(v).all():rows.append((str(a["Source"]),*v))
        except (TypeError,ValueError):continue
    return r,rows

def stamps(data,w,rows,g):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    if not rows:return []
    coords=SkyCoord([r[1] for r in rows]*u.deg,[r[2] for r in rows]*u.deg)
    x,y=w.world_to_pixel(coords)
    out=[]
    for i,(sid,ra,dec,mag) in enumerate(rows):
        if not 11<=mag<=17 or not np.isfinite([x[i],y[i]]).all():continue
        if any(coords[i].separation(coords[j]).arcsec<20 for j in range(len(rows)) if i!=j):continue
        xx,yy=round(float(x[i])),round(float(y[i]))
        if not (8<=xx<data.shape[1]-8 and 8<=yy<data.shape[0]-8):continue
        try:
            m=g.stellar_moments(data[yy-8:yy+9,xx-8:xx+9])
            if np.linalg.norm(np.array(m["centroid_px"])-[8,8])>2:continue
            out.append({"gaia_id":sid,"Gmag":mag,"moments":m,"status":"PSF_PROXY_UNCALIBRATED"})
        except ValueError:continue
    return out

def injections(data,g):
    # Fixed synthetic family on real backgrounds; evaluator uses fixed templates, not a trained classifier.
    from scipy.ndimage import gaussian_filter
    y,x=np.indices((33,33));grid=np.stack([(x-16)*g.ARCSEC,(y-16)*g.ARCSEC],axis=-1)
    point=np.exp(-((x-16)**2+(y-16)**2)/2)
    lens=g.render(grid,6*g.ARCSEC,[.5*g.ARCSEC,0],1.0*g.ARCSEC)
    signals=[gaussian_filter(a,1.2) for a in (point,lens)]
    signals=[a/np.linalg.norm(a-a.mean()) for a in signals]
    templates=[a-a.mean() for a in signals]
    rng=np.random.default_rng(807)
    hidden=[];observations=[]
    for yy in range(0,data.shape[0]-32,33):
        for xx in range(0,data.shape[1]-32,33):
            bg=data[yy:yy+33,xx:xx+33]
            if not np.isfinite(bg).all():continue
            noise=float(1.4826*np.median(abs(bg-np.median(bg))))
            if noise<=0:continue
            label=int(rng.integers(0,2))
            obs=bg+signals[label]*noise*12
            hidden.append(label);observations.append(obs)
            if len(hidden)==24:break
        if len(hidden)==24:break
    preds=[int(np.argmax([float(np.sum((a-a.mean())*t)) for t in templates])) for a in observations]
    return {"cases":len(hidden),"correct":sum(a==b for a,b in zip(hidden,preds)),"truth_sha256":hashlib.sha256(json.dumps(hidden).encode()).hexdigest(),
        "truth":hidden,"predictions":preds,"scope":"synthetic template injection on real backgrounds; same-family evaluator, not independent blind exam"}

def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    g=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    packet=run(RA,DEC,.05,root/"input")
    r,stars=gaia()
    result={"schema":"JANUS.COSMOS.CAPSULE.R3","canonical_revision":REV,"target":"COSMOS-IR-001","gaia_receipt":r,"catalog_rows":len(stars),"bands":{},"gravity":g.evidence_gate(),"scientific_verdict":"HOLD","technosignature":"NOT_ESTABLISHED","learning_authorized":False}
    for i,band in enumerate(BANDS):
        try:
            row=next(q for q in packet["receipts"] if q["source"]==f"hips_{i}")
            raw=read_bound(root/"input",row,f"hips_{i}.raw")
            data,w,meta=load_image(raw)
            result["bands"][band]={"source_sha256":row["sha256"],"metadata":meta,"stellar_moments":stamps(data,w,stars,g),"injections":injections(data,g)}
        except (ValueError,OSError,KeyError) as e:result["bands"][band]={"status":"UNKNOWN","error":str(e)[:200]}
    (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps({"catalog_rows":len(stars),"gaia_status":r.get("status"),"gaia_error":r.get("error"),"bands":{k:{"stars":len(v.get("stellar_moments",[])),"injections":v.get("injections",{})} for k,v in result["bands"].items()},"gravity":result["gravity"]}))
    return 0 if all("injections" in v for v in result["bands"].values()) else 1
if __name__=="__main__":raise SystemExit(main())
