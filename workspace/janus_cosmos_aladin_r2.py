"""R2: coordinate-aligned, provenance-bound morphological screening; no origin verdict."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

BANDS=("DSS2_RED","2MASS_K","ALLWISE_W1")
SURVEYS=("CDS/P/DSS2/red","CDS/P/2MASS/K","CDS/P/AllWISE/W1")
LIMIT=4*1024*1024

def dependencies():
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from scipy import ndimage
    return np,fits,WCS,SkyCoord,u,ndimage

def read_bound(root,row,name):
    if row.get("status")!="TRANSPORT_VALIDATED" or row.get("artifact")!=name:
        raise ValueError("source not transport validated")
    p=root/name
    if p.stat().st_size>LIMIT:
        raise ValueError("source too large")
    raw=p.read_bytes()
    if len(raw)!=row.get("bytes") or hashlib.sha256(raw).hexdigest()!=row.get("sha256"):
        raise ValueError("source hash mismatch")
    return raw

def load_image(raw):
    from io import BytesIO
    np,fits,WCS,*_=dependencies()
    with fits.open(BytesIO(raw),memmap=False) as h:
        h.verify("exception")
        if h[0].header.get("NAXIS")!=2 or any(h[0].header.get("NAXIS"+str(i),0)>512 for i in (1,2)):
            raise ValueError("unsupported FITS shape")
        data=np.asarray(h[0].data,dtype=float)
        w=WCS(h[0].header).celestial
        if not w.has_celestial or w.pixel_n_dim!=2 or min(data.shape)<8:
            raise ValueError("missing celestial WCS")
        meta={k:str(h[0].header[k]) for k in ("DATE-OBS","MJD-OBS","BUNIT","BMAJ","BMIN","TELESCOP","INSTRUME") if k in h[0].header}
    return data,w,meta

def align(data,w,ref,shape):
    np,_,_,_,_,ndi=dependencies()
    yy,xx=np.indices(shape,dtype=float)
    sky=ref.pixel_to_world(xx,yy)
    sx,sy=w.world_to_pixel(sky)
    valid=np.isfinite(sx)&np.isfinite(sy)&(sx>=0)&(sy>=0)&(sx<=data.shape[1]-1)&(sy<=data.shape[0]-1)
    coords=[np.where(valid,sy,0),np.where(valid,sx,0)]
    result=ndi.map_coordinates(data,coords,order=1,mode="constant",cval=np.nan,prefilter=False)
    result[~valid]=np.nan
    return result

def features(data,w):
    np,_,_,_,_,ndi=dependencies()
    valid=np.isfinite(data)
    if valid.mean()<0.5:
        return [],"INSUFFICIENT_COVERAGE"
    med=float(np.median(data[valid]))
    sigma=float(1.4826*np.median(np.abs(data[valid]-med)))
    if not np.isfinite(sigma) or sigma<=0:
        return [],"UNINFORMATIVE_BACKGROUND"
    mask=valid & (data>med+5*sigma)
    labels,n=ndi.label(mask,structure=np.ones((3,3),dtype=int))
    result=[]
    for i,sl in enumerate(ndi.find_objects(labels),1):
        if sl is None: continue
        yy,xx=np.where(labels[sl]==i)
        yy=yy+sl[0].start;xx=xx+sl[1].start
        if len(xx)<4:continue
        cx,cy=float(xx.mean()),float(yy.mean())
        sky=w.pixel_to_world(cx,cy).icrs
        cov=np.cov(np.vstack([xx,yy]),bias=True)
        ev=np.linalg.eigvalsh(cov)
        ratio=float(np.sqrt(max(ev[0],0)/ev[1])) if ev[1]>0 else 0.
        result.append({"ra_deg":float(sky.ra.deg),"dec_deg":float(sky.dec.deg),
          "area_pixels":int(len(xx)),"axis_ratio_pixels":ratio,
          "peak_robust_z":float((data[yy,xx].max()-med)/sigma),
          "edge_contact":bool((xx.min()==0 or yy.min()==0 or xx.max()==data.shape[1]-1 or yy.max()==data.shape[0]-1))})
    result.sort(key=lambda r:(-r["peak_robust_z"],r["ra_deg"],r["dec_deg"]))
    return result[:100],"CAPPED" if len(result)>100 else "SCREENED"

def nearest(target,rows):
    np,_,_,SkyCoord,u,_=dependencies()
    if not rows:return None
    p=SkyCoord(target["ra_deg"]*u.deg,target["dec_deg"]*u.deg,frame="icrs")
    q=SkyCoord([r["ra_deg"] for r in rows]*u.deg,[r["dec_deg"] for r in rows]*u.deg,frame="icrs")
    d=p.separation(q).arcsec
    k=int(np.argmin(d))
    return {"separation_arcsec":float(d[k]),"object":rows[k]}

def catalog(raw):
    from io import StringIO
    import math
    rows=[]
    for r in csv.DictReader(StringIO(raw.decode("utf-8-sig"))):
        try:
            ra,dec=float(r["ra"]),float(r["dec"])
            if math.isfinite(ra) and math.isfinite(dec) and 0<=ra<360 and -90<=dec<=90:
                rows.append({"ra_deg":ra,"dec_deg":dec,"id":r["main_id"],"type":r["otype"]})
        except (ValueError,KeyError,TypeError):continue
    return rows

def screen_candidates(all_features,catalogs):
    """Every band can seed a screening record. Records are not distinct physical objects."""
    result=[]
    for seed in BANDS:
        for base in all_features[seed]:
            matches={b:nearest(base,all_features[b]) for b in BANDS if b!=seed}
            coincidences=sum(m is not None and m["separation_arcsec"]<=10 for m in matches.values())
            result.append({"seed_band":seed,"reference":base,"other_bands_nearest":matches,
                "coincidences_within_10_arcsec":coincidences,"nearest_simbad":nearest(base,catalogs),
                "classification":"UNRESOLVED_SCREENING_FEATURE","natural_explanations_unexcluded":["stars_or_galaxy_structure","PSF_or_diffraction","resampling_or_background","catalog_incompleteness"],
                "technosignature":False,"scientific_verdict":"HOLD"})
    return result

def analyze(root):
    np,*_=dependencies()
    root=Path(root)
    receipt_bytes=(root/"receipt.json").read_bytes()
    receipt=json.loads(receipt_bytes)
    if receipt.get("schema")!="JANUS.COSMOS.CDS.R1" or receipt.get("frame")!="ICRS":
        raise ValueError("incompatible receipt")
    rows={r["source"]:r for r in receipt["receipts"]}
    packet={"schema":"JANUS.COSMOS.ALADIN.R2","source_receipt_sha256":hashlib.sha256(receipt_bytes).hexdigest(),
        "scientific_verdict":"HOLD","learning_authorized":False,"independent_replication":False,
        "psf_matched":False,"photometrically_calibrated":False,"epoch_comparison":"HOLD",
        "bands":{},"candidates":[],"status":"UNKNOWN"}
    images={}
    for i,band in enumerate(BANDS):
        key=f"hips_{i}"
        try:
            r=rows[key]
            if r["query"]["hips"]!=SURVEYS[i]:raise ValueError("survey mismatch")
            raw=read_bound(root,r,key+".raw")
            images[band]=load_image(raw)
            packet["bands"][band]={"source_sha256":r["sha256"],"metadata":images[band][2],"status":"LOADED"}
        except (ValueError,OSError,KeyError,TypeError) as e:
            packet["bands"][band]={"status":"UNKNOWN","error":str(e)[:200]}
    if len(images)!=3:return packet
    data,ref,_=images[BANDS[0]]
    catalogs=[]
    try:
        catalogs=catalog(read_bound(root,rows["simbad"],"simbad.raw"))
        packet["catalog_status"]="CAPPED_OR_INCOMPLETE"
        packet["catalog_rows"]=len(catalogs)
    except (ValueError,OSError,KeyError,TypeError):
        packet["catalog_status"]="UNKNOWN"
    all_features={}
    for band,(data_i,w,_) in images.items():
        a=align(data_i,w,ref,data.shape)
        feats,status=features(a,ref)
        all_features[band]=feats
        packet["bands"][band].update({"status":status,"coverage":float(np.isfinite(a).mean()),"features":feats})
    packet["candidates"]=screen_candidates(all_features,catalogs)
    packet["status"]="SCREENING_ONLY" if all(x["status"] in ("SCREENED","CAPPED") for x in packet["bands"].values()) else "PARTIAL_SCREENING"
    return packet

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--input",required=True)
    p.add_argument("--out",required=True)
    args=p.parse_args()
    packet=analyze(args.input)
    with open(args.out,"x") as f:json.dump(packet,f,indent=2,allow_nan=False)
    print(json.dumps({"status":packet["status"],"features":{b:len(r.get("features",[])) for b,r in packet["bands"].items()},"candidates":len(packet["candidates"]),"catalog_rows":packet.get("catalog_rows"),"scientific_verdict":packet["scientific_verdict"]}))
    return 0 if packet["status"]=="SCREENING_ONLY" else 1

if __name__=="__main__":raise SystemExit(main())
