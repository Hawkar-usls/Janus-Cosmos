"""Blind image source detection and bounded field-level cross-identification.
Detection uses only native survey pixels, never upscaled images.
"""
import json, pathlib, hashlib, datetime, os, io, csv, math, time
import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter, zoom
from astropy.io import fits, ascii
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
import janus_cat_log as cat
import janus_cosmos_aladin as aladin

ROOT=cat.ROOT
SURVEYS=("CDS/P/DSS2/red","CDS/P/DSS2/blue","CDS/P/2MASS/K")
CATS=("SIMBAD","Gaia_DR3","2MASS","AllWISE")
FOV=.05; RADIUS=.05; MATCH=5.
def fetch_image(a,b,survey):
    q=dict(hips=survey,ra=a,dec=b,fov=FOV,width=256,height=256,projection="TAN",coordsys="icrs",format="fits")
    r,raw=aladin.fetch("hips_blind",aladin.FITS,q)
    if raw is None: return r,None,None,None
    try:
        with fits.open(io.BytesIO(raw)) as h:
            h.verify("exception"); z=np.squeeze(h[0].data).astype(float); w=WCS(h[0].header).celestial
        assert z.shape==(256,256) and w.has_celestial and np.isfinite(z).mean()>.99
        offset=w.pixel_to_world(127.5,127.5).separation(SkyCoord(a,b,unit="deg")).arcsec
        assert offset<3 and np.nanstd(z)>0
        r.update(status="FITS_WCS_PASS",survey=survey,center_offset_arcsec=float(offset))
        return r,z,w,raw
    except Exception as e:r.update(status="UNKNOWN",error=repr(e));return r,None,None

def detect(z,w):
    # Multi-pixel positive compact peaks against robust local high-pass background.
    x=np.nan_to_num(z,nan=float(np.nanmedian(z)))
    hp=gaussian_filter(x,.8)-gaussian_filter(x,7)
    med=np.median(hp);mad=1.4826*np.median(abs(hp-med))
    if not np.isfinite(mad) or mad<=0:raise ValueError("invalid background")
    k=(hp==maximum_filter(hp,7))&(hp>med+7*mad)
    k[:10]=False;k[-10:]=False;k[:,:10]=False;k[:,-10:]=False
    ys,xs=np.where(k)
    points=[]
    for y,x in zip(ys,xs):
        patch=hp[y-2:y+3,x-2:x+3];weights=np.maximum(patch-med,0)
        if np.sum(patch>med+3*mad)<3:continue
        yy,xx=np.mgrid[y-2:y+3,x-2:x+3]
        cx=float((xx*weights).sum()/weights.sum());cy=float((yy*weights).sum()/weights.sum())
        co=w.pixel_to_world(cx,cy)
        points.append({"ra":float(co.ra.deg),"dec":float(co.dec.deg),"x":cx,"y":cy,"peak_local_mad":float((hp[y,x]-med)/mad)})
    return sorted(points,key=lambda x:-x["peak_local_mad"])

def catalog_field(a,b,name):
    region=f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a},{b},{RADIUS}))=1"
    if name in ("SIMBAD","Gaia_DR3"):
        key="main_id" if name=="SIMBAD" else "source_id"
        table="basic" if name=="SIMBAD" else "gaiadr3.gaia_source"
        endpoint=cat.url(cat.SIMBAD if name=="SIMBAD" else cat.GAIA,REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=f"SELECT TOP 10001 {key},ra,dec FROM {table} WHERE "+region)
    else:
        key="designation"
        endpoint=cat.url(cat.IRSA,catalog="fp_psc" if name=="2MASS" else "allwise_p3as_psd",spatial="Cone",objstr=f"{a} {b:+}",radius=RADIUS*3600,radunits="arcsec",outfmt=1,outrows=10001,selcols="designation,ra,dec")
    r={"catalog":name,"url":endpoint,"status":"UNKNOWN","radius_deg":RADIUS}
    try:
        raw=cat.get(endpoint);r.update(cat.save_raw(ROOT,raw))
        if name in ("SIMBAD","Gaia_DR3"):
            rd=csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
            assert {key,"ra","dec"}<=set(rd.fieldnames or [])
            rows=[(str(v[key]),float(v["ra"]),float(v["dec"])) for v in rd]
        else:
            t=ascii.read(raw.decode(),format="ipac")
            assert {key,"ra","dec"}<=set(t.colnames)
            rows=[(str(v[key]),float(v["ra"]),float(v["dec"])) for v in t]
        assert len(rows)<1000  # conservative: do not infer absence from a possibly capped response
        center=SkyCoord(a,b,unit="deg")
        cc=SkyCoord([v[1] for v in rows],[v[2] for v in rows],unit="deg")
        assert np.all(cc.separation(center).deg<=RADIUS+1e-4)
        r.update(status="VALIDATED_CONE",rows=len(rows))
        return r,rows,cc
    except Exception as e:r["error"]=repr(e);return r,[],None

def get_checks(pos, catalogs):
    co=SkyCoord(pos["ra"],pos["dec"],unit="deg")
    out=[]
    for r,rows,cc in catalogs:
        d={"catalog":r["catalog"],"query":r,"match_radius_arcsec":MATCH,"state":"UNKNOWN"}
        if cc is not None:
            if len(rows):
                sep=cc.separation(co).arcsec; i=int(np.argmin(sep))
                d["nearest"]={"id":rows[i][0],"separation_arcsec":float(sep[i])}
                d["state"]="POSITIONAL_MATCH" if sep[i]<=MATCH else "NO_MATCH_WITHIN_RADIUS"
            else:d["state"]="NO_MATCH_WITHIN_RADIUS"
        out.append(d)
    return out

def upscaler_exam(z):
    # Controlled reduction, interpolation and reblur/rebin consistency; no new evidence.
    a=np.asarray(z[:256,:256],float);a=np.nan_to_num(a,nan=float(np.nanmedian(a)))
    low=a.reshape(128,2,128,2).mean(axis=(1,3))
    scale=max(float(np.percentile(a,99)-np.percentile(a,1)),1e-9)
    out=[]
    for order in (0,1,3,4):
        if order==4:
            b=zoom(low,2,order=3,grid_mode=True,mode="grid-constant",cval=float(np.median(low)),prefilter=True)
            b+=np.repeat(np.repeat(low-b.reshape(128,2,128,2).mean(axis=(1,3)),2,axis=0),2,axis=1)
        else:b=zoom(low,2,order=order,grid_mode=True,mode="grid-constant",cval=float(np.median(low)),prefilter=order>1)
        pred=b.reshape(128,2,128,2).mean(axis=(1,3))
        err=float(np.sqrt(np.mean((b-a)**2))/scale)
        reb=float(np.sqrt(np.mean((pred-low)**2))/scale)
        out.append({"method":["nearest","linear","quadratic","cubic","cubic_rebin_consistent"][order],"normalized_native_rmse":err,"normalized_rebin_rmse":reb,"output_shape":list(b.shape)})
    return out

def main():
    day=datetime.datetime.now(datetime.timezone.utc).date().isoformat()
    run=os.environ.get("GITHUB_RUN_ID","")
    assert run.isdecimal()
    root=ROOT/"image-discoveries"; out=root/"runs"/(day+".json")
    if out.exists():print("BLIND_REPLAY_SUPPRESSED");return
    # Sky positions frozen from run/date, not selected for novelty or candidate coordinates.
    fields=[]; new=0; matched=0; uncertain=0; duplicates=0
    artifacts=pathlib.Path("blind-optical-fits");artifacts.mkdir(exist_ok=True)
    historical=[]
    for p in sorted((root/"findings").glob("*.json")):
        obj=json.loads(p.read_text());co=obj["coordinates"];historical.append((p.stem,SkyCoord(co["ra_deg"],co["dec_deg"],unit="deg")))
    for i in range(3):
        seed=int(hashlib.sha256((day+"-blind-"+str(i)).encode()).hexdigest()[:12],16)
        a=(seed%360000)/1000;b=(seed//360000%100000)/1000-50
        field={"index":i,"center":[a,b],"images":[],"detections":{},"status":"HOLD"}
        fields.append(field);images=[]
        for survey in SURVEYS:
            r,z,w,raw=fetch_image(a,b,survey);field["images"].append(r)
            if z is None:continue
            original=artifacts/f'field-{i}-{survey.split("/")[-1]}-original.fits'
            assert hashlib.sha256(raw).hexdigest()==r['sha256']
            original.write_bytes(raw);r['original_fits_member']=str(original)
            try:
                pts=detect(z,w);field["detections"][survey]=len(pts)
                images.append((survey,pts,r))
                field.setdefault("upsampling_control",[]).append({"survey":survey,"results":upscaler_exam(z)})
                # Save native data and WCS in separate lossless derived FITS (not original bytes).
                fp=artifacts/f"field-{i}-{survey.split('/')[-1]}.fits"
                fits.PrimaryHDU(z,header=w.to_header()).writeto(fp,overwrite=True)
                r["derived_fits_member"]=str(fp);r["derived_fits_sha256"]=hashlib.sha256(fp.read_bytes()).hexdigest()
            except Exception as e:r["detection_error"]=repr(e)
            time.sleep(1)
        # Union of all bands: retain isolated single-band detections, not only
        # sources present in the first band. Match to a unique existing group.
        if not images:continue
        confirmed=[]
        for survey,pts,ir in images:
            for pt in pts:
                co=SkyCoord(pt["ra"],pt["dec"],unit="deg")
                d={"survey":survey,"point":pt,"image_sha256":ir["sha256"]}
                if confirmed:
                    cc=SkyCoord([x["ra"] for x in confirmed],[x["dec"] for x in confirmed],unit="deg")
                    sep=cc.separation(co).arcsec
                    near=[j for j in np.flatnonzero(sep<=3.) if all(x["survey"]!=survey for x in confirmed[j]["detections"])]
                else:near=[]
                if len(near)==1:
                    d["separation_arcsec"]=float(sep[near[0]])
                    confirmed[near[0]]["detections"].append(d)
                else:
                    confirmed.append(dict(pt,detections=[d],association_ambiguous=len(near)>1))
        field["groups"]=confirmed
        field["two_survey_matches"]=sum(len(x["detections"])>=2 for x in confirmed)
        field["single_survey_peaks"]=sum(len(x["detections"])==1 for x in confirmed)
        if not confirmed:field["status"]="NO_IMAGE_PEAKS";continue
        catalogs=[catalog_field(a,b,c) for c in CATS];field["catalog_queries"]=[c[0] for c in catalogs]
        for pt in confirmed:
            checks=get_checks(pt,catalogs)
            if any(c["state"]=="POSITIONAL_MATCH" for c in checks):matched+=1;continue
            state="NO_MATCH_IN_FOUR_TESTED_CATALOGS" if all(c["state"]=="NO_MATCH_WITHIN_RADIUS" for c in checks) else "CROSSMATCH_UNKNOWN"
            co=SkyCoord(pt["ra"],pt["dec"],unit="deg")
            if any(co.separation(prev).arcsec<=3 for _,prev in historical):
                duplicates+=1
                continue # all raw group observations remain in the immutable field report
            ident="image-"+cat.sha(cat.canonical([round(pt["ra"],7),round(pt["dec"],7)]))[:24]
            obj={"schema":"janus.cat-log.image-discovery.v1","id":ident,"coordinates":{"frame":"ICRS","ra_deg":pt["ra"],"dec_deg":pt["dec"]},"origin":{"run":run,"field":i,"day":day},"detections":pt["detections"],"catalog_checks":checks,"catalog_status":state,"reason":"Positive compact peak in survey data without a positional match in successful field catalog queries.","detection_status":"MULTI_SURVEY_CANDIDATE" if len(pt["detections"])>=2 and not pt["association_ambiguous"] else "SINGLE_OR_AMBIGUOUS_SURVEY_CANDIDATE","scientific_status":"HOLD","discovery_claim":False,"artificial_origin_claim":False,"limitations":"Resampled HiPS, approximate local MAD and positional crossmatch. No calibrated flux significance, catalog completeness, epoch/proper motion correction or independent physical classification."}
            cat.write(root/"findings"/(ident+".json"),obj);historical.append((ident,co))
            if state=="NO_MATCH_IN_FOUR_TESTED_CATALOGS":new+=1
            else:uncertain+=1
        field["status"]="SCREENED"
        print("BLIND_FIELD "+json.dumps({k:v for k,v in field.items() if k in ("index","center","detections","two_survey_matches","single_survey_peaks","status")}),flush=True)
    report={"schema":"janus.cat-log.blind.v1","day":day,"run_id":run,"fields":fields,"no_match_all_four":new,"unknown_catalog_status":uncertain,"matched_known":matched,"duplicates":duplicates,"scientific_status":"HOLD","upscaler_evidence_allowed":False}
    cat.write(out,report)
    print("BLIND_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="fields"}))
if __name__=="__main__":main()
