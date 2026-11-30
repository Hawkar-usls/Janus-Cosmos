"""Independent public witness acquisition. No signed redirects persisted, no form submission."""
import argparse,hashlib,json,urllib.request,urllib.parse,io,math,datetime as dt
from pathlib import Path
from collections import Counter
import numpy as np
from astropy.io.votable import parse_single_table
TARGETS={"4FGL J1043.2+2408":(160.8052978515625,24.145999908447266),"4FGL J1054.5+2211":(163.62789916992188,22.191299438476562)}
LIMIT=16*1024*1024
def fetch(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"JANUS-ORION scientific research 1.10"}),timeout=30) as r:
        b=r.read(LIMIT+1)
    if not b or len(b)>LIMIT:raise ValueError("empty or cap")
    return b
def sep(ra,dec,r,d):
    a,b=np.deg2rad(ra),np.deg2rad(dec);r,d=np.deg2rad(r),np.deg2rad(d)
    return np.rad2deg(np.arccos(np.clip(np.sin(b)*np.sin(d)+np.cos(b)*np.cos(d)*np.cos(a-r),-1,1)))
def tap(url,query):
    return url+"?"+urllib.parse.urlencode({"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"votable","MAXREC":20000,"QUERY":query})
def table(raw):
    return parse_single_table(io.BytesIO(raw),verify="exception").to_table()
def clean_url(url):return url.split("?",1)[0].split("#",1)[0]
def main(out):
    out.mkdir(parents=True,exist_ok=True);receipts=[];curves={};independent=[]
    def attempt(name,url,parse):
        r={"name":name,"public_request_url":url}
        try:
            raw=fetch(url);r.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
            result=parse(raw);(out/(name+".raw")).write_bytes(raw);r.update(status="PARSED",result=result)
        except Exception as exc:r.update(status="HOLD",error_type=type(exc).__name__)
        receipts.append(r);return r
    for i,(name,coords) in enumerate(TARGETS.items()):
        for cadence,days in (("daily",3),("weekly",7),("monthly",30)):
            url="https://fermi.gsfc.nasa.gov/ssc/data/access/lat/LightCurveRepository/queryDB.php?"+urllib.parse.urlencode(dict(typeOfRequest="lightCurveData",source_name=name,cadence=cadence,flux_type="photon",index_type="fixed",ts_min=4))
            def lcr(raw):
                d=json.loads(raw);ts=np.asarray(d["ts"],float)
                if ts.ndim!=2 or ts.shape[1]!=2 or len(ts)==0 or not np.isfinite(ts).all():raise ValueError("TS array")
                if len(np.unique(ts[:,0]))!=len(ts):raise ValueError("duplicate time")
                det=np.asarray(d["flux"],float);ul=np.asarray(d["flux_upper_limits"],float)
                if det.size and (det.ndim!=2 or det.shape[1]<2):raise ValueError("flux schema")
                if ul.size and (ul.ndim!=2 or ul.shape[1]<2):raise ValueError("limit schema")
                # Keep original MET, upper limits and quality flags, not imputed fluxes.
                return dict(source=name,cadence_days=days,bins=len(ts),detections=len(det),upper_limits=len(ul),met_first=float(ts[:,0].min()),met_last=float(ts[:,0].max()),median_spacing_days=float(np.median(np.diff(np.sort(ts[:,0])))/86400) if len(ts)>1 else None,quality_fields=[k for k in ("fit_convergence","fit_tolerance","flux_error") if k in d])
            attempt(f"lcr_{i}_{days}",url,lcr)
    # Read official registered public service; full table, not selected only by outcome.
    for label,endpoint,query,expected in [
        ("antares_2007_2012","https://dc.g-vo.org/tap/sync","SELECT * FROM antares.data",5921),
        ("amanda_2000_2006","https://dc.g-vo.org/tap/sync","SELECT * FROM amanda.nucand",-1),
        ("antares_2017_registry","https://dc.g-vo.org/tap/sync","SELECT DISTINCT access_url FROM rr.interface NATURAL JOIN rr.capability WHERE ivoid='ivo://km3net.org/ant20_01/nu/cone' AND standard_id LIKE 'ivo://ivoa.net/std/conesearch%'",None)
    ]:
        def parse(raw,label=label,expected=expected):
            t=table(raw)
            if expected and expected>0 and len(t)!=expected:raise ValueError("unexpected row count")
            cols=list(t.colnames)
            if expected is None:
                return dict(rows=len(t),columns=cols,access_urls=[clean_url(str(x)) for x in t["access_url"]])
            lower={k.lower():k for k in cols}
            ra=next((lower[k] for k in ("ra","raj2000","raj2000_deg") if k in lower),None);dec=next((lower[k] for k in ("dec","dej2000","dej2000_deg") if k in lower),None)
            if ra is None or dec is None:raise ValueError("unknown coordinate columns")
            if not 0<len(t)<20000:raise ValueError("empty/truncated table")
            a,b=np.asarray(t[ra],float),np.asarray(t[dec],float)
            if not np.isfinite(a).all() or not np.isfinite(b).all() or np.any((a<0)|(a>=360)|(abs(b)>90)):raise ValueError("invalid coordinates")
            out=[]
            # Conditional RA uniform diagnostic only, not full ANTARES likelihood.
            rng=np.random.default_rng(2026113010);sim=rng.uniform(0,360,(999,len(a)));obs=[];null=[]
            for name,(r,d) in TARGETS.items():
                obs.append(int(np.sum(sep(a,b,r,d)<=1)));null.append(np.sum(sep(sim,b[None,:],r,d)<=1,axis=1))
            stack=np.vstack([obs,np.array(null).T]);mu=stack.mean(0);sd=stack.std(0,ddof=1);good=sd>0
            z=np.divide(stack-mu,sd,out=np.zeros_like(stack,dtype=float),where=good);mx=z.max(1)
            for j,name in enumerate(TARGETS):out.append(dict(source=name,cone_deg=1,observed=obs[j],expected=float(mu[j]),p_upper=float(np.mean(stack[:,j]>=obs[j]))))
            return dict(rows=len(t),columns=cols,source_counts=out,conditional_max_p=float(np.mean(mx>=mx[0])),scope="RA-uniform conditional on observed declinations; older noncontemporaneous sample; not calibrated instrument likelihood")
        attempt(label,tap(endpoint,query),parse)
    # Follow registered ANTARES 2017 cone service for full all-sky sample, not a new detector.
    rr=next((r for r in receipts if r["name"]=="antares_2017_registry" and r["status"]=="PARSED"),None)
    if rr:
        for u in rr["result"]["access_urls"][:2]:
            if urllib.parse.urlparse(u).hostname not in ("vo.km3net.de","vo.km3net.org"):continue
            def ant17(raw):
                t=table(raw)
                if len(t)!=8754:raise ValueError("incomplete 2017 event sample")
                cols=list(t.colnames);ra=next((k for k in cols if k.lower() in ("ra","raj2000")),None);dec=next((k for k in cols if k.lower() in ("dec","dej2000")),None)
                if not ra or not dec:raise ValueError("coordinate schema")
                a,b=np.asarray(t[ra],float),np.asarray(t[dec],float)
                if not np.isfinite(a).all() or not np.isfinite(b).all() or np.any((a<0)|(a>=360)|(abs(b)>90)):raise ValueError("coordinate range")
                return dict(rows=len(t),columns=cols,counts={n:int(np.sum(sep(a,b,*c)<=1)) for n,c in TARGETS.items()},scope="Full nested ANTARES sample descriptive 1 degree counts; not independent of 2007-2012")
            attempt("antares_2007_2017",u+"?RA=0&DEC=0&SR=180",ant17);break
    def kmmeta(raw):
        d=json.loads(raw);return dict(id=d["id"],title=d["metadata"]["title"],files=[dict(name=f["key"],size=f["size"],checksum=f.get("checksum")) for f in d.get("files",[])])
    attempt("km3net_public_event_metadata","https://zenodo.org/api/records/14860165",kmmeta)
    # KM3NeT published event: independent direction negative control, outside IceCube late window.
    km=dict(event="KM3-230213A",ra=94.3,dec=-7.8,mjd=59988.0533299,r99_deg=3.,separations_deg={n:float(sep(94.3,-7.8,*c)) for n,c in TARGETS.items()},source="https://doi.org/10.1038/s41586-024-08543-1",scope="Single event only; cannot exclude other observations")
    res=dict(schema="janus.orion.r110.witness.v1",targets=TARGETS,receipts=receipts,km3net_control=km,physical_admission=False,RETINA="HOLD_NO_VALIDATED_EVENT_CLASSIFIER",TACHYON="HOLD_NO_COMMON_EMISSION_OR_INDEPENDENT_CLOCK")
    (out/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n");print(json.dumps(res,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);main(p.parse_args().out)
