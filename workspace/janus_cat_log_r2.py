"""Cat-log R2: bounded backlog, original CDS acquisition adapter, no paid calls."""
import argparse, datetime as dt, hashlib, io, json, pathlib
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import janus_cat_log as cat
import janus_cosmos_aladin as aladin

ROOT=cat.ROOT
MAX_DETAILED=4
def collect(root,day):
    path=root/"queue"/(day+"-r2.json")
    if path.exists(): return json.loads(path.read_text())
    fields=[]; rows={}
    for i in range(2):
        try:
            candidates,origin=cat.scan(root,day+"-r2-"+str(i))
            origin["kind"]="IRSA_rotating_field_r2"
            fields.append(origin)
            for row in candidates:
                ident=cat.identity(row)
                rows.setdefault(ident,dict(row,origin=origin))
        except Exception as e:
            fields.append({"status":"UNKNOWN","error":repr(e)})
    packet={"schema":"janus.cat-log.queue.v2","day":day,"fields":fields,"candidates":list(rows.values()),"scientific_claim":False}
    cat.write(path,packet)
    return packet

def pending(root):
    seen=set()
    for p in sorted((root/"queue").glob("*-r2.json")):
        for row in json.loads(p.read_text())["candidates"]:
            ident=cat.identity(row)
            if ident in seen: continue
            seen.add(ident)
            if not (root/"findings"/(ident+".json")).exists(): yield row

def image_probe(root,row):
    a,b=cat.coords(row); target=SkyCoord(a,b,unit="deg")
    out=[]
    for i,(kind,base,params) in enumerate(aladin.plan(a,b,.025)):
        if kind not in ("hips_0","hips_1"): continue
        receipt,raw=aladin.fetch(kind,base,params)
        receipt["survey"]=params["hips"]
        if raw is not None:
            try:
                with fits.open(io.BytesIO(raw)) as h:
                    h.verify("exception")
                    arr=np.squeeze(h[0].data); w=WCS(h[0].header).celestial
                    if arr.shape!=(256,256) or not w.has_celestial or np.mean(np.isfinite(arr))<.9 or np.nanstd(arr)<=0: raise ValueError("invalid image coverage")
                    c=w.pixel_to_world(127.5,127.5)
                    if c.separation(target).arcsec>3: raise ValueError("WCS mismatch")
                    receipt.update(status="FITS_WCS_PASS",shape=list(arr.shape),center_offset_arcsec=float(c.separation(target).arcsec))
                    # Native CDS FITS retained as workflow artifacts; not auto-published to main.
                    p=pathlib.Path("cat-log-r2-images")/(cat.identity(row)+"-"+kind+".fits")
                    p.parent.mkdir(exist_ok=True);p.write_bytes(raw);receipt["artifact_member"]=str(p)
            except Exception as e: receipt.update(status="UNKNOWN",error=repr(e))
        out.append(receipt)
    p=root/"findings"/(cat.identity(row)+".json")
    obj=json.loads(p.read_text())
    obj["capsule"]["aladin_acquisition"]=out
    obj["capsule"]["status"]="HOLD_EMPIRICAL_PSF_AND_INDEPENDENT_GEOMETRY"
    cat.write(p,obj)
    return out

def main():
    day=dt.datetime.now(dt.timezone.utc).date().isoformat()
    p=ROOT/"receipts"/(day+"-r2.json")
    if p.exists():
        print("R2_DAILY_REPLAY_SUPPRESSED");return
    packet=collect(ROOT,day)
    report={"schema":"janus.cat-log.r2","day":day,"fields":packet["fields"],"queued":len(packet["candidates"]),"processed":[],"aladin":[],"paid_calls":0,"key":"TAVILY_SEPARATE_GUARDED_PILOT","scientific_status":"HOLD"}
    for row in list(pending(ROOT))[:MAX_DETAILED]:
        try:
            status=cat.ingest(ROOT,row,row["origin"],day)
            report["processed"].append({"id":cat.identity(row),"status":status})
            if status=="WRITTEN" and not report["aladin"]:
                report["aladin"]=image_probe(ROOT,row)
        except Exception as e: report["processed"].append({"id":cat.identity(row),"status":"HOLD","error":repr(e)})
    report["backlog_remaining"]=sum(1 for _ in pending(ROOT))
    cat.write(p,report)
    print("CAT_LOG_R2 "+json.dumps(report,ensure_ascii=False))
if __name__=="__main__":main()
