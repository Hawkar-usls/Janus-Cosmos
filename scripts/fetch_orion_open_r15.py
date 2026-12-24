"""Bounded open-data acquisition with immutable source receipts; no credential use."""
import argparse,datetime as dt,hashlib,json,re,urllib.request,urllib.parse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
MiB=1024*1024
CAP=768*MiB
FILE_CAP=128*MiB
def tap(table):
    return "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync?"+urllib.parse.urlencode({"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","MAXREC":1000000,"QUERY":f"SELECT ra,dec FROM {table}"})
SOURCES={
"chime2.csv":"https://assets.chime-frb.ca/catalogs/catalog2/releases/20251231/data/chimefrbcat2.csv",
"fermi_lat.fit":"https://fermi.gsfc.nasa.gov/ssc/data/access/lat/14yr_catalog/gll_psc_v35.fit",
"fermi_threshold.fits":"https://fermi.gsfc.nasa.gov/ssc/data/access/lat/14yr_catalog/detthresh_P8R3_14years_PL22.fits",
"fermi_gbm.csv":tap("fermigbrst"),"rosat.csv":tap("rass2rxs"),"swift_bat.csv":tap("swbat105m"),
"gwosc.json":"https://gwosc.org/eventapi/jsonfull/GWTC/",
"gw150914_H1.hdf5":"https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126259447-32.hdf5",
"gw150914_L1.hdf5":"https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/L-L1_GWOSC_4KHZ_R1-1126259447-32.hdf5",
"icecube_dr2.json":"https://dataverse.harvard.edu/api/datasets/:persistentId/?persistentId=doi:10.7910/DVN/MMIIZA",
"goes_primary.json":"https://services.swpc.noaa.gov/json/goes/primary/integral-protons-7-day.json",
"goes_secondary.json":"https://services.swpc.noaa.gov/json/goes/secondary/integral-protons-7-day.json",
}
def acquire(out):
    out.mkdir(parents=True,exist_ok=True);receipts=[];used=0
    def fetch(name,url,cap,expected=None):
        rec=dict(name=name,url=url,utc=dt.datetime.now(dt.timezone.utc).isoformat())
        try:
            if cap<=0:raise ValueError("total cap exhausted")
            with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"JANUS open scientific research/1.5"}),timeout=60) as r:
                raw=r.read(cap+1);rec["resolved_url"]=r.geturl().split("?",1)[0].split("#",1)[0];rec["resolved_url_query_omitted"]=True
            if not raw or len(raw)>cap:raise ValueError("empty or cap exceeded")
            if raw.lstrip().lower().startswith((b"<!doctype html",b"<html")):raise ValueError("HTML instead of data")
            if expected and hashlib.md5(raw).hexdigest().lower()!=expected.lower():raise ValueError("publisher MD5 mismatch")
            (out/name).write_bytes(raw)
            rec.update(status="BYTES_ACQUIRED",bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),publisher_md5=expected)
        except Exception as exc:rec.update(status="BLOCKED",error=f"{type(exc).__name__}: {re.sub(r'https?://\\S+', '[URL omitted]', str(exc))}")
        return rec
    # sequential bounded transfer; no parallel requests to same provider.
    for name,url in SOURCES.items():
        r=fetch(name,url,min(FILE_CAP,CAP-used));receipts.append(r);used+=r.get("bytes",0)
    meta=out/"icecube_dr2.json"
    if meta.exists():
        try:
            d=json.loads(meta.read_text())["data"]["latestVersion"];files=d["files"]
            for entry in sorted(files,key=lambda v:(v.get("directoryLabel",""),v.get("label",""))):
                folder=entry.get("directoryLabel","");f=entry["dataFile"];name=entry.get("label") or f["filename"]
                if not (folder.split("/")[0] in ("events","uptime","irfs") or "readme" in name.lower()):continue
                safe=re.sub(r"[^A-Za-z0-9_.-]","_",folder+"_"+name)
                target=f"icecube_{f['id']}_{safe}"
                url=f"https://dataverse.harvard.edu/api/access/datafile/{f['id']}?format=original"
                md5=None # original-byte digest can differ from ingested tab checksum; retain published metadata separately.
                rr=fetch(target,url,min(FILE_CAP,CAP-used),md5);rr.update(dataset_version=d.get("versionNumber"),directory=folder,declared_checksum=f.get("checksum"),file_id=f["id"])
                receipts.append(rr);used+=rr.get("bytes",0)
        except Exception as e:receipts.append(dict(name="icecube_file_inventory",status="BLOCKED",error=str(e)))
    result=dict(schema="janus.orion.open.acquisition.v1",cap_bytes=CAP,actual_bytes=used,receipts=receipts,physical_admission=False)
    (out/"acquisition.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();acquire(a.out)
