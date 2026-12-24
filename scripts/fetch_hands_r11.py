"""Opt-in bounded acquisition; archive bytes are not scientific admission."""
import argparse, datetime as dt, hashlib, json, re, urllib.request, urllib.parse, zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
MANIFEST=ROOT/"data/cosmos/JANUS-HANDS-R1.1-ACQUISITION-CONTRACT-2026-11-30.json"
LIMIT=32*1024*1024

def acquire(out):
    out.mkdir(parents=True,exist_ok=True)
    plan=json.loads(MANIFEST.read_text())["source_pins"]
    jobs=[]
    for entry in plan:
        if entry["id"]=="AUGER":
            jobs += [(f["name"],f["url"],f["md5"],"zip") for f in entry["files"]]
        elif entry["id"]=="ICECUBE":
            jobs.append(("icecube-metadata.json",entry["api"],None,"dataverse"))
        elif entry["id"]=="NOAA":
            jobs.append(("goes-protons.json",entry["url"],None,"goes"))
    for station in ("OULU","THUL","JUNG"):
        # Fixed historical window; not the same epoch as the rolling GOES feed.
        params={"formchk":"1","stations[]":station,"output":"ascii","tabchoice":"revori",
                "dtype":"corr_for_efficiency","date_choice":"bydate","tresolution":"60","yunits":"0",
                "start_year":"2024","start_month":"05","start_day":"09","start_hour":"00","start_min":"00",
                "end_year":"2024","end_month":"05","end_day":"16","end_hour":"23","end_min":"59"}
        jobs.append((f"nmdb-{station}.txt","https://www.nmdb.eu/nest/draw_graph.php?"+urllib.parse.urlencode(params),None,"nmdb"))
    receipts=[]
    for name,url,expected,kind in jobs:
        r={"name":name,"url":url,"kind":kind,"retrieved_utc":dt.datetime.now(dt.timezone.utc).isoformat()}
        try:
            req=urllib.request.Request(url,headers={"User-Agent":"JANUS-HANDS research acquisition/1.1"})
            with urllib.request.urlopen(req,timeout=25) as response:
                raw=response.read(LIMIT+1)
                r["resolved_url"]=response.geturl().split("?",1)[0].split("#",1)[0];r["resolved_url_query_omitted"]=True
            if not raw or len(raw)>LIMIT: raise ValueError("empty/oversize")
            if expected and hashlib.md5(raw).hexdigest()!=expected: raise ValueError("published MD5 mismatch")
            if kind=="zip":
                import io
                with zipfile.ZipFile(io.BytesIO(raw)) as z:
                    if not z.namelist(): raise ValueError("empty archive")
                    r["members"]=z.namelist()
            elif kind=="dataverse":
                data=json.loads(raw)
                if data.get("status")!="OK" or not data["data"]["latestVersion"]["files"]: raise ValueError("metadata schema")
            elif kind=="goes":
                data=json.loads(raw)
                if not isinstance(data,list) or not data or not all(isinstance(v,dict) and {"time_tag","energy","flux"}<=v.keys() for v in data): raise ValueError("GOES schema")
            elif kind=="nmdb":
                txt=raw.decode("utf-8",errors="replace")
                if not re.search(r"(?m)^2024-05-\d\d[ T]\d\d:\d\d",txt): raise ValueError("no expected timestamp rows")
            (out/name).write_bytes(raw)
            r.update(status="ACQUIRED_FORMAT_CHECKED",bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),publisher_md5=expected)
        except Exception as exc:
            r.update(status="BLOCKED",error=f"{type(exc).__name__}: {re.sub(r'https?://\\S+', '[URL omitted]', str(exc))}")
        receipts.append(r)
    result={"receipts":receipts,"physical_admission":False,"icecube_event_bytes_acquired":False,
            "fermi_new_bytes_acquired":False,"synchronized_near_earth_series":False}
    (out/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    return result
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    print(json.dumps(acquire(p.parse_args().out),indent=2))
