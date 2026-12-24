"""Public source acquisition only; no reference calibration inferred."""
import hashlib,json,urllib.request,urllib.parse
from pathlib import Path
O=Path("/tmp/orion-r127-anchor");O.mkdir(parents=True,exist_ok=True)
def read(url,cap):
    p=urllib.parse.urlsplit(url)
    if p.scheme!="https" or not p.hostname or p.username or p.password:raise ValueError("invalid URL")
    if p.hostname not in ("zenodo.org","data.mendeley.com","api.data.mendeley.com") and not p.hostname.endswith((".mendeley.com",".elsevier.com")):raise ValueError("unapproved origin")
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"JANUS research acquisition","Accept":"*/*"}),timeout=45) as r:
        b=r.read(cap+1)
        if len(b)>cap:raise ValueError("cap")
        return b
def err(e):return dict(error=type(e).__name__,http_status=getattr(e,"code",None))
report={"schema":"janus.orion.r127.anchor.acquisition.v1","wr2021":{"attempts":[],"files":[]},"rocit":{},"physical_admission":False}
base="https://data.mendeley.com/public-api/datasets/cbncxcynv6/"
queue=["root"];seen=set();total=0
while queue and len(seen)<20:
    f=queue.pop(0)
    if f in seen:continue
    seen.add(f)
    for kind in ["folders","files"]:
        row={"kind":kind,"folder_id":f}
        try:
            raw=read(base+kind+"?"+urllib.parse.urlencode({"folder_id":f,"version":1}),2*1024*1024)
            a=json.loads(raw)
            if not isinstance(a,list):a=a.get(kind,a.get("results",[]))
            if not isinstance(a,list):raise ValueError("unexpected listing")
            row["entries"]=len(a)
            for i in a[:50]:
                if not isinstance(i,dict):continue
                if kind=="folders" and isinstance(i.get("id"),str):queue.append(i["id"])
                elif kind=="files":
                    c=i.get("content_details") or {};rec={"name":str(i.get("filename","unknown")),"id":str(i.get("id",""))}
                    try:
                        b=read(c["download_url"],min(32*1024*1024,128*1024*1024-total))
                        h=hashlib.sha256(b).hexdigest()
                        if c.get("sha256_hash") and h!=c["sha256_hash"]:raise ValueError("hash")
                        if c.get("size") is not None and int(c["size"])!=len(b):raise ValueError("size")
                        path="wr2021-"+str(len(report["wr2021"]["files"]))+".bin";(O/path).write_bytes(b);total+=len(b)
                        rec.update(state="ACQUIRED",path=path,bytes=len(b),sha256=h,publisher_hash_matched=bool(c.get("sha256_hash")))
                    except Exception as e:rec.update(state="HOLD",**err(e))
                    report["wr2021"]["files"].append(rec)
        except Exception as e:row.update(err(e))
        report["wr2021"]["attempts"].append(row)
try:
    b=read("https://zenodo.org/records/17107693/files/ROCIT%20campaign%20results.zip?download=1",90*1024*1024)
    assert hashlib.md5(b).hexdigest()=="4ae290f559c90b462991286c933a1147"
    (O/"rocit.zip").write_bytes(b)
    report["rocit"]={"state":"ACQUIRED","bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"publisher_md5_matched":True,"scope":"fractional frequency ratios, not absolute time offset"}
except Exception as e:report["rocit"]={"state":"HOLD",**err(e)}
(O/"result.json").write_text(json.dumps(report,indent=2)+"\n");print(json.dumps(report),flush=True)
