"""R1.25: bounded public data acquisition; no timing units or calibration inferred."""
import hashlib,json,re,urllib.request,urllib.error,urllib.parse
from pathlib import Path
IDS=("cbncxcynv6","9bssd95tn2")
OUT=Path("/tmp/orion-r125-witness");OUT.mkdir(parents=True,exist_ok=True)
MAX=32*1024*1024
def read(url,limit):
    u=urllib.parse.urlsplit(url)
    if u.scheme!="https" or not u.hostname or u.username or u.password:raise ValueError("invalid public URL")
    # Restrict initial endpoints to repository-controlled domains. No credentials.
    if not (u.hostname=="mendeley.com" or u.hostname.endswith(".mendeley.com") or u.hostname=="elsevier.com" or u.hostname.endswith(".elsevier.com")):raise ValueError("unapproved initial host")
    req=urllib.request.Request(url,headers={"User-Agent":"JANUS research data acquisition","Accept":"application/json, application/octet-stream, */*"})
    with urllib.request.urlopen(req,timeout=25) as r:
        b=r.read(limit+1)
        if len(b)>limit:raise ValueError("byte cap")
        return b
def failure(e):
    return {"error_type":type(e).__name__,"http_status":getattr(e,"code",None)}
rows=[]
for id in IDS:
    row={"id":id,"version":1,"doi":"10.17632/"+id+".1","attempts":[],"files":[]}
    for endpoint in [f"https://data.mendeley.com/public-api/datasets/{id}/files?folder_id=root&version=1",f"https://data.mendeley.com/public-api/datasets/{id}/files?version=1",f"https://api.data.mendeley.com/datasets/publics/{id}/files?version=1"]:
        try:
            raw=read(endpoint,2*1024*1024);data=json.loads(raw)
            items=data if isinstance(data,list) else data.get("files",data.get("results",[]))
            if not isinstance(items,list) or not items:raise ValueError("empty or unexpected listing")
            row["attempts"].append({"endpoint":endpoint,"status":"LISTED","entries":len(items)})
            break
        except Exception as e:row["attempts"].append({"endpoint":endpoint,**failure(e)})
    else:
        row["state"]="LISTING_HOLD";rows.append(row);continue
    for i,item in enumerate(items[:40]):
        name=str(item.get("filename",item.get("name","unknown")))
        f={"name":name,"id":str(item.get("id",""))}
        c=item.get("content_details") or {}
        try:
            size=c.get("size",item.get("size"))
            if size is not None and int(size)>MAX:raise ValueError("byte cap")
            url=c.get("download_url") or item.get("download_url")
            if not isinstance(url,str):raise ValueError("no download URL")
            # Never print or persist URL; it may be signed.
            b=read(url,MAX);sha=hashlib.sha256(b).hexdigest()
            expected=c.get("sha256_hash")
            if size is not None and int(size)!=len(b):raise ValueError("size mismatch")
            if expected and str(expected).lower()!=sha:raise ValueError("hash mismatch")
            safe=re.sub(r"[^A-Za-z0-9_.-]","_",Path(name).name)[:100]
            path=f"{id}-{i:02d}-{safe}";(OUT/path).write_bytes(b)
            f.update(state="BYTES_ACQUIRED",path=path,bytes=len(b),sha256=sha,publisher_hash_matched=bool(expected))
        except Exception as e:f.update(state="FILE_HOLD",**failure(e))
        row["files"].append(f)
    row["state"]="LISTED_PARTIAL_OR_COMPLETE_BYTES";rows.append(row)
r=dict(schema="janus.orion.r125.acquisition.v1",rows=rows,scope="file acquisition only; no parsed units or independent measurement verification",physical_admission=False,autodidact_training=False)
(OUT/"result.json").write_text(json.dumps(r,indent=2)+"\n");print(json.dumps(r),flush=True)
