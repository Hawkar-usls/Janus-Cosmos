"""Acquire expanded ANTARES public archive and test only dates after the old sample.
No authenticated access, no signed redirect persistence. Conditional diagnostic, not official PSF."""
import argparse,csv,hashlib,io,json,urllib.parse,urllib.request
from pathlib import Path
import numpy as np
BASE="https://opendata.km3net.de"
DOI="doi:10.5072/FK2/HZQTC5"
CUTOFF=56292.6171
TARGETS=[("4FGL J1043.2+2408",160.8052978515625,24.145999908447266),("4FGL J1054.5+2211",163.62789916992188,22.191299438476562)]
CAP=16*1024*1024
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"JANUS scientific research"}),timeout=25) as r:
        b=r.read(CAP+1)
    if not b or len(b)>CAP:raise ValueError("size")
    return b
def sep(ra,dec,r,d):
    a,b,r,d=map(np.deg2rad,(ra,dec,r,d))
    return np.rad2deg(np.arccos(np.clip(np.sin(b)*np.sin(d)+np.cos(b)*np.cos(d)*np.cos(a-r),-1,1)))
def parse(raw):
    s=raw.decode("utf-8-sig");rows=list(csv.DictReader(io.StringIO(s),delimiter="\t" if "\t" in s.splitlines()[0] else ","))
    if len(rows)!=8754:raise ValueError("expected 8754 rows")
    names={k.lower().strip():k for k in rows[0]}
    def key(options):
        return next(names[k] for k in options if k in names)
    ra=key(("ra","raj2000","ra_deg","ra[deg]","ra (deg)"));dec=key(("dec","dej2000","dec_deg","dec[deg]","dec (deg)"));mjd=key(("mjd","epoch_mjd","time_mjd","time","mjd[day]","mjd (days)"))
    a=np.array([[float(q[k]) for k in (ra,dec,mjd)] for q in rows])
    if not np.isfinite(a).all() or np.any((a[:,0]<0)|(a[:,0]>=360)|(abs(a[:,1])>90)|(a[:,2]<54000)|(a[:,2]>58200)):raise ValueError("coordinates/time")
    if len(np.unique(a,axis=0))!=len(a):raise ValueError("duplicates")
    return a,list(rows[0])
def analyze(a):
    x=a[a[:,2]>CUTOFF];ra,dec,mj=x.T
    phase=(280.46061837+360.98564736629*(mj-51544.5))%360;local=(ra-phase)%360
    lab=np.floor((mj-CUTOFF)/90).astype(int);groups=[np.flatnonzero(lab==k) for k in np.unique(lab)]
    def count(ras):return [int(np.sum(sep(ras,dec,r,d)<=1)) for _,r,d in TARGETS]
    rng=np.random.default_rng(2026113013);stack=np.zeros((10000,2),int);stack[0]=count(ra)
    for j in range(1,len(stack)):
        p=phase.copy()
        for g in groups:p[g]=rng.permutation(phase[g])
        stack[j]=count((local+p)%360)
    mu=stack.mean(0);sd=stack.std(0,ddof=1);z=np.divide(stack-mu,sd,out=np.zeros_like(stack,dtype=float),where=sd>0);mx=z.max(1)
    return dict(new_rows=len(x),mjd_range=[float(mj.min()),float(mj.max())],permutations=9999,observed=stack[0].tolist(),expected=mu.tolist(),p_upper=np.mean(stack>=stack[0],axis=0).tolist(),p_max=float(np.mean(mx>=mx[0])),scope="90-day sidereal shuffle of new dates only; fixed 1 degree cones and two targets, no calibrated detector response")
def main(out):
    out.mkdir(parents=True,exist_ok=True);r=dict(schema="janus.orion.r112.antares.expanded.v1",doi=DOI,cutoff_mjd=CUTOFF,targets=TARGETS,attempts=[],physical_admission=False)
    def attempt(name,url,parser):
        rec=dict(name=name,url=url)
        try:
            raw=get(url);rec.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest());val=parser(raw);(out/(name+".raw")).write_bytes(raw);rec["status"]="PARSED";r["attempts"].append(rec);return val
        except Exception as e:rec.update(status="HOLD",error_type=type(e).__name__);r["attempts"].append(rec);return None
    meta=attempt("metadata",BASE+"/api/datasets/:persistentId/?"+urllib.parse.urlencode({"persistentId":DOI}),lambda b:json.loads(b)["data"]["latestVersion"])
    if meta is not None:
        r["files"]=[dict(id=x["dataFile"]["id"],name=x["dataFile"]["filename"],size=x["dataFile"].get("filesize"),checksum=x["dataFile"].get("checksum")) for x in meta.get("files",[])]
    data=None
    if meta is not None:
        for row in meta.get("files",[]):
            f=row["dataFile"];name=f["filename"]
            if row.get("restricted") or f["id"] not in (7,8,9,10):continue
            def verified(raw,f=f):
                if len(raw)!=f["filesize"] or hashlib.md5(raw).hexdigest()!=f["checksum"]["value"]:raise ValueError("publisher checksum or length mismatch")
                return True
            url=BASE+"/api/access/datafile/"+str(f["id"])
            if f["id"]==10:
                ok=attempt("file_10",url+"?format=tab",verified)
                if not ok:ok=attempt("file_10",url+"?format=tsv",verified)
                if not ok:
                    # The provider advertises a distinct original CSV length, not its MD5.
                    # Preserve exact original bytes as a separate provenance class.
                    def original(raw):
                        if len(raw)!=f.get("originalFileSize"):raise ValueError("original length")
                        return True
                    alt=attempt("file_10_original",url+"?format=original",original)
                    if alt:
                        raw=(out/"file_10_original.raw").read_bytes()
                        r["original_event_header"]=raw.decode("utf-8-sig").splitlines()[0][:250]
                        try:
                            data=parse(raw);r["event_integrity"]="ORIGINAL_SIZE_MATCH_AND_SHA256_ONLY__PUBLISHER_TSV_MD5_NOT_VERIFIED"
                        except Exception as e:r["original_parser_error"]=type(e).__name__
            else:ok=attempt("file_"+str(f["id"]),url,verified)
            if ok and f["id"]==10:
                raw=(out/"file_10.raw").read_bytes()
                r["event_header"]=raw.decode("utf-8-sig").splitlines()[0][:250]
                try:
                    data=parse(raw);r["event_integrity"]="PUBLISHER_MD5_VERIFIED"
                except Exception as e:r["direct_parser_error"]=type(e).__name__
    if data is None:
        url="https://vo.km3net.de/tap/sync?"+urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=10000,QUERY="SELECT * FROM ant20_01.main"))
        data=attempt("events_tap",url,parse)
    if data is not None:
        a,cols=data;r.update(status="PARSED",columns=cols,rows=len(a),holdout=analyze(a))
    else:r["status"]="HOLD_NO_VERIFIED_EVENT_TABLE"
    (out/"result.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print(json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);main(p.parse_args().out)
