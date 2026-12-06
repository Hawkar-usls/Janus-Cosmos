"""R5.4 source-level redshifts are oracle metadata, never independent identity evidence."""
import argparse,hashlib,json,sys,re
from pathlib import Path
from urllib.request import Request,build_opener
from urllib.parse import urlencode
import numpy as np
from janus_cosmos_aladin import NoRedirect
from janus_cosmos_source_identity import SOURCES as BASE
SOURCES={**BASE,"DES0408":"https://www.epfl.ch/labs/lastro/wp-content/uploads/2019/08/DESJ0408_Courbin2017.rdb_-1.txt"}
Z={"RXJ1131":.654,"HE0435":1.693,"J1001":1.839,"J1206":1.789,"HS2209":1.07,"DES0408":2.375}
ZREF={"RXJ1131":"https://doi.org/10.1093/mnras/stz3094","HE0435":"https://doi.org/10.1093/mnras/stz3094","J1001":"https://doi.org/10.1093/mnras/stw092","J1206":"https://doi.org/10.1093/mnras/stz3094","HS2209":"https://doi.org/10.1051/0004-6361/201321140","DES0408":"https://doi.org/10.1093/mnras/sty3397"}
REV="a2590ac16f49015c17b01182ec28446b1ff8248f"
PIN="cefc3a51022b4de93d26fa3519e7e9c94ee8e133"
CAL=("RXJ1131","HE0435","J1001")
TEST=("J1206","HS2209","DES0408")
def get(url,limit=2097152):
    with build_opener(NoRedirect()).open(Request(url,headers={"User-Agent":"JANUS bounded research"}),timeout=20) as r:
        b=r.read(limit+1)
        if r.status!=200 or len(b)>limit:raise ValueError("transport")
    return b
def sha(b):return hashlib.sha256(b).hexdigest()
def bind(shared):
    p=Path(shared).resolve()/"topa_capsule_multimodal.py";b=p.read_bytes()
    if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=PIN:raise ValueError("shared drift")
    sys.path.insert(0,str(p.parent));import topa_capsule_multimodal as m
    if Path(m.__file__).resolve()!=p:raise ValueError("module path")
    return m
def fetch(url):
    b=get(url);lines=b.decode("utf-8-sig").splitlines();h=lines[0].split()
    out={}
    for n in [x[4:] for x in h if x.startswith("mag_") and "magerr_"+x[4:] in h]:
        idx=[h.index(x) for x in ("mhjd","mag_"+n,"magerr_"+n)]
        rows=[]
        for s in lines[2:]:
            try:
                f=s.split();v=[float(f[i]) for i in idx]
                if np.isfinite(v).all() and 0<v[2]<1:rows.append(v)
            except (ValueError,IndexError):continue
        a=np.asarray(sorted(rows))
        if len(a)>=40:
            _,i=np.unique(a[:,0],return_index=True);out[n]=a[i]
    if len(out)<2:raise ValueError("insufficient images")
    return out,{"url":url,"sha256":sha(b),"epochs_by_image":{k:len(v) for k,v in out.items()}}
def spectral_archive(root):
    url="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"+urlencode({"-source":"J/A+A/616/A118/listsp","-out.all":"1","-out.max":"100"})
    try:
        raw=get(url);(root/"spectral_manifest.tsv").write_bytes(raw)
        names=sorted(set(re.findall(r"\b[A-Za-z0-9][A-Za-z0-9_.+\-]*\.(?:dat|txt|fits)\b",raw.decode("utf-8","replace"),re.I)))
        records=[];errors=[]
        chosen=[n for n in names if n.startswith(("table13","table14"))][:4]
        for name in chosen:
            routes=["https://cdsarc.cds.unistra.fr/ftp/J/A+A/616/A118/"+name,
                    "https://cdsarc.cds.unistra.fr/ftp/J/A+A/616/A118/sp/"+name,
                    "https://vizier.cfa.harvard.edu/ftp/J/A+A/616/A118/sp/"+name,
                    "https://vizier.cfa.harvard.edu/ftp/J/A+A/616/A118/"+name]
            for u in routes:
                try:
                    b=get(u)
                    rows=[]
                    for line in b.decode("ascii").splitlines():
                        if not line.strip() or line.startswith("#"):continue
                        rows.append([float(v) for v in line.split()])
                    a=np.array(rows,float)
                    if a.ndim!=2 or len(a)<100 or a.shape[1]<2 or not np.isfinite(a).all() or np.any(np.diff(a[:,0])<=0):raise ValueError("spectrum format")
                    (root/("spectrum_"+name)).write_bytes(b)
                    records.append({"url":u,"sha256":sha(b),"bytes":len(b),"rows":len(a),"columns":a.shape[1]})
                    break
                except Exception as e:errors.append({"url":u,"error":str(e)})
        return {"catalog_url":url,"manifest_sha256":sha(raw),"candidate_filenames":names,"downloaded":records,"errors":errors,"scope":"archive transport only, no independent image spectral match or identity evidence"}
    except Exception as e:return {"catalog_url":url,"status":"UNKNOWN","error":str(e),"downloaded":[]}
def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    store={};receipts={}
    for k,url in SOURCES.items():
        data,receipts[k]=fetch(url)
        lo=min(v[0,0] for v in data.values());hi=max(v[-1,0] for v in data.values())
        store[k]={}
        for label,v in data.items():
            early=v[v[:,0]<=lo+.4*(hi-lo)];late=v[v[:,0]>=lo+.6*(hi-lo)]
            store[k][label]={mode:{w:m.features(x,Z[k],detrend=(mode=="detrended")) for w,x in (("early",early),("late",late))} for mode in ("raw","detrended")}
    def refs(keys,label,mode):
        ref="B" if label=="A" else "A"
        return {k:store[k][ref][mode]["early"] for k in keys}
    policy={};cal={}
    for mode in ("raw","detrended"):
        pos=[];neg=[]
        for k in CAL:
            for label,w in store[k].items():
                for other,r in refs(CAL,label,mode).items():
                    d=m.distance(w[mode]["late"],r)
                    if d is not None:(pos if k==other else neg).append(d)
        if min(len(pos),len(neg))<3:
            policy[mode]=None;cal[mode]={"status":"HOLD_CALIBRATION","positive":len(pos),"negative":len(neg)};continue
        vals=sorted(set([0]+pos+neg))
        ts=[0]+[(x+y)/2 for x,y in zip(vals,vals[1:])]+[vals[-1]+1e-9]
        t=min(ts,key=lambda x:(sum(v>x for v in pos)/len(pos)+sum(v<=x for v in neg)/len(neg),x))
        policy[mode]=t;cal[mode]={"threshold":t,"positive":len(pos),"negative":len(neg),"false_accept":sum(v<=t for v in neg),"false_reject":sum(v>t for v in pos)}
    rows=[]
    for k in TEST:
        for label,w in store[k].items():
            for scenario in ("known","absent"):
                # Other test sources excluded to avoid a short new curve poisoning the older-source support.
                keys=CAL+(k,) if scenario=="known" else CAL
                results={mode:m.compare(w[mode]["late"],refs(keys,label,mode),policy[mode]) if policy[mode] is not None else {"status":"HOLD_CALIBRATION","candidate":None} for mode in policy}
                admission=m.admission(results["raw"],results["detrended"])
                rows.append({"query":k+":"+label,"scenario":scenario,"expected":k if scenario=="known" else None,"results":results,"admission":admission})
    result={"schema":"JANUS.COSMOS.MULTIMODAL.R54","canonical_revision":REV,"receipts":receipts,"redshift_metadata":{k:{"z":v,"reference":ZREF[k],"scope":"catalogue source-level value, oracle preprocessing only"} for k,v in Z.items()},"calibration":cal,"rows":rows,"features":store,"spectral_archive":spectral_archive(root),"geometry":"NOT_EVALUATED","microlensing":"LINEAR_NUISANCE_SENSITIVITY_ONLY","native_training":False,"scientific_verdict":"HOLD"}
    (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in result.items() if k!="features"},allow_nan=False))
if __name__=="__main__":main()
