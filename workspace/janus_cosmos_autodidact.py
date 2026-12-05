"""R4 bounded HiPS tile census and feature-learning pilot. No physical class labels."""
import argparse, json, hashlib, time
from pathlib import Path
from io import BytesIO
from urllib.request import Request, build_opener
from janus_cosmos_aladin import NoRedirect

ROOT="https://alasky.cds.unistra.fr/"
SURVEYS={"DSS2_RED":"DSS/DSS2Merged","2MASS_K":"2MASS/K","ALLWISE_W1":"AllWISE/W1"}
ORDER=3
LIMIT=4*1024*1024
# Fixed spatial separation before downloading any observations.
TRAIN_FACES=(0,1,3,4,6,7,9,10)
HOLDOUT_FACES=(2,5,8,11)
def plan():
    return [{"pixel":face*64,"face":face,"split":"train" if face in TRAIN_FACES else "holdout"} for face in range(12)]
def tile_url(survey,pixel):
    if survey not in SURVEYS or type(pixel)!=int or not 0<=pixel<768:
        raise ValueError("outside pilot scope")
    return ROOT+SURVEYS[survey]+f"/Norder{ORDER}/Dir{pixel//10000*10000}/Npix{pixel}.fits"
def get(url):
    with build_opener(NoRedirect()).open(Request(url,headers={"User-Agent":"JANUS-Cosmos-R4/1.0 (bounded scientific pilot)"}),timeout=15) as response:
        b=response.read(LIMIT+1)
        if response.status!=200 or len(b)>LIMIT:raise ValueError("response outside budget")
    return b
def props(raw):
    p={}
    for line in raw.decode("utf-8").splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            k,v=line.split("=",1);p[k.strip()]=v.strip()
    if p.get("hips_frame","").lower()!="equatorial" or "fits" not in p.get("hips_tile_format","").lower().split() or int(p.get("hips_order","-1"))<ORDER:
        raise ValueError("survey frame or format unsupported")
    width=int(p["hips_tile_width"])
    if not 8<=width<=1024:raise ValueError("unsupported tile size")
    return {"width":width,"properties_sha256":hashlib.sha256(raw).hexdigest(),"creator_did":p.get("creator_did"),"release":p.get("hips_release_date"),"copyright":p.get("obs_copyright")}
def describe(raw,width):
    import numpy as np
    from astropy.io import fits
    from scipy import ndimage
    with fits.open(BytesIO(raw),memmap=False) as hd:
        hd.verify("exception")
        if hd[0].header.get("NAXIS")!=2 or any(hd[0].header.get("NAXIS"+str(i))!=width for i in (1,2)):raise ValueError("wrong FITS tile dimensions")
        a=np.asarray(hd[0].data,dtype=float)
    valid=np.isfinite(a)
    coverage=float(valid.mean())
    if coverage<0.95:raise ValueError("tile coverage below 95 percent")
    med=float(np.median(a[valid]))
    mad=float(1.4826*np.median(np.abs(a[valid]-med)))
    if mad<=0 or not np.isfinite(mad):raise ValueError("degenerate background")
    z=np.zeros_like(a);z[valid]=(a[valid]-med)/mad
    mask=valid & (z>5)
    labs,n=ndimage.label(mask,structure=np.ones((3,3),dtype=int))
    counts=np.bincount(labs.ravel())[1:]
    sizes=counts[counts>=4]
    return {"finite_fraction":coverage,"bright_fraction":float(mask.mean()),"components_per_100k":float(len(sizes)*100000/a.size),"largest_component_fraction":float(sizes.max()/a.size) if len(sizes) else 0.0,"p95_robust_z":float(np.quantile(z[valid],.95))}
def fit_eval(records):
    import numpy as np
    keys=("bright_fraction","components_per_100k","largest_component_fraction","p95_robust_z")
    complete=[r for r in records if all(s in r["features"] for s in SURVEYS)]
    train=[r for r in complete if r["split"]=="train"]
    test=[r for r in complete if r["split"]=="holdout"]
    if len(train)<4 or len(test)<2:return {"status":"HOLD_INSUFFICIENT_DATA","train_n":len(train),"holdout_n":len(test)}
    def matrix(rows):
        return np.array([[r["features"][s][k] for s in ("DSS2_RED","2MASS_K") for k in keys] for r in rows])
    def labels(rows):return np.array([r["features"]["ALLWISE_W1"]["components_per_100k"] for r in rows])
    x=matrix(train);y=labels(train);xt=matrix(test);yt=labels(test)
    mean=x.mean(axis=0);scale=x.std(axis=0);scale[scale==0]=1
    a=(x-mean)/scale; b=(xt-mean)/scale
    coef=np.linalg.solve(a.T@a+np.eye(a.shape[1])*10,a.T@(y-y.mean()))
    pred=np.maximum(0,b@coef+y.mean())
    baseline=float(np.mean(np.abs(yt-y.mean())))
    mae=float(np.mean(np.abs(yt-pred)))
    distances=np.sqrt(np.mean(b*b,axis=1))
    return {"status":"TRAINED_PILOT","train_n":len(train),"holdout_n":len(test),"mae":mae,"baseline_mae":baseline,
      "benefit":baseline-mae,"model":{"mean":mean.tolist(),"scale":scale.tolist(),"weights":coef.tolist(),"intercept":float(y.mean()),"ridge_lambda":10},
      "holdout":[{"pixel":r["pixel"],"predicted":float(p),"observed":float(t),"feature_distance":float(d)} for r,p,t,d in zip(test,pred,yt,distances)],
      "authority":"FEATURE_FORECAST_ONLY","scientific_verdict":"HOLD"}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",required=True);args=p.parse_args()
    out=Path(args.out);out.mkdir(parents=True,exist_ok=False)
    metadata={};requests=0
    for survey,path in SURVEYS.items():
        try:
            requests+=1;metadata[survey]=props(get(ROOT+path+"/properties"))
        except Exception as e:metadata[survey]={"error":str(e)[:200]}
        time.sleep(1)
    records=[]
    for cell in plan():
        r={**cell,"features":{},"receipts":{}}
        for survey in SURVEYS:
            if "width" not in metadata[survey]:r["receipts"][survey]={"status":"UNKNOWN_PROPERTIES"};continue
            url=tile_url(survey,cell["pixel"])
            try:
                requests+=1;raw=get(url)
                r["features"][survey]=describe(raw,metadata[survey]["width"])
                r["receipts"][survey]={"status":"TILE_VALIDATED","url":url,"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw)}
            except Exception as e:r["receipts"][survey]={"status":"UNKNOWN","url":url,"error":str(e)[:200]}
            time.sleep(1)
        records.append(r)
        (out/"checkpoint.json").write_text(json.dumps({"records":records,"survey_metadata":metadata},indent=2,allow_nan=False))
    complete=sum(len(r["features"])==3 for r in records)
    packet={"schema":"JANUS.COSMOS.R4","survey_metadata":metadata,"requests":requests,"max_requests":39,"paid_provider":False,
       "records":records,"fully_sampled_tiles":complete,"order3_cells":768,"sampled_cell_fraction":complete/768,
       "model":fit_eval(records),"physical_classification":"NOT_TRAINED","active_admission":"HOLD","scientific_verdict":"HOLD"}
    (out/"result.json").write_text(json.dumps(packet,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in packet.items() if k!="records"},allow_nan=False))
    return 0 if complete>=6 and packet["model"]["status"]=="TRAINED_PILOT" else 1
if __name__=="__main__":raise SystemExit(main())
