"""R4 real published posterior transfer, not raw lens inversion or independent blind exam."""
import argparse, hashlib, json, sys
from pathlib import Path
from io import BytesIO
from urllib.request import Request,build_opener
import numpy as np
from janus_cosmos_aladin import NoRedirect
from astropy.cosmology import FlatLambdaCDM
ROOT=Path(__file__).resolve().parents[1]
PINS={"topa_capsule_gravity.py":"c2c9b9a91941ed621c7d76bf57550b5825c435d1","topa_capsule_spacetime.py":"67d24d3d3bbb94012b478e65a8fae01d57b4d446"}
REV="c5fa52be93b1aca3c3b0922e3e6342e3c5465fe9"
LIMIT=16*1024*1024

def bind(shared):
    p=Path(shared).resolve()
    for name,sha in PINS.items():
        b=(p/name).read_bytes()
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=sha:raise ValueError("shared drift")
    sys.path.insert(0,str(p))
    import topa_capsule_spacetime as m
    if Path(m.__file__).resolve()!=p/"topa_capsule_spacetime.py":raise ValueError("wrong module")
    return m

def read_chain(entry,revision):
    url="https://raw.githubusercontent.com/shsuyu/H0LiCOW-public/"+revision+"/h0licow_distance_chains/"+entry["file"]
    with build_opener(NoRedirect()).open(Request(url,headers={"User-Agent":"JANUS-Cosmos-R4 research"}),timeout=40) as res:
        raw=res.read(LIMIT+1)
        if res.status!=200 or len(raw)>LIMIT:raise ValueError("budget")
    if hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()!=entry["sha"]:raise ValueError("source hash")
    a=np.loadtxt(BytesIO(raw),skiprows=1,ndmin=2)
    if a.shape[1]!=entry["columns"] or len(a)<100 or not np.isfinite(a).all() or (a<=0).any():raise ValueError("invalid posterior")
    return a[:,-1],{"url":url,"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw),"samples":len(a)}

def ddt(entry,h0):
    c=FlatLambdaCDM(H0=h0,Om0=.3)
    zl,zs=entry["zl"],entry["zs"]
    return float((1+zl)*c.angular_diameter_distance(zl).value*c.angular_diameter_distance(zs).value/c.angular_diameter_distance_z1z2(zl,zs).value)

def summarize(a):
    return dict(zip(("q16","median","q84"),map(float,np.quantile(a,[.16,.5,.84]))))

def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m=bind(a.shared);memory=json.loads((ROOT/"data/cosmos/GRAVITY_MEMORY_R4.json").read_text())
    result={"schema":"JANUS.COSMOS.SPACETIME.R4","canonical_revision":REV,"scientific_verdict":"HOLD","physical_reconstruction":"NOT_PERFORMED","rays":m.exam(),"observations":{}}
    fit,test=memory["systems"][:2]
    x,rx=read_chain(fit,memory["revision"])
    # Fit a single parameter assuming a fixed cosmological model; no holdout data used.
    h=70*ddt(fit,70)/float(np.median(x))
    pred=ddt(test,h);baseline=ddt(test,70)
    y,ry=read_chain(test,memory["revision"])
    sy=summarize(y)
    result["observations"]={fit["name"]:{"receipt":rx,"posterior_mpc":summarize(x)},test["name"]:{"receipt":ry,"posterior_mpc":sy}}
    result["transfer"]={"fit_H0_km_s_Mpc":h,"fixed_Om0":.3,"holdout_prediction_mpc":pred,"baseline_H0":70,"baseline_prediction_mpc":baseline,
       "absolute_median_error_mpc":abs(pred-sy["median"]),"baseline_absolute_median_error_mpc":abs(baseline-sy["median"]),
       "within_central_68pct":sy["q16"]<=pred<=sy["q84"],"scope":"one-lens fit, one-lens transfer of published distance posteriors; not independent blind test or H0 measurement"}
    result["nimB_alternatives"]=[{"lambda":v,"source_scale":v,"delay_scale":v,"magnification_scale":1/v**2} for v in (.8,1.,1.2)]
    with open(a.out,"x") as f:json.dump(result,f,indent=2,allow_nan=False)
    print(json.dumps(result,allow_nan=False))
if __name__=="__main__":main()
