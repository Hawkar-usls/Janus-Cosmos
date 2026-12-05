"""Real light curve lag pilot: chronological holdout, no independent blind claim."""
import argparse,hashlib,json,sys
from pathlib import Path
from urllib.request import Request,build_opener
import numpy as np
from janus_cosmos_aladin import NoRedirect,run
URL="https://www.epfl.ch/labs/lastro/wp-content/uploads/2019/08/RXJ1131_Tewes2013.rdb_-1.txt"
PINS={"topa_capsule_gravity.py":"c2c9b9a91941ed621c7d76bf57550b5825c435d1","topa_capsule_relativistic.py":"1fbab9b4cf17129ca4e56978083317c678ffa710"}
REV="20ca6ca0f1e97cebb1b83236f5a2bf6bf907b878"
def bind(shared):
    p=Path(shared).resolve()
    for n,s in PINS.items():
        b=(p/n).read_bytes()
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=s:raise ValueError("shared drift")
    sys.path.insert(0,str(p))
    import topa_capsule_relativistic as m
    if Path(m.__file__).resolve()!=p/"topa_capsule_relativistic.py":raise ValueError("wrong module")
    return m
def parse(raw):
    lines=raw.decode("utf-8-sig").splitlines()
    if lines[0].split()[:9]!=["mhjd","mag_A","magerr_A","mag_B","magerr_B","mag_C","magerr_C","mag_D","magerr_D"]:raise ValueError("schema")
    data=[]
    for line in lines[2:]:
        if not line.strip():continue
        r=list(map(float,line.split()[:9]))
        if len(r)!=9 or not np.isfinite(r).all() or any(r[i]<=0 for i in (2,4,6,8)):raise ValueError("row")
        data.append(r)
    a=np.array(data);a=a[np.argsort(a[:,0])]
    if len(a)<100:raise ValueError("too few epochs")
    return a
def seasons(a):
    return [x for x in np.split(a,np.where(np.diff(a[:,0])>70)[0]+1) if len(x)>=20]
def score(groups,lag,col=7):
    errors=[];pairs=0
    for a in groups:
        t=a[:,0];query=t-lag
        k=np.searchsorted(t,query);k=np.clip(k,1,len(t)-1)
        valid=(query>=t[0])&(query<=t[-1])&((t[k]-t[k-1])<=18)
        if valid.sum()<12:continue
        # D(t) compared with B(t-lag). Fit only nuisance linear trend per season.
        diff=a[valid,col]-np.interp(query[valid],t,a[:,3])
        x=t[valid]-t[valid].mean()
        coef=np.linalg.lstsq(np.c_[np.ones(len(x)),x],diff,rcond=None)[0]
        res=diff-np.c_[np.ones(len(x)),x]@coef
        errors.append(float(np.sqrt(np.mean(res**2))));pairs+=len(x)
    if len(errors)<2:return None
    return {"rmse_season_mean_mag":float(np.mean(errors)),"seasons":len(errors),"pairs":pairs}
def fit(groups,col=7):
    candidates=[]
    for lag in range(-120,121):
        v=score(groups,lag,col)
        if v:candidates.append({"lag_days":lag,**v})
    if not candidates:raise ValueError("no supported lags")
    # Reject low-overlap lags rather than allowing them to win by missing data.
    max_pairs=max(v["pairs"] for v in candidates)
    candidates=[v for v in candidates if v["pairs"]>=.35*max_pairs]
    candidates.sort(key=lambda v:v["rmse_season_mean_mag"])
    return candidates[:8]
def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    with build_opener(NoRedirect()).open(Request(URL,headers={"User-Agent":"JANUS research bounded"}),timeout=25) as res:
        raw=res.read(1048577)
        if res.status!=200 or len(raw)>1048576:raise ValueError("transport")
    data=parse(raw);g=seasons(data);split=len(g)*2//3
    if split<2 or len(g)-split<2:raise ValueError("season split")
    train,test=g[:split],g[split:]
    alternatives=fit(train);lag=alternatives[0]["lag_days"]
    control=fit(train,1)[0]
    result={"schema":"JANUS.COSMOS.RELATIVISTIC.R41","canonical_revision":REV,"light_curve":{"url":URL,"sha256":hashlib.sha256(raw).hexdigest(),"rows":len(data),"seasons":len(g),"train_seasons":len(train),"holdout_seasons":len(test),"time_system":"MHJD","sign":"positive D arrives later than B","fit":alternatives[0],"holdout":score(test,lag),"holdout_zero":score(test,0),"near_zero_control_AB":control,"published_DB_days":91.4,"published_DB_sigma_days":1.2,"method":"interpolation plus per-season linear nuisance fit; fixed lag on holdout; no calibrated uncertainty"},"nimb_alternatives":alternatives,"physics":m.exam(),"scientific_verdict":"HOLD","native_training":False}
    # Real ALADIN control: known lens, not a claimed newly detected one.
    r=run(172.9647446,-12.5329767,.005,root/"aladin")
    result["aladin"]={"target":"RX J1131-1231","receipt_sha256":hashlib.sha256((root/"aladin/receipt.json").read_bytes()).hexdigest(),"transport_validated":sum(x["status"]=="TRANSPORT_VALIDATED" for x in r["receipts"]),"source_count":len(r["receipts"]),"geometry":"HOLD_UNCALIBRATED_PSF"}
    (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in result.items() if k!="physics"},allow_nan=False))
if __name__=="__main__":main()
