"""Real light-curve pilot and observation-bound history, no assumed line-of-sight geometry."""
import argparse,hashlib,json,sys
from pathlib import Path
from urllib.request import Request,build_opener
from janus_cosmos_aladin import NoRedirect,run
from janus_cosmos_relativistic import URL,parse,seasons,fit
PINS={"topa_capsule_gravity.py":"c2c9b9a91941ed621c7d76bf57550b5825c435d1","topa_capsule_relativistic.py":"1fbab9b4cf17129ca4e56978083317c678ffa710","topa_capsule_photon_history.py":"896bf8bb8b859266c86b92c9cfc3d32fac767082"}
REV="0fd515bbf975d74f7899df03a6ccbf2d525d7a0a"
def bind(shared):
    p=Path(shared).resolve()
    for name,sha in PINS.items():
        b=(p/name).read_bytes()
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=sha:raise ValueError("shared drift")
    sys.path.insert(0,str(p))
    import topa_capsule_photon_history as m
    if Path(m.__file__).resolve()!=p/"topa_capsule_photon_history.py":raise ValueError("wrong module")
    return m

def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    m=bind(a.shared);root=Path(a.out);root.mkdir(exist_ok=False)
    with build_opener(NoRedirect()).open(Request(URL,headers={"User-Agent":"JANUS bounded research"}),timeout=30) as res:
        raw=res.read(1048577)
        if res.status!=200 or len(raw)>1048576:raise ValueError("transport")
    sha=hashlib.sha256(raw).hexdigest()
    data=parse(raw);g=seasons(data);split=len(g)*2//3
    if split<2 or len(g)-split<2:raise ValueError("season split")
    train,test=g[:split],g[split:]
    candidates=fit(train);lag=candidates[0]["lag_days"]
    matched=m.matched_delay(test,lag)
    relative=m.relative_history(test,lag)
    (root/"relative_history.json").write_text(json.dumps({"clock":"B image observer MHJD","intrinsic_source_magnitude":None,"rows":relative},indent=2,allow_nan=False))
    r=run(172.9647446,-12.5329767,.005,root/"aladin")
    aladin={"receipt_sha256":hashlib.sha256((root/"aladin/receipt.json").read_bytes()).hexdigest(),"transport_validated":sum(x["status"]=="TRANSPORT_VALIDATED" for x in r["receipts"]),"source_count":len(r["receipts"]),"geometry":"HOLD_UNCALIBRATED_PSF"}
    result={"schema":"JANUS.COSMOS.PHOTON_HISTORY.R5","canonical_revision":REV,"target":"RX J1131-1231","provenance":{"url":URL,"sha256":sha,"epochs":len(data)},"temporal":{"train_seasons":len(train),"holdout_seasons":len(test),"lag_days":lag,"matched":matched,"relative_rows":len(relative),"reference_delay_days":91.4,"absolute_emission_epoch":None},"nimb":candidates,"gravity":{"lens_known":True,"individual_plane_parameters":None,"path":None},"spectral":{"redshift":None,"tau_abs":None,"tau_scatter":None,"reason":"not inferred from single-band light curve"},"aladin":aladin,"singularity":{"status":"NOT_EVALUATED","reason":"no calibrated residual distribution for source geometry"},"native_training":False,"scientific_verdict":"HOLD"}
    result["history_sha256"]=m.digest(result)
    (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False));print(json.dumps(result,allow_nan=False))
    if matched["status"]!="MATCHED_SUPPORT" or aladin["transport_validated"]!=aladin["source_count"]:raise SystemExit(1)
if __name__=="__main__":main()
