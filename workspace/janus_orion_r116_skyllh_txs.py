"""Native SkyLLH time-dependent TXS benchmark. Retrospective same-detector diagnostic."""
import argparse,importlib.metadata,json
from pathlib import Path
import numpy as np
import skyllh
from skyllh.core.config import Config
from skyllh.core.random import RandomStateService
from skyllh.analyses.i3.publicdata_ps.time_dependent_ps import (
    TXS_0506_PLUS056_SOURCE,create_analysis,unblind_single_flare,do_trials_with_em
)
def main(out):
    out.mkdir(parents=True,exist_ok=True)
    r=dict(schema="janus.orion.r116.skyllh.txs.v1",version=importlib.metadata.version("skyllh"),
        dataset="IceTracks-DR1/IC86_IV",scope="Retrospective known-source single-season benchmark, not independent evidence or a global sky discovery",physical_admission=False)
    def save():
        (out/"result.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
        print(json.dumps(r,allow_nan=False),flush=True)
    save()
    cfg=Config();cfg.set_ncpu(2);cfg["repository"]["base_path"]="/tmp/orion-r116-skyllh-cache"
    ds=skyllh.create_datasets("IceTracks-DR1",cfg=cfg,names=["IC86_IV"])
    a=create_analysis(cfg=cfg,datasets=ds,source=TXS_0506_PLUS056_SOURCE,box={"start":56937.81,"stop":57096.21})
    ts,params,status=a.unblind(RandomStateService(seed=1162030))
    r["published_box"]=dict(ts=float(ts),fit={k:float(v) for k,v in params.items()},minimizer_status=str(status));save()
    trials=a.do_trials(RandomStateService(seed=1162031),n=99,mean_n_sig=0,ncpu=2)
    v=np.asarray(trials["ts"],float)
    if v.shape!=(99,) or not np.isfinite(v).all():raise ValueError("invalid background trials")
    np.save(out/"fixed_box_null.npy",v,allow_pickle=False)
    r["published_box"].update(trials=len(v),exceedances=int(np.sum(v>=ts)),conditional_p=float((1+np.sum(v>=ts))/(len(v)+1)));save()
    # Time fit starts from a fixed Gaussian initialization; native EM searches
    # the selected season. 2017 alert not present in this season.
    b=create_analysis(cfg=cfg,datasets=ds,source=TXS_0506_PLUS056_SOURCE,gauss={"mu":57004.,"sigma":55.})
    ts,em,fit=unblind_single_flare(b)
    if ts is None or em is None or fit is None:raise ValueError("no native EM fit")
    r["free_time_fit"]=dict(ts=float(ts),em={k:float(em[k]) for k in em.dtype.names},fit=np.asarray(fit,float).tolist(),status="FIT_ONLY_NO_TRIAL_CORRECTION");save()
    # Same gamma grid as the native unblind; 19 trials only a coarse pilot.
    trials=do_trials_with_em(b,n=19,ncpu=2,seed=1162032,mean_n_sig=0,gamma_min=1,gamma_max=5,n_gamma=51)
    v=np.asarray(trials["ts"],float)
    if v.shape!=(19,) or not np.isfinite(v).all():raise ValueError("invalid EM null")
    np.save(out/"em_null.npy",v,allow_pickle=False)
    r["free_time_fit"].update(trials=len(v),exceedances=int(np.sum(v>=ts)),conditional_p=float((1+np.sum(v>=ts))/(len(v)+1)),status="COARSE_PILOT");save()
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);main(p.parse_args().out)
