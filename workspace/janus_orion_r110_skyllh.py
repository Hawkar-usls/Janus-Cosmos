"""Native SkyLLH pilot, not independent validation of postselected IceCube targets."""
import argparse,json,math,importlib.metadata
from pathlib import Path
import numpy as np
import skyllh
from skyllh.core.config import Config
from skyllh.core.source_model import PointLikeSource
from skyllh.core.random import RandomStateService
from skyllh.analyses.i3.publicdata_ps.time_integrated_ps import create_analysis
TARGETS=[("NGC1068_CONTROL",40.669625,-0.01329),("4FGL J1043.2+2408",160.8052978515625,24.145999908447266),("4FGL J1054.5+2211",163.62789916992188,22.191299438476562)]
def main(out):
    out.mkdir(parents=True,exist_ok=True)
    r=dict(schema="janus.orion.r110.skyllh.pilot.v1",version=importlib.metadata.version("skyllh"),dataset="IceTracks-DR2",rows=[],physical_admission=False,scope="Postselected same detector; pilot 99 background trials per target; no global discovery claim.")
    def save(): (out/"result.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    save()
    cfg=Config();cfg.set_ncpu(2);cfg["repository"]["base_path"]="/tmp/orion-r110-skyllh-cache"
    try:
        ds=skyllh.create_datasets("IceTracks-DR2",cfg=cfg)
        for i,(name,ra,dec) in enumerate(TARGETS):
            row=dict(source=name,ra_deg=ra,dec_deg=dec)
            try:
                a=create_analysis(cfg=cfg,datasets=ds,source=PointLikeSource(ra=math.radians(ra),dec=math.radians(dec),name=name))
                ts,params,status=a.unblind(RandomStateService(seed=20261130+i))
                row.update(ts=float(ts),fit={k:float(v) for k,v in params.items()},minimizer_status=str(status),status="FIT_ONLY")
                if name!="NGC1068_CONTROL":
                    trials=a.do_trials(RandomStateService(seed=20261140+i),n=99,mean_n_sig=0,ncpu=2)
                    col=next(k for k in trials.dtype.names if k.lower()=="ts");v=np.asarray(trials[col],float)
                    if v.shape!=(99,) or not np.isfinite(v).all():raise ValueError("bad trial output")
                    np.save(out/("trials_"+str(i)+".npy"),v,allow_pickle=False)
                    row.update(null_trials=len(v),local_p=float((1+np.sum(v>=ts))/(1+len(v))),status="PILOT_CALIBRATED_NOT_GLOBAL")
            except Exception as e:row.update(status="HOLD",error_type=type(e).__name__)
            r["rows"].append(row);save()
    except Exception as e:r.update(status="HOLD",error_type=type(e).__name__);save()
    print(json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);main(p.parse_args().out)
