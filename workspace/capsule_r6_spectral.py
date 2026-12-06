"""R6: non-generative per-band learned subpixel correction.
Frozen leave-one-sky-field-out evaluation; no extrapolated detail as evidence.
"""
import json,hashlib,pathlib,os
import numpy as np
from scipy.ndimage import zoom,gaussian_filter,maximum_filter
from numpy.lib.stride_tricks import sliding_window_view
from sklearn.linear_model import Ridge
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
ROOT=pathlib.Path("/tmp/r6")
OUT=pathlib.Path("r6-evidence");OUT.mkdir(exist_ok=True)
BANDS=("red","blue","K")
ALPHA=10.
def down(a):return a.reshape(a.shape[0]//2,2,a.shape[1]//2,2).mean(axis=(1,3))
def repeat(a):return np.repeat(np.repeat(a,2,0),2,1)
def project(a,l):return a+repeat(l-down(a))
def cubic(l):return zoom(l,2,order=3,grid_mode=True,mode="reflect")
def r5(l):return project(cubic(l),l)
def blocks(a):return a.reshape(a.shape[0]//2,2,a.shape[1]//2,2).transpose(0,2,1,3).reshape(-1,4)
def unblock(a,shape):return a.reshape(*shape,2,2).transpose(0,2,1,3).reshape(shape[0]*2,shape[1]*2)
def design(l):
    p=sliding_window_view(np.pad(l,2,mode="reflect"),(5,5)).reshape(-1,25)
    return p-p[:,12,None]
def normalization(l):
    mid=float(np.median(l));scale=max(float(np.percentile(l,99)-np.percentile(l,1)),1e-10)
    return mid,scale
def prepare(a):
    l=down(a);mid,scale=normalization(l);z=(a-mid)/scale;low=(l-mid)/scale
    return design(low),blocks(z-r5(low))
def fit_model(images):
    x,y=zip(*(prepare(a) for a in images));m=Ridge(alpha=ALPHA,fit_intercept=False).fit(np.concatenate(x),np.concatenate(y))
    return m.coef_
def restore(l,coef):
    mid,scale=normalization(l);low=(l-mid)/scale
    d=design(low)@coef.T;d-=d.mean(axis=1,keepdims=True)
    # No unbounded extrapolation: cap learned correction by local input range.
    patch=sliding_window_view(np.pad(low,2,mode="reflect"),(5,5))
    cap=.5*np.ptp(patch,axis=(-1,-2)).ravel()
    d*=np.minimum(1.,cap/np.maximum(np.max(abs(d),axis=1),1e-12))[:,None]
    return project((r5(low)+unblock(d,low.shape))*scale+mid,l)
def peak_mask(a,threshold):
    h=gaussian_filter(a,.8)-gaussian_filter(a,7)
    peaks=(h==maximum_filter(h,7))&(h>threshold)
    peaks[:10]=False;peaks[-10:]=False;peaks[:,:10]=False;peaks[:,-10:]=False
    return np.argwhere(peaks)
def peak_stats(ref,pred):
    h=gaussian_filter(ref,.8)-gaussian_filter(ref,7)
    m=np.median(h);s=1.4826*np.median(abs(h-m));threshold=float(m+7*max(s,1e-12))
    a=peak_mask(ref,threshold);b=peak_mask(pred,threshold)
    if len(a) and len(b):
        from scipy.optimize import linear_sum_assignment
        d=np.linalg.norm(a[:,None,:]-b[None,:,:],axis=2)
        i,j=linear_sum_assignment(np.where(d<=2,d,1e6));ok=d[i,j]<=2
        tp=int(ok.sum()); shifts=d[i[ok],j[ok]]
    else:tp=0;shifts=[]
    return {"reference_peaks":len(a),"predicted_peaks":len(b),"matched":tp,"unmatched_predicted":len(b)-tp,"missed":len(a)-tp,"matched_median_shift_px":float(np.median(shifts)) if len(shifts) else None}
def metrics(ref,pred,l):
    scale=max(float(np.percentile(ref,99)-np.percentile(ref,1)),1e-10)
    return {"nrmse":float(np.sqrt(np.mean((ref-pred)**2))/scale),"rebin_nrmse":float(np.sqrt(np.mean((down(pred)-l)**2))/scale),**peak_stats(ref,pred)}
def read():
    report=json.loads((ROOT/"data/cat-log/image-discoveries/runs/2026-12-06.json").read_text())
    assert report["run_id"]=="47585996180"
    data={b:{} for b in BANDS};prov=[]
    for field in report["fields"]:
        for im in field["images"]:
            if "original_fits_member" not in im:continue
            p=ROOT/im["original_fits_member"];raw=p.read_bytes()
            assert hashlib.sha256(raw).hexdigest()==im["sha256"]
            b=im["survey"].split("/")[-1]
            with fits.open(p) as h:
                a=np.squeeze(h[0].data).astype(float);w=WCS(h[0].header).celestial
            assert a.shape==(256,256) and np.isfinite(a).mean()>.99 and w.has_celestial
            c=SkyCoord(*field["center"],unit="deg")
            assert w.pixel_to_world(127.5,127.5).separation(c).arcsec<3
            a=np.nan_to_num(a,nan=float(np.nanmedian(a)))
            data[b][field["index"]]=a
            prov.append({"band":b,"field":field["index"],"sha256":im["sha256"],"survey":im["survey"]})
    assert all(set(v)=={0,1,2} for v in data.values())
    return data,prov
def main():
    data,prov=read();rows=[];models=[]
    for band,fields in data.items():
        for test,ref in sorted(fields.items()):
            train=[v for k,v in fields.items() if k!=test];coef=fit_model(train)
            model=OUT/f"{band}-holdout-{test}.npz";np.savez_compressed(model,coef=coef,alpha=ALPHA)
            models.append({"band":band,"heldout":test,"sha256":hashlib.sha256(model.read_bytes()).hexdigest(),"path":model.name})
            for mode in ("box","blur_shift"):
                # Additional unknown PSF-like blur stresses transfer; not actual telescope PSF.
                low=down(ref if mode=="box" else gaussian_filter(ref,.8))
                methods={"cubic":cubic(low),"r5":r5(low),"r6":restore(low,coef)}
                for name,pred in methods.items():
                    d=metrics(ref,pred,low);rows.append({"band":band,"field":test,"degradation":mode,"method":name,**d})
                    if mode=="box" and name=="r6":
                        np.savez_compressed(OUT/f"{band}-field-{test}-comparison.npz",reference=ref,low=low,r5=methods["r5"],r6=pred,residual=ref-pred)
    agg=[]
    for b in BANDS:
        for mode in ("box","blur_shift"):
            for name in ("cubic","r5","r6"):
                v=[r for r in rows if r["band"]==b and r["degradation"]==mode and r["method"]==name]
                agg.append({"band":b,"degradation":mode,"method":name,"mean_nrmse":float(np.mean([r["nrmse"] for r in v])),"max_rebin_nrmse":max(r["rebin_nrmse"] for r in v),"unmatched_predicted":sum(r["unmatched_predicted"] for r in v),"missed":sum(r["missed"] for r in v),"reference_peaks":sum(r["reference_peaks"] for r in v)})
    gates=[]
    for b in BANDS:
        def pick(mode,m):return next(x for x in agg if x["band"]==b and x["degradation"]==mode and x["method"]==m)
        a,c=pick("box","r5"),pick("box","r6");s,t=pick("blur_shift","r5"),pick("blur_shift","r6")
        improvement=1-c["mean_nrmse"]/a["mean_nrmse"]
        passed=improvement>=.02 and c["unmatched_predicted"]<=a["unmatched_predicted"] and c["max_rebin_nrmse"]<1e-10 and t["mean_nrmse"]<=s["mean_nrmse"]*1.02 and t["unmatched_predicted"]<=s["unmatched_predicted"]
        gates.append({"band":b,"relative_rmse_improvement":improvement,"shadow_gate":"PASS" if passed else "HOLD","status":"RESEARCH_ONLY"})
    result={"schema":"janus.capsule.r6.v1","run_id":os.environ.get("GITHUB_RUN_ID"),"source_run":47585996180,"source_artifact":15960142426,"images":len(prov),"folds":9,"training_lr_blocks_per_fold":32768,"test_native_pixels_per_fold":65536,"scale":2,"method":"ridge local subpixel residual + exact block-mean projection","alpha":ALPHA,"provenance":prov,"models":models,"rows":rows,"aggregate":agg,"gates":gates,"scientific_status":"HOLD","independent_telescope_validation":False,"psf_calibrated":False,"upscaled_detection_allowed":False,"limitations":"HiPS resampled survey images, artificial 2x degradation; 3 spatial fields only; no detector-level flux calibration, no actual new angular resolution. Peak counts are diagnostics, not calibrated false discovery probability. No transfer between bands."}
    (OUT/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("R6_RESULT "+json.dumps({k:result[k] for k in ("images","folds","aggregate","gates","scientific_status")}))
if __name__=="__main__":main()
