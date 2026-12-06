"""R6.2: calibrated transfer using disjoint peripheral calibrators and central test areas."""
import pathlib,json,hashlib,io,os,csv,time,re
import numpy as np
from astropy.io import fits,ascii
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from scipy.ndimage import map_coordinates,gaussian_filter
from scipy.optimize import least_squares
from sklearn.linear_model import Ridge
from capsule_r6_spectral import design,blocks,unblock,project,r5,down,peak_stats
import capsule_r61_multi_telescope as old
import janus_cosmos_aladin as aladin
OUT=pathlib.Path("r62-evidence");OUT.mkdir(exist_ok=True);old.OUT=OUT
# Two known training fields and three new blind central regions; fixed before retrieval.
FIELDS=[(253.973,-18.372,"train"),(235.753,16.581,"train"),(83.55,-4.35,"train"),(82.9,6.1,"test"),(195.4,26.8,"test"),(290.2,22.4,"test")]
N=384;H=768;FOV=192/3600
def header(raw):
    with fits.open(io.BytesIO(raw)) as h:
        return {k:str(h[0].header[k]) for k in ("DATE-OBS","MJD-OBS","MJD-BEG","MJD-END","DATE-AVG","TIMESYS","BUNIT","FILTER","SURVEY","BSOFTEN","BOFFSET") if k in h[0].header}
def profile(a,x,y,pix):
    x,y=float(x),float(y);n=int(np.ceil(5/pix))
    ix,iy=round(x),round(y)
    if ix<n or iy<n or ix>=a.shape[1]-n or iy>=a.shape[0]-n:return None
    z=a[iy-n:iy+n+1,ix-n:ix+n+1];yy,xx=np.indices(z.shape)
    xx=(xx+ix-n-x)*pix;yy=(yy+iy-n-y)*pix;r=np.hypot(xx,yy)
    ann=(r>3.8)&(r<5);use=r<3.5
    bg=np.median(z[ann]);noise=max(1.4826*np.median(abs(z[ann]-bg)),1e-9)
    amp=float(np.max(z[r<1.5])-bg)
    if amp<12*noise:return None
    v=z[use];u=xx[use];w=yy[use]
    def fun(p):
        A,dx,dy,s,b,bx,by=p
        return (A*np.exp(-((u-dx)**2+(w-dy)**2)/(2*s*s))+b+bx*u+by*w-v)/noise
    p=least_squares(fun,[amp,0,0,1.,bg,0,0],bounds=([0,-2,-2,.22,-np.inf,-np.inf,-np.inf],[amp*5,2,2,3,np.inf,np.inf,np.inf]),loss="soft_l1",max_nfev=70)
    A,dx,dy,s,*_=p.x
    if not p.success or abs(dx)>1.8 or abs(dy)>1.8 or not .23<s<2.8:return None
    return {"dx":float(dx),"dy":float(dy),"fwhm":float(s*2.355),"amplitude":float(A),"snr_proxy":float(A/noise)}
def calibration(i,c,lo,lw,hi,hw):
    q=f"SELECT TOP 12001 source_id,ra,dec,phot_g_mean_mag,bp_rp,pmra,pmdec,pmra_error,pmdec_error FROM gaiadr3.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{c.ra.deg},{c.dec.deg},0.041))=1"
    rec,raw=old.get("https://gea.esac.esa.int/tap-server/tap/sync",dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),f"{i}-gaia.csv")
    out={"query":rec,"status":"HOLD","controls":[],"epoch_status":"STACK_AND_HIPS_EPOCH_UNRESOLVED","rejected":{}}
    if raw is None:return out
    rd=csv.DictReader(io.StringIO(raw.decode("utf-8-sig")));rows=list(rd)
    assert {"source_id","ra","dec","phot_g_mean_mag","bp_rp","pmra","pmdec","pmra_error","pmdec_error"}<=set(rd.fieldnames or []) and len(rows)<12001
    cc=SkyCoord([float(x["ra"]) for x in rows],[float(x["dec"]) for x in rows],unit="deg")
    assert np.all(cc.separation(c).deg<=.0411)
    counts=out["rejected"]
    def reject(s):counts[s]=counts.get(s,0)+1
    for j,r in enumerate(rows):
        try:
            g=float(r["phot_g_mean_mag"]);pm=np.hypot(float(r["pmra"]),float(r["pmdec"]));err=np.hypot(float(r["pmra_error"]),float(r["pmdec_error"]))
            if not 12<=g<=19 or not np.isfinite(pm+err) or pm+3*err>12:reject("magnitude_motion");continue
            x,y=map(float,lw.world_to_pixel(cc[j]));u,v=map(float,hw.world_to_pixel(cc[j]))
            if not (16<x<N-16 and 16<y<N-16 and 28<u<H-28 and 28<v<H-28):reject("edge");continue
            # Calibration stars separated from evaluation central 64 arcsec by at least 12 arcsec.
            if max(abs(x-(N-1)/2),abs(y-(N-1)/2))<88:reject("central_exclusion");continue
            sep=cc.separation(cc[j]).arcsec
            if np.any((sep>.001)&(sep<8)):reject("crowding");continue
            a=profile(lo,x,y,.5);b=profile(hi,u,v,.25)
            if not a or not b:reject("profile");continue
            ca=lw.pixel_to_world(x+a["dx"]/.5,y+a["dy"]/.5);cb=hw.pixel_to_world(u+b["dx"]/.25,v+b["dy"]/.25)
            ddx,ddy=ca.spherical_offsets_to(cb)
            color=float(r["bp_rp"]) if r["bp_rp"] else None
            out["controls"].append({"id":r["source_id"],"dss":a,"ps1":b,"offset_arcsec":[float(ddx.arcsec),float(ddy.arcsec)],"pm_bound_80yr_arcsec":float((pm+3*err)*.08),"bp_rp":color if color is not None and np.isfinite(color) else None,"split":"fit" if int(hashlib.sha256(r["source_id"].encode()).hexdigest()[-1],16)%2==0 else "verify"})
        except (ValueError,TypeError,OverflowError):reject("invalid")
    fit=[x for x in out["controls"] if x["split"]=="fit"];val=[x for x in out["controls"] if x["split"]=="verify"]
    if len(fit)<3 or len(val)<2:return out
    offset=np.median([x["offset_arcsec"] for x in fit],axis=0)
    if np.linalg.norm(offset)>2:return out
    v=np.array([x["offset_arcsec"] for x in val])
    before=float(np.median(np.linalg.norm(v,axis=1)));after=float(np.median(np.linalg.norm(v-offset,axis=1)))
    # Never choose an offset based on the central evaluation reference.
    out.update(status="CALIBRATION_DIAGNOSTIC",fit=len(fit),verify=len(val),offset_arcsec=offset.tolist(),verify_before_arcsec=before,verify_after_arcsec=after,dss_fwhm_median=float(np.median([x["dss"]["fwhm"] for x in fit])),ps1_fwhm_median=float(np.median([x["ps1"]["fwhm"] for x in fit])))
    out["alignment_accepted"]=bool(after<before and after<1.)
    # Empirical relative amplitude/color association only, not calibrated flux.
    col=[x for x in fit if x["bp_rp"] is not None]
    if len(col)>=5:
        X=np.array([[1,x["bp_rp"]] for x in col]);Y=np.log([x["ps1"]["amplitude"]/x["dss"]["amplitude"] for x in col])
        beta=np.linalg.lstsq(X,Y,rcond=None)[0];out["color_transfer_diagnostic"]=beta.tolist()
        cv=[x for x in val if x["bp_rp"] is not None]
        if cv:
            yy=np.log([x["ps1"]["amplitude"]/x["dss"]["amplitude"] for x in cv]);out["color_verify_rmse"]=float(np.sqrt(np.mean((yy-np.array([[1,x["bp_rp"]] for x in cv])@beta)**2)))
    return out
def normalize(a,mask):
    med=np.median(a[mask]);scale=max(np.percentile(a[mask],99.5)-med,1e-9)
    return (a-med)/scale
def main():
    fields=[];pairs={}
    for i,(ra,dec,split) in enumerate(FIELDS):
        f={"field":i,"center":[ra,dec],"split":split,"status":"HOLD"};fields.append(f);c=SkyCoord(ra,dec,unit="deg")
        try:
            q=dict(hips="CDS/P/DSS2/red",ra=ra,dec=dec,fov=FOV,width=N,height=N,projection="TAN",coordsys="icrs",format="fits")
            r,raw=aladin.fetch("hips_dss",aladin.FITS,q);f["dss"]=r
            if raw is None:raise ValueError("DSS unavailable")
            p=OUT/f"{i}-dss.fits";p.write_bytes(raw);r["path"]=p.name;assert hashlib.sha256(raw).hexdigest()==r["sha256"]
            f["dss_header"]=header(raw);lo,lw=old.parse(raw,c,N)
            r,raw=old.get(old.PS1+"ps1filenames.py",dict(ra=ra,dec=dec,filters="r",type="stack"),f"{i}-list.txt");f["ps1_list"]=r
            if raw is None:raise ValueError("PS1 list unavailable")
            t=ascii.read(raw.decode());names=[str(x["filename"]) for x in t if str(x["filter"])=="r"];name=names[0]
            assert re.fullmatch(r"[A-Za-z0-9_./+-]{1,512}",name) and ".." not in name.split("/") and name.endswith((".fits",".fits.fz"))
            r,raw=old.get(old.PS1+"fitscut.cgi",dict(ra=ra,dec=dec,size=H,format="fits",red=name),f"{i}-ps1.fits");f["ps1"]=r
            if raw is None:raise ValueError("PS1 image unavailable")
            f["ps1_header"]=header(raw);hi,hw=old.parse(raw,c,H)
            try:cal=calibration(i,c,lo,lw,hi,hw)
            except Exception as e:cal={"status":"HOLD","error":repr(e),"controls":[]}
            f["calibration"]=cal
            yy,xx=np.indices((H,H));sky=lw.pixel_to_world((xx+.5)/2-.5,(yy+.5)/2-.5)
            from astropy import units as u
            sky2=sky.spherical_offsets_by(*(np.asarray(cal["offset_arcsec"])*u.arcsec)) if cal.get("alignment_accepted") else sky
            def grid(sky):
                x,y=hw.world_to_pixel(sky);valid=(x>=0)&(x<=H-1)&(y>=0)&(y<=H-1)
                assert valid[256:512,256:512].all()
                return map_coordinates(hi,[y,x],order=1,mode="nearest"),valid
            h0,v0=grid(sky);h,v=grid(sky2)
            mask=(np.maximum(abs(xx-(H-1)/2),abs(yy-(H-1)/2))>184)&(np.maximum(abs(xx-(H-1)/2),abs(yy-(H-1)/2))<330)&v&v0
            # Normalize using peripheral pixels only; central high resolution not used for calibration.
            l=normalize(lo,down(mask.astype(float))==1)
            h=normalize(h,mask);h0=normalize(h0,mask)
            # Relative response fit using peripheral PSF-matched samples. No absolute photometry.
            if cal["status"]=="CALIBRATION_DIAGNOSTIC":
                sigma=np.sqrt(max(0,cal["dss_fwhm_median"]**2-cal["ps1_fwhm_median"]**2))/2.355/.25
            else:sigma=0
            ph=down(gaussian_filter(h,sigma));m=down(mask.astype(float))==1
            xx1=l[m];yy1=ph[m];cut=(xx1>np.percentile(xx1,50))&(xx1<np.percentile(xx1,99.5))
            A=np.column_stack([xx1[cut],np.ones(cut.sum())])
            beta=least_squares(lambda b:A@b-yy1[cut],[1.,0.],bounds=([.05,-2],[20,2]),loss="soft_l1",f_scale=.1).x
            # Save baseline and calibrated input separately. Restrict reconstruction to center.
            lc=l[128:256,128:256];hc=h[256:512,256:512];hbase=h0[256:512,256:512]
            adj=lc*beta[0]+beta[1]
            f.update(status="PAIR_PASS",relative_response=beta.tolist(),psf_blur_sigma_high_px=float(sigma))
            pairs[i]=(lc,adj,hbase,hc,cal)
            np.savez_compressed(OUT/f"{i}-pair.npz",low=lc,adjusted_low=adj,reference_wcs=hbase,reference_calibrated=hc)
        except Exception as e:f["error"]=repr(e)
        print("R62_FIELD "+json.dumps({**f,"calibration":{k:v for k,v in f.get("calibration",{}).items() if k!="controls"},"controls":len(f.get("calibration",{}).get("controls",[]))}),flush=True);time.sleep(1)
    train=[i for i in pairs if FIELDS[i][2]=="train"];test=[i for i in pairs if FIELDS[i][2]=="test"]
    report={"schema":"janus.capsule.r62.v1","run_id":os.environ["GITHUB_RUN_ID"],"fields":fields,"train":train,"test":test,"rows":[],"scientific_status":"HOLD","native_discovery_only":True,"epoch":"Low proper-motion control screen (80-year assumed bound); actual epoch and variability unresolved.","limitations":"Peripheral calibration uses held-out field data but central high-resolution reference withheld from fitting; survey bandpass/depth mismatch remains. Gaussian profile approximation; no absolute flux."}
    if len(train)>=2 and len(test)>=1:
        xs=[];ys=[]
        def features(a,cal):
            x=design(a);w=cal.get("dss_fwhm_median",0);v=cal.get("ps1_fwhm_median",0)
            return np.concatenate([x,x*w/3,x*v/3],axis=1)
        for i in train:
            _,l,_,h,c=pairs[i];x=features(l,c);y=blocks(h-r5(l));y-=y.mean(1,keepdims=True);xs.append(x);ys.append(y)
        coef=Ridge(alpha=30,fit_intercept=False).fit(np.concatenate(xs),np.concatenate(ys)).coef_
        p=OUT/"transfer-weights.npz";np.savez_compressed(p,coef=coef);report["model_sha256"]=hashlib.sha256(p.read_bytes()).hexdigest()
        for i in test:
            raw,l,ref0,ref,c=pairs[i];d=features(l,c)@coef.T;d-=d.mean(1,keepdims=True)
            cap=.5*np.ptp(np.lib.stride_tricks.sliding_window_view(np.pad(l,2,mode="reflect"),(5,5)),axis=(-1,-2)).ravel()
            d*=np.minimum(1,cap/np.maximum(np.max(abs(d),axis=1),1e-12))[:,None]
            pred=project(r5(l)+unblock(d,l.shape),l)
            for name,a,refx in [("R5_WCS",r5(raw),ref0),("R5_calibrated",r5(l),ref),("R62",pred,ref)]:
                report["rows"].append({"field":i,"method":name,"rmse":float(np.sqrt(np.mean((a-refx)**2))),"rebin_rmse":float(np.sqrt(np.mean((down(a)-(raw if name=="R5_WCS" else l))**2))),**peak_stats(refx,a)})
            np.savez_compressed(OUT/f"{i}-reconstructions.npz",reference=ref,r5=r5(l),r62=pred,residual=ref-pred)
    report["gate"]="HOLD" # external calibration and broader independent exam required
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("R62_RESULT "+json.dumps({k:v for k,v in report.items() if k!="fields"}))
if __name__=="__main__":main()
