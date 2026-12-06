"""R6.1: actual DSS/Pan-STARRS r pairs; independent sky holdout, no discovery promotion."""
import pathlib,json,hashlib,io,time,os,csv
from urllib.request import Request,urlopen
from urllib.parse import urlencode
import numpy as np
from astropy.io import fits,ascii
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from scipy.ndimage import map_coordinates,gaussian_filter
from sklearn.linear_model import Ridge
from capsule_r6_spectral import design,blocks,unblock,project,r5,down,peak_stats
import janus_cosmos_aladin as aladin

OUT=pathlib.Path("r61-evidence");OUT.mkdir(exist_ok=True)
FIELDS=[(253.973,-18.372),(45.324,-27.435),(235.753,16.581),(35.5144873,14.6541476),(141.0094915,20.1797235),(206.5708893,-9.1001047)]
FOV=64/3600
PS1="https://ps1images.stsci.edu/cgi-bin/"
def get(base,params,name,cap=4000000):
    u=base+"?"+urlencode(params)
    rec={"url":u,"status":"UNKNOWN"}
    try:
        with urlopen(Request(u,headers={"User-Agent":"JANUS astronomical research"}),timeout=30) as r:raw=r.read(cap+1)
        if len(raw)>cap:raise ValueError("byte cap")
        p=OUT/name;p.write_bytes(raw)
        rec.update(status="RETRIEVED",path=name,sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw))
        return rec,raw
    except Exception as e:rec["error"]=repr(e);return rec,None
def parse(raw,center,n):
    with fits.open(io.BytesIO(raw)) as h:
        h.verify("exception");a=np.squeeze(h[0].data).astype(float);w=WCS(h[0].header).celestial
    if a.shape!=(n,n) or not w.has_celestial or np.isfinite(a).mean()<.99:raise ValueError("bad image shape or coverage")
    if w.pixel_to_world((n-1)/2,(n-1)/2).separation(center).arcsec>3:raise ValueError("center mismatch")
    return np.nan_to_num(a,nan=float(np.nanmedian(a))),w
def norm(a):
    m=np.median(a);s=max(np.percentile(a,99.5)-m,1e-9)
    return (a-m)/s
def psf_width(a,x,y,pix):
    yy,xx=np.indices(a.shape);r=np.hypot(xx-x,yy-y)*pix
    core=r<=3.;ann=(r>=4)&(r<=6)
    if core.sum()<5 or ann.sum()<8:return None
    bg=np.median(a[ann]);noise=1.4826*np.median(abs(a[ann]-bg))
    v=np.maximum(a[core]-bg,0)
    if v.sum()<=0 or v.max()<8*max(noise,1e-10):return None
    dx=xx[core]-x;dy=yy[core]-y
    mx=np.average(dx,weights=v);my=np.average(dy,weights=v)
    sigma=np.sqrt(np.average((dx-mx)**2+(dy-my)**2,weights=v)/2)*pix
    return float(2.355*sigma),float(np.hypot(mx,my)*pix)
def get_psf(i,center,l,lw,h,hw):
    a,b=center.ra.deg,center.dec.deg
    q=f"SELECT TOP 1000 source_id,ra,dec,phot_g_mean_mag,pmra,pmdec FROM gaiadr3.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a},{b},0.02))=1"
    rec,raw=get("https://gea.esac.esa.int/tap-server/tap/sync",dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),f"{i}-gaia.csv")
    out={"query":rec,"controls":[],"status":"HOLD"}
    if raw is None:return out
    try:
        rd=csv.DictReader(io.StringIO(raw.decode("utf-8-sig")));assert {"source_id","ra","dec","phot_g_mean_mag","pmra","pmdec"}<=set(rd.fieldnames or [])
        rows=list(rd);assert len(rows)<1000
        cc=SkyCoord([float(x["ra"]) for x in rows],[float(x["dec"]) for x in rows],unit="deg")
        assert np.all(cc.separation(center).deg<=.0201)
        for j,r in enumerate(rows):
            try:
                if not 14<=float(r["phot_g_mean_mag"])<=19 or np.hypot(float(r["pmra"]),float(r["pmdec"]))>10:continue
                sep=cc.separation(cc[j]).arcsec
                if np.any((sep>0.001)&(sep<12)):continue
                x,y=lw.world_to_pixel(cc[j]);u,v=hw.world_to_pixel(cc[j])
                if not (14<x<114 and 14<y<114 and 26<u<230 and 26<v<230):continue
                p=psf_width(l,x,y,.5);s=psf_width(h,u,v,.25)
                if p and s and max(p[1],s[1])<1.5:out["controls"].append({"gaia_id":r["source_id"],"dss_moment_fwhm_arcsec":p[0],"ps1_moment_fwhm_arcsec":s[0],"centroid_offsets_arcsec":[p[1],s[1]]})
            except (ValueError,TypeError):continue
        if len(out["controls"])>=5:
            out.update(status="EMPIRICAL_COMPACT_PROFILE_DIAGNOSTIC",dss_median=float(np.median([x["dss_moment_fwhm_arcsec"] for x in out["controls"]])),ps1_median=float(np.median([x["ps1_moment_fwhm_arcsec"] for x in out["controls"]])))
    except Exception as e:out["error"]=repr(e)
    return out
def main():
    data={};fields=[]
    for i,(ra,dec) in enumerate(FIELDS):
        c=SkyCoord(ra,dec,unit="deg");f={"field":i,"center":[ra,dec],"status":"HOLD"};fields.append(f)
        try:
            q=dict(hips="CDS/P/DSS2/red",ra=ra,dec=dec,fov=FOV,width=128,height=128,projection="TAN",coordsys="icrs",format="fits")
            r,raw=aladin.fetch("hips_dss",aladin.FITS,q);f["dss"]=r
            if raw is None:raise ValueError("DSS unavailable")
            name=f"{i}-dss.fits";(OUT/name).write_bytes(raw);r["path"]=name
            assert hashlib.sha256(raw).hexdigest()==r["sha256"]
            lo,lw=parse(raw,c,128)
            r2,table=get(PS1+"ps1filenames.py",dict(ra=ra,dec=dec,filters="r",type="stack"),f"{i}-ps1-list.txt");f["ps1_list"]=r2
            if table is None:raise ValueError("PS1 list unavailable")
            t=ascii.read(table.decode());names=[str(x["filename"]) for x in t if str(x["filter"])=="r"]
            # PS1 accepts a file identifier from its own filename service, not an arbitrary URL.
            import re
            if not names:raise ValueError("PS1 r stack missing; columns "+str(t.colnames))
            name=names[0]
            if not re.fullmatch(r"[A-Za-z0-9_./+-]{1,512}",name) or ".." in name.split("/") or not name.lower().endswith((".fits",".fits.fz")):raise ValueError("unexpected PS1 filename "+repr(name))
            f["ps1_filename"]=name
            r3,raw=get(PS1+"fitscut.cgi",dict(ra=ra,dec=dec,size=256,format="fits",red=names[0]),f"{i}-ps1-r.fits");f["ps1"]=r3
            if raw is None:raise ValueError("PS1 image unavailable")
            high,hw=parse(raw,c,256)
            # Reproject actual PS1 to DSS's subpixel grid; no test-image registration optimization.
            y,x=np.indices((256,256));sky=lw.pixel_to_world((x+.5)/2-.5,(y+.5)/2-.5)
            hx,hy=hw.world_to_pixel(sky)
            valid=(hx>=0)&(hx<=255)&(hy>=0)&(hy<=255)
            assert valid.mean()>.95, ("overlap",float(valid.mean()))
            ref=map_coordinates(high,[hy,hx],order=1,mode="nearest")
            # Fixed interior crop excludes overlap edges; same angular field.
            assert valid[8:-8,8:-8].all(), "interior overlap"
            l=norm(lo[4:-4,4:-4]);h=norm(ref[8:-8,8:-8])
            data[i]=(l,h)
            f.update(status="REAL_PAIR_PASS",common_grid_coverage=float(valid.mean()),dss_pixel_arcsec=float(abs(lw.proj_plane_pixel_scales()[0].to_value("arcsec"))),ps1_pixel_arcsec=float(abs(hw.proj_plane_pixel_scales()[0].to_value("arcsec"))),psf=get_psf(i,c,lo,lw,high,hw))
            np.savez_compressed(OUT/f"{i}-pair.npz",dss=l,ps1_reference=h)
        except Exception as e:f["error"]=repr(e)
        print("R61_FIELD "+json.dumps(f),flush=True);time.sleep(2)
    report={"schema":"janus.capsule.r61.v1","run_id":os.environ.get("GITHUB_RUN_ID"),"fields":fields,"real_pairs":len(data),"scientific_status":"HOLD","rows":[],"models":[],"discovery_allowed":False,"limitations":"DSS photographic red vs PS1 CCD r have different response, epoch, noise, depth and resolution. Per-image median/99.5 percentile normalization is morphology-only; test reference normalization used solely for scoring, no absolute flux inference. WCS-only registration, no calibrated PSF inversion. PSF controls are Gaia positional compact-source proxies, not spectroscopically verified. No cross-band generated evidence."}
    if len(data)>=3:
        for i,(low,ref) in data.items():
            train=[(l,h) for j,(l,h) in data.items() if j!=i]
            x=np.concatenate([design(l) for l,h in train]);y=np.concatenate([blocks(h-r5(l)) for l,h in train])
            # Exact per-block mean preservation: learn only within-block detail.
            y-=y.mean(1,keepdims=True)
            m=Ridge(alpha=10,fit_intercept=False).fit(x,y);coef=m.coef_
            d=design(low)@coef.T;d-=d.mean(1,keepdims=True)
            pred=project(r5(low)+unblock(d,low.shape),low)
            mp=OUT/f"holdout-{i}-weights.npz";np.savez_compressed(mp,coef=coef)
            report["models"].append({"field":i,"path":mp.name,"sha256":hashlib.sha256(mp.read_bytes()).hexdigest()})
            for method,p in [("R5",r5(low)),("R61",pred)]:
                report["rows"].append({"field":i,"method":method,"rmse_normalized":float(np.sqrt(np.mean((p-ref)**2))),"rebin_rmse":float(np.sqrt(np.mean((down(p)-low)**2))),"correlation":float(np.corrcoef(p.ravel(),ref.ravel())[0,1]),**peak_stats(ref,p)})
            np.savez_compressed(OUT/f"{i}-reconstruction.npz",reference=ref,r5=r5(low),r61=pred,residual=ref-pred)
        a=[x for x in report["rows"] if x["method"]=="R5"];b=[x for x in report["rows"] if x["method"]=="R61"]
        report["comparison"]={"r5_mean_rmse":float(np.mean([x["rmse_normalized"] for x in a])),"r61_mean_rmse":float(np.mean([x["rmse_normalized"] for x in b])),"r5_unmatched_peaks":sum(x["unmatched_predicted"] for x in a),"r61_unmatched_peaks":sum(x["unmatched_predicted"] for x in b),"reference_peaks":sum(x["reference_peaks"] for x in a),"r5_matched":sum(x["matched"] for x in a),"r61_matched":sum(x["matched"] for x in b),"shadow_gate":"HOLD"}
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("R61_RESULT "+json.dumps({k:v for k,v in report.items() if k!="fields"}))
if __name__=="__main__":main()
