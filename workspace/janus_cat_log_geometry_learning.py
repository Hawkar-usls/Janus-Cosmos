"""SHAiTan/CAPSULE geometry learning on actual PSF stamps with injected forms.
Split by sky target, not by generated image. No claim of real artificial samples.
"""
import json,pathlib,hashlib
import numpy as np
from scipy.ndimage import gaussian_filter,rotate,shift
from scipy.signal import fftconvolve
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import confusion_matrix,balanced_accuracy_score
import joblib
rng=np.random.default_rng(67)
root=pathlib.Path("/tmp/geometry")
def features(z):
    n=z.shape[0];y,x=np.indices(z.shape);c=(n-1)/2
    radius=np.hypot(x-c,y-c);use=radius<=min(12,c-4)
    bg=z[radius>c*.75];mad=max(1e-9,1.4826*np.median(abs(bg-np.median(bg))))
    z=(z-np.median(bg))/mad
    w=np.maximum(z,0)*use; norm=max(w.sum(),1e-9)
    r2=(w*radius**2).sum()/norm
    dx=(w*(x-c)).sum()/norm;dy=(w*(y-c)).sum()/norm
    mxx=(w*(x-c-dx)**2).sum()/norm;myy=(w*(y-c-dy)**2).sum()/norm;mxy=(w*(x-c-dx)*(y-c-dy)).sum()/norm
    ell=np.hypot(mxx-myy,2*mxy)/max(mxx+myy,1e-9)
    lap=z-gaussian_filter(z,1)
    return [r2,ell,float(np.max(z[use])),float(np.mean(z[use]>3)),float(np.std(lap[use])),float(w[radius<3].sum()/norm),float(w[(radius>=6)&use].sum()/norm),float(np.hypot(dx,dy))]
def shape(n,label):
    a=np.zeros((n,n));c=n//2
    if label==0: a[c,c]=1
    elif label==1:
        for dx,dy in [(-3,0),(3,0)]:a[c+dy,c+dx]=.5
    elif label==2:
        a[c-3:c+4,c-3:c+4]=1;a=gaussian_filter(a,2)
    elif label==3:
        for d in range(-5,6):
            for j in [-5,5]:a[c+d,c+j]=a[c+j,c+d]=1
    else:
        for dx in [-5,0,5]:
            for dy in [-4,4]:a[c+dy,c+dx]=1
    a=rotate(a,float(rng.uniform(0,360)),reshape=False,order=1)
    return np.maximum(a,0)/max(a.clip(0).sum(),1e-9)
def read_group(folder):
    xs=[];ys=[];real=[];provenance=[]
    for p in sorted(folder.rglob("W*_profiles.npz")):
        with np.load(p,allow_pickle=False) as f:
            template=f["template"].astype(float); controls=f["controls"].astype(float); target=f["target"].astype(float)
        n=template.shape[0]
        if template.shape!=(n,n) or n<33 or len(controls)<5:continue
        psf=np.maximum(template,0);psf/=psf.sum()
        y,x=np.indices(psf.shape);r=np.hypot(y-(n-1)/2,x-(n-1)/2)
        for k,control in enumerate(controls):
            # Blank-like noise proxy from same image residual; do not use target for fitting.
            residual=control-template
            noise=max(np.std(residual[r>n*.3]),1e-7)
            for label in range(5):
                for j in range(6):
                    signal=fftconvolve(shape(n,label),psf,mode="same")
                    signal=shift(signal,rng.uniform(-.7,.7,2),order=1)
                    im=residual*np.where(r>n*.2,1,.5)+signal*(rng.uniform(12,80)*noise/max(signal.max(),1e-9))
                    xs.append(features(im));ys.append(label)
            real.append(features(control))
        provenance.append({"path":str(p),"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"controls":len(controls)})
    return np.array(xs),np.array(ys),np.array(real),provenance
a,b,ar,ap=read_group(root/"train")
c,d,cr,cp=read_group(root/"test")
assert len(a)>0 and len(c)>0 and len(ar)>0 and len(cr)>0
m=RandomForestClassifier(n_estimators=180,max_depth=12,random_state=67,n_jobs=2,class_weight="balanced").fit(a,b)
pred=m.predict(c); base=m.predict(cr)
report={"schema":"janus.capsule.geometry.learning.v1","train_synthetic":len(a),"test_synthetic":len(c),"train_sky_group":"J203455","heldout_sky_group":"J203635","classes":["point","binary","diffuse","rectangle_injection","lattice_injection"],"balanced_accuracy":float(balanced_accuracy_score(d,pred)),"confusion":confusion_matrix(d,pred,labels=list(range(5))).tolist(),"heldout_real_controls":len(cr),"heldout_real_controls_flagged_structured":int(np.sum(base>=3)),"train_sources":ap,"test_sources":cp,"limitations":"Injected geometries on real residual background proxies, not independent observations of artificial structures. Real controls are catalog-selected compact proxies, not known class labels. No production promotion."}
p=pathlib.Path("mass67-models");p.mkdir(exist_ok=True);joblib.dump(m,p/"geometry_injection.joblib")
report["model_sha256"]=hashlib.sha256((p/"geometry_injection.joblib").read_bytes()).hexdigest()
q=pathlib.Path("data/cat-log/mass/batch67-20261206/geometry-learning.json");q.parent.mkdir(parents=True,exist_ok=True);q.write_text(json.dumps(report,indent=2)+"\n")
print("GEOMETRY_LEARNING "+json.dumps({k:v for k,v in report.items() if k not in ("train_sources","test_sources")}))
