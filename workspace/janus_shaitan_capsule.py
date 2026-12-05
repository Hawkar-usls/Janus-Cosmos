"""SHAiTan-inspired identity and geometry gate; astronomy only."""
import json, pathlib, hashlib
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.ndimage import maximum_filter
def assign(a,b,limit=3,ambiguity=.25):
    a,b=np.asarray(a,float).reshape(-1,2),np.asarray(b,float).reshape(-1,2)
    if not len(a) or not len(b): return []
    d=np.linalg.norm(a[:,None]-b[None,:],axis=2)
    ii,jj=linear_sum_assignment(d)
    out=[]
    for i,j in zip(ii,jj):
        alternatives=np.r_[np.delete(d[i,:],j),np.delete(d[:,j],i)]
        if d[i,j]<=limit and (not len(alternatives) or alternatives.min()-d[i,j]>ambiguity):
            out.append([int(i),int(j),float(d[i,j])])
    return out
assert len(assign([[0,0],[8,0]],[[1,0],[9,0]]))==2
assert len(assign([[0,0],[8,0]],[[1,0]]))==1
assert len(assign([[0,0]],[[1,0],[-1,0]]))==0
assert not assign([[0,0]],[[9,0]])
assert not assign([],[[0,0]])
print("SHAITAN_IDENTITY_FIXTURES 5/5 PASS")
def landmarks(a):
    z=np.asarray(a,float)
    mask=np.isfinite(z)
    if not mask.all(): raise ValueError("nonfinite residual")
    # The input is already residual/local MAD, not independent pixel significance.
    y,x=np.indices(z.shape); center=(np.array(z.shape)-1)/2
    peak=(z==maximum_filter(z,5))&(z>=4)&(np.hypot(y-center[0],x-center[1])<=12)
    coords=np.column_stack(np.where(peak))
    coords=sorted(coords.tolist(),key=lambda v:-z[tuple(v)])[:20]
    return [[float(v[1]),float(v[0])] for v in coords]
result={"schema":"janus.shaitan-capsule.geometry.v1","method_source":"https://github.com/Hawkar-usls/Fast-CAT-SHAiTan/blob/3c98b6c14fdde6db6b22e8dd195e814ff16bd72a/docs/JANUS_CAT_LOG_BRIDGE.md","synthetic_tests":5,"targets":[],"claim":"Cross-band comparison is not a temporal trajectory; no native feline model used; no physical or artificial shape admitted."}
for folder in sorted(pathlib.Path("/tmp/psf").glob("*")):
    row={"target":folder.name,"bands":[],"cross_band":[]}
    for p in sorted(folder.glob("W*_profiles.npz")):
        with np.load(p,allow_pickle=False) as f:
            if "residual" not in f: raise ValueError("missing residual")
            points=landmarks(f["residual"])
        row["bands"].append({"band":p.name[:2],"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"residual_peaks_pixels":points})
    for a,b in zip(row["bands"],row["bands"][1:]):
        row["cross_band"].append({"bands":[a["band"],b["band"]],"matches":assign(a["residual_peaks_pixels"],b["residual_peaks_pixels"])})
    result["targets"].append(row)
assert len(result["targets"])==2 and all(len(r["bands"])==3 for r in result["targets"])
p=pathlib.Path("data/cat-log/capsule/shaitan_geometry_exam.json");p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(result,indent=2)+"\n")
print("GEOMETRY_RECEIPT "+json.dumps(result))
