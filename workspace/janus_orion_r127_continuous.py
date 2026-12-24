"""R1.27 frozen causal scan. Relative phase only; no calibrated absolute anchor."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
from janus_orion_r126_absolute import PIN,load,sha,stats

def scores(x):
    c=np.r_[0.,np.cumsum(x)]
    m=(c[32:]-c[:-32])/32
    q=(c[8:]-c[:-8])/8
    return {'adjacent':m[64:]-m[32:-32], 'detrended':m[64:]-2*m[32:-32]+m[:-64], 'short_floor':(q[16:]-2*q[8:-8]+q[:-16])[72:]}
def scan(x):
    return {k:np.r_[np.zeros(95),v] for k,v in scores(x).items()}
def main(archive,out):
    assert hashlib.file_digest(archive.open('rb'),'sha256').hexdigest()==PIN
    X={}
    with zipfile.ZipFile(archive) as z:
        rows=next(a for a in json.loads(z.read('result.json'))['rows'] if a['id']=='9bssd95tn2')['files']
        assert len(rows)==8
        for i,r in enumerate(rows,1):
            b=z.read(r['path']);assert sha(b)==r['sha256'] and r['publisher_hash_matched'] and len(b)==r['bytes']
            if i in [4,5]:X[i]=load(b,allow_last_missing=i==5)
    X[4]=X[4][:len(X[5])]
    rng=np.random.default_rng(1272026); result={}
    for k,x in X.items():
        cal=x[:43200].reshape(-1,600); test=x[43200:43200+42600].reshape(-1,600)
        loc=rng.integers(128,451,len(test)); res={}
        for method in scores(cal[0]):
            mx=np.array([max(abs(scan(v)[method])) for v in cal]);threshold=float(np.quantile(mx,.95,method='higher'))
            if method=='short_floor':threshold=max(.125,threshold)
            null=np.array([abs(scan(v)[method])>threshold for v in test]); row={'threshold_ns':threshold,'null_blocks_flagged':int(null.any(1).sum()),'calibration_blocks':len(cal),'test_blocks':len(test),'null_samples_flagged':int(null.sum()),'step':{},'drift':{}}
            for amp in [1,2,4]:
                latency=[]; preexisting=0; clean_detected=0; clean_total=0; ramp=0; sinus=0
                for j,(v,t) in enumerate(zip(test,loc)):
                    for sign in [-1,1]:
                        y=v.copy();y[t:]+=sign*amp
                        hit=np.flatnonzero(abs(scan(y)[method][t:t+64])>threshold)
                        existed=bool(null[j,t:t+64].any());preexisting+=existed;clean_total+=not existed
                        if len(hit):latency.append(int(hit[0]));clean_detected+=not existed
                        ramp+=bool((abs(scan(v+sign*amp*np.linspace(0,1,600))[method])>threshold).any())
                        sinus+=bool((abs(scan(v+sign*amp*np.sin(2*np.pi*np.arange(600)/600))[method])>threshold).any())
                row['step'][str(amp)]={'cases':2*len(test),'detected':len(latency),'preexisting_interval_flags':preexisting,'clean_cases':clean_total,'clean_detected':clean_detected,'latency_median_samples':float(np.median(latency)) if latency else None,'latency_p95_samples':float(np.quantile(latency,.95)) if latency else None,'latency_max_samples':max(latency,default=None)}
                row['drift'][str(amp)]={'cases_each':2*len(test),'ramp_flagged':ramp,'sinusoidal_flagged':sinus}
            row['gate']=row['null_blocks_flagged']/len(test)<=.05 and all(v['detected']/v['cases']>=.9 for v in row['step'].values());res[method]=row
        result[str(k)]={'methods':res,'injection_indices':loc.tolist(),'r126_replay':stats(x)}
    B=np.array([[-1.,1,0],[0,-1,1]])
    # Unknown external reference bias adds a fourth variable; rank remains deficient.
    C=np.column_stack([np.vstack([B,[1,0,0]]),[0,0,1]])
    report={'schema':'janus.orion.r127.continuous.v1','source_sha256':PIN,'links':result,'anchor_rank':{'relative':int(np.linalg.matrix_rank(B)),'ideal':int(np.linalg.matrix_rank(np.vstack([B,[1,0,0]]))),'unknown_reference_bias':int(np.linalg.matrix_rank(C)),'unknown_reference_parameters':4},'scope':'continuous within isolated 600-sample blocks, synthetic injections on real relative phases; conditional units, not certified physical false alarm rate; no external anchor','physical_admission':False,'autodidact_training':False}
    out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v['methods'] for k,v in result.items()},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.archive,a.out)
