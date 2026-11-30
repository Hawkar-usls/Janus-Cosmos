import argparse,hashlib,io,json,zipfile,gzip,sys,tempfile,importlib
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
PIN='820d43d0b4e6ace4ad4b1df5853453dbfb24c5c73dd2f6668af0fa1b845910d9'
def txs(z):
    q=zipfile.ZipFile(io.BytesIO(z.read('txs.zip')))
    a=np.loadtxt(io.BytesIO(q.read(next(n for n in q.namelist() if n.endswith('events_IC86b.txt')))),skiprows=1)
    t,r,d,s,e=a.T; r,d=np.radians(r),np.radians(d);R,D=np.radians([77.3582,5.69315]);sep=np.degrees(np.arccos(np.clip(np.sin(d)*np.sin(D)+np.cos(d)*np.cos(D)*np.cos(r-R),-1,1)))
    assert np.isfinite(a).all() and np.all(s>0) and len(np.unique(a,axis=0))==len(a)
    w=np.log1p(9*np.exp(-.5*(sep/s)**2)/s**2);weights=np.stack([(sep<=1)&(s<=1),w,w*rankdata(e)/(len(e)+1)],axis=1)
    mask=(t>=56949)&(t<57059);n=int(mask.sum());rng=np.random.default_rng(1162026)
    stack=np.empty((20000,3));stack[0]=weights[mask].sum(0)
    for k in range(1,len(stack)):stack[k]=weights[rng.choice(len(t),n,replace=False)].sum(0)
    mu=stack.mean(0);sd=stack.std(0,ddof=1);zz=(stack-mu)/sd;mx=zz.max(1)
    return dict(rows=len(t),window_rows=n,stats=['hard','PSF','PSF_energy_rank'],observed=stack[0].tolist(),expected=mu.tolist(),local_p=np.mean(stack>=stack[0],axis=0).tolist(),global_p=float(np.mean(mx>=mx[0])),permutations=19999,scope='retrospective fixed-window conditional permutation; not collaboration likelihood')
def km3(z):
    q=zipfile.ZipFile(io.BytesIO(z.read('km3.zip')));assert hashlib.md5(z.read('km3.zip')).hexdigest()=='2f0ca07c01f15413e17a2540db5538a2'
    raw=q.read(next(n for n in q.namelist() if n.endswith('allhits.json.gz')));j=json.loads(gzip.decompress(raw))
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)
        for name in ['vector.py','readhits.py','cherenkov.py']:(p/name).write_bytes(q.read('uhe-event-v1.0/src/'+name))
        (p/'event.gz').write_bytes(raw);sys.path.insert(0,td)
        try:
            from readhits import read_zipped_json,merge_multi_hits
            from cherenkov import Cherenkov
            evt=read_zipped_json(p/'event.gz');merge_multi_hits(evt);tr=evt.reconstructed_track
            rows=[]
            for h in sorted(evt.hits,key=lambda h:h.t):
                c=Cherenkov(tr,h.pos);rows.append((h.dom_id,h.channel_id,h.detection_unit,h.triggered,h.t,c.d_closest,h.t-c.time))
            a=np.asarray(rows,float)
            # Reproduce the archived notebook histogram algorithm, on the native merge ordering.
            hist=[]
            for lo,hi in [(0,100),(100,150),(150,1000)]:
                counts=np.zeros(70,int);seen=set();bins=np.linspace(-20,120,71)
                for h in evt.hits:
                    c=Cherenkov(tr,h.pos);res=h.t-c.time;key=(h.dom_id,h.channel_id)
                    if not lo<=c.d_closest<hi or res<bins[0] or key in seen:continue
                    seen.add(key);idx=np.digitize(res,bins)-1
                    if 0<=idx<70:counts[idx]+=1
                hist.append(counts.tolist())
        finally:
            sys.path.remove(td)
    # Vectorized independent formula applied to original hits (not merged), compare against scalar reference equations.
    hits=j['hits'];track=j['reconstructed_track'];v=np.array([[h['pos_'+k] for k in 'xyz'] for h in hits])-np.array([track['pos_'+k] for k in 'xyz']);u=np.array([track['dir_'+k] for k in 'xyz']);l=v@u;dist=np.sqrt(np.maximum(np.sum(v*v,axis=1)-l*l,0));theta=np.arccos(1/1.3499);c=.299792458;pred=track['t']+5+(l-dist/np.tan(theta))/c+dist/np.sin(theta)/(c/(1.3499+.0298));res=np.array([h['t'] for h in hits])-pred
    # compare native scalar results for earliest raw hits per PMT; merged hits retain original first time
    lookup={(h['dom_id'],h['channel_id'],h['t']):r for h,r in zip(hits,res)};delta=[abs(x[-1]-lookup[(int(x[0]),int(x[1]),x[4])]) for x in a]
    assert max(delta)<1e-7
    seen=set();selected=[]
    for row in a:
        key=tuple(row[:2])
        if row[3] and row[5]<=100 and key not in seen:seen.add(key);selected.append(row)
    b=np.asarray(selected);du=[]
    for k in sorted(set(b[:,2])):
        x=b[b[:,2]==k];p=x[x[:,1]%2==0,-1];q=x[x[:,1]%2==1,-1]
        if min(len(p),len(q))>=20:du.append(dict(du=int(k),counts=[len(p),len(q)],medians=[float(np.median(p)),float(np.median(q))],difference=float(np.median(p)-np.median(q))))
    return dict(raw_hits=len(hits),triggered_raw_hits=sum(h['triggered'] for h in hits),merged_hits=len(a),detector_units=len(set(h['detection_unit'] for h in hits)),vector_scalar_max_difference_ns=max(delta),histogram_edges_ns=np.linspace(-20,120,71).tolist(),histogram_counts=hist,histogram_totals=[sum(x) for x in hist],selected_pmts=len(b),du_parity=du,scope='Native publication Cherenkov calculation on fitted track; parity descriptive same detector not independent clocks or muon speed')
def timing():
    rng=np.random.default_rng(1162027);n=20000;rows=[]
    for name in ['null','one_sensor_step','all_sensor_step','drift','reference_A_bias','both_reference_families_shared_bias','missing_B','signal_2','signal_4','signal_6']:
        off=np.zeros((n,3));sig=0;pre=off.copy();post=off.copy();a_bias=0;b_bias=0
        if name=='one_sensor_step':off[:,0]=8;pre=off.copy();post=off.copy()
        if name=='all_sensor_step':off[:]=8;pre=off.copy();post=off.copy()
        if name=='drift':off[:]=4;post[:]=8
        if name=='reference_A_bias':a_bias=-8
        if name=='both_reference_families_shared_bias':a_bias=b_bias=-8
        if name.startswith('signal_'):sig=int(name.split('_')[1])
        y=sig+off+rng.normal(size=(n,3));A=np.stack([pre,post],axis=2)+a_bias+rng.normal(size=(n,3,2));B=np.stack([pre,post],axis=2)+b_bias+rng.normal(size=(n,3,2))
        if name=='missing_B':B[:]=np.nan
        valid=np.isfinite(B).all(axis=(1,2));refdiff=np.max(abs(A.mean(2)-B.mean(2)),axis=1);drift=np.max(abs(np.concatenate([A[:,:,1:2]-A[:,:,0:1],B[:,:,1:2]-B[:,:,0:1]],axis=2)),axis=(1,2));corr=y-(A.sum(2)+B.sum(2))/4
        scatter=np.max(abs(corr[:,:,None]-corr[:,None,:]),axis=(1,2));gate=valid&(refdiff<=4)&(drift<=4*np.sqrt(2))&(scatter<=4*np.sqrt(2.5));naive=y.mean(1)>3.5/np.sqrt(3);hit=gate&(corr.mean(1)>3.5*np.sqrt(1.25/3))
        rows.append(dict(case=name,n=n,naive=int(naive.sum()),accepted=int(hit.sum()),veto=int((~gate).sum())))
    return rows
def main(archive,out):
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==PIN
    with zipfile.ZipFile(archive) as z:r=dict(schema='janus.orion.r116.calibrated.v1',source_sha256=PIN,txs=txs(z),km3=km3(z),timing=timing(),physical_admission=False,native_retina_executed=False,native_tachyon_executed=False)
    out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');print(json.dumps({**r,'km3':{k:v for k,v in r['km3'].items() if k not in ('histogram_counts','histogram_edges_ns','du_parity')}},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.archive,a.out)
