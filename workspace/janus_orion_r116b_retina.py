import argparse,hashlib,io,json,zipfile,sys,tempfile
from pathlib import Path
import numpy as np
PIN='820d43d0b4e6ace4ad4b1df5853453dbfb24c5c73dd2f6668af0fa1b845910d9'
def collect(archive):
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==PIN
    with zipfile.ZipFile(archive) as z:q=zipfile.ZipFile(io.BytesIO(z.read('km3.zip')))
    assert hashlib.md5(q.fp.getvalue()).hexdigest()=='2f0ca07c01f15413e17a2540db5538a2'
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)
        for name in ['vector.py','readhits.py','cherenkov.py']:(p/name).write_bytes(q.read('uhe-event-v1.0/src/'+name))
        (p/'event.gz').write_bytes(q.read(next(n for n in q.namelist() if n.endswith('allhits.json.gz'))));sys.path.insert(0,td)
        try:
            from readhits import read_zipped_json,merge_multi_hits
            from cherenkov import Cherenkov
            evt=read_zipped_json(p/'event.gz');merge_multi_hits(evt);seen=set();data={}
            for h in sorted(evt.hits,key=lambda h:h.t):
                c=Cherenkov(evt.reconstructed_track,h.pos);key=(h.dom_id,h.channel_id)
                if h.triggered and c.d_closest<=100 and key not in seen:
                    seen.add(key);data.setdefault(int(h.detection_unit),[]).append(h.t-c.time)
            return {k:np.array(v) for k,v in sorted(data.items()) if len(v)>=40}
        finally:sys.path.remove(td)
def splits(data,seed,n=2000):
    rng=np.random.default_rng(seed);out=np.zeros((n,len(data)))
    for j,v in enumerate(data.values()):
        m=len(v)//2
        for i in range(n):
            p=rng.permutation(v);out[i,j]=np.median(p[:m])-np.median(p[m:2*m])
    return out
def main(archive,out):
    data=collect(archive);cal=splits(data,1162040);exam=splits(data,1162041);threshold=float(np.quantile(np.abs(cal).max(1),.99,method='higher'))
    rng=np.random.default_rng(1162042);du=rng.integers(len(data),size=len(exam));sign=rng.choice([-1,1],size=len(exam));idx=np.arange(len(exam));rows=[]
    for delta in (0,2,4,8,16,32):
        d=exam.copy();d[idx,du]+=delta*sign;a=abs(d);det=a.max(1)>threshold
        rows.append(dict(shift_ns=delta,n=len(det),detections=int(det.sum()),correct_localization=int((det&(a.argmax(1)==du)).sum())))
    r=dict(schema='janus.orion.r116b.retina.event.v1',source_sha256=PIN,eligible_du_counts={str(k):len(v) for k,v in data.items()},threshold_ns=threshold,calibration_partitions=len(cal),exam_partitions=len(exam),rows=rows,shared_shift_32ns=dict(detections=rows[0]['detections'],reason='common shift cancels in within-DU median difference'),scope='Resampling one fixed reconstructed event; not physical clock calibration or independent samples; native RETINA not executed',physical_admission=False)
    out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');print(json.dumps(r,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.archive,a.out)
