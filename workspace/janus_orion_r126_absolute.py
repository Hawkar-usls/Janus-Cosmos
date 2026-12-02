"""R1.26: relative phase jump detection; no measured absolute anchor."""
import argparse, hashlib, io, json, zipfile, xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
PIN='2ba5595439ff21279064729d192b1964e858c8f7422bc5b0b4ed83fd3e3ff86a'
SCALE=100/360
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
def sha(b):return hashlib.sha256(b).hexdigest()
def load(b,allow_last_missing=False):
    with zipfile.ZipFile(io.BytesIO(b)) as w:
        root=ET.fromstring(w.read('xl/worksheets/sheet1.xml'))
        if allow_last_missing:
            shared=ET.fromstring(w.read('xl/sharedStrings.xml'))
            assert [x.text for x in shared.findall('s:si/s:t',NS)]==['--']
    v=[]
    for i,r in enumerate(root.findall('s:sheetData/s:row',NS),1):
        c=r.findall('s:c',NS)
        if allow_last_missing and i==86400:
            assert len(c)==1 and c[0].attrib['r']=='B86400' and c[0].attrib['t']=='s' and c[0].find('s:v',NS).text=='0'
            continue
        assert len(c)==2 and [x.attrib['r'] for x in c]==[f'A{i}',f'B{i}']
        assert all(x.find('s:f',NS) is None for x in c)
        a,b=(float(x.find('s:v',NS).text) for x in c)
        assert a==i
        v.append(b)
    x=np.array(v);assert x.shape==(86400-int(allow_last_missing),) and np.isfinite(x).all()
    return x*SCALE

def corr(x,k):return float(np.corrcoef(x[:-k],x[k:])[0,1])
def blocks(x):
    a=x[:len(x)//128*128].reshape(-1,128)
    return a[:,64:].mean(1)-a[:,:64].mean(1)
def stats(x):
    cal,te=x[:43200],x[43200:];u,v=blocks(cal),blocks(te)
    t={'iid':float(2.575829*cal.std(ddof=1)*np.sqrt(2/64)), 'empirical':float(np.quantile(np.abs(u),.99,method='higher'))}
    out={}
    for name,threshold in t.items():
        out[name]={'threshold_ns':threshold,'null_flagged':int((abs(v)>threshold).sum()),'test_blocks':len(v),'injections':{str(s):int(sum(np.sum(abs(v+d)>threshold) for d in [-s,s])) for s in [1,2,4]},'injection_cases_per_magnitude':2*len(v)}
    return {'rows':len(x),'mean_ns':float(x.mean()),'raw_std_ns':float(x.std(ddof=1)),'calibration_std_ns':float(cal.std(ddof=1)),'test_std_ns':float(te.std(ddof=1)),'calibration_lag1':corr(cal,1),'calibration_lag64':corr(cal,64),'calibration_delta_std_ns':float(u.std(ddof=1)),'test_delta_std_ns':float(v.std(ddof=1)),'calibration_delta_over_iid':float(u.std(ddof=1)/(cal.std(ddof=1)*np.sqrt(2/64))),'max_abs_test_delta_ns':float(abs(v).max()),'methods':out}
def main(archive,out):
    assert hashlib.file_digest(archive.open('rb'),'sha256').hexdigest()==PIN
    with zipfile.ZipFile(archive) as z:
        m=json.loads(z.read('result.json'));rows=[a for a in m['rows'] if a['id']=='9bssd95tn2'][0]['files'];assert len(rows)==8
        X={};verified=[]
        for i,r in enumerate(rows,1):
            b=z.read(r['path']);assert sha(b)==r['sha256'] and r['publisher_hash_matched'] and len(b)==r['bytes'];verified.append(r['sha256'])
            if i in [4,5]:X[i]=load(b,allow_last_missing=i==5)
    X[4]=X[4][:len(X[5])]
    B=np.array([[-1.,1,0],[0,-1,1]])
    A=np.vstack([B,[1.,0,0]])
    x=np.array([1.2,-.3,2.5]);common={str(s):float(np.max(np.abs(B@(x+s)-B@x))) for s in [1,2,4]}
    report={'schema':'janus.orion.r126.absolute-time.v1','source_sha256':PIN,'verified_files':verified,'phase_conversion_ns_per_degree':SCALE,'unit_basis':'article 10 MHz and phase degrees; sheets headerless, no independently authenticated column metadata','pair_alignment':'article says simultaneously recorded; row-index alignment assumed, no UTC timestamps','links':{str(k):stats(v) for k,v in X.items()},'paired_correlation_cal':float(np.corrcoef(X[4][:43200],X[5][:43200])[0,1]),'paired_correlation_test':float(np.corrcoef(X[4][43200:],X[5][43200:])[0,1]),'paired_block_delta_correlation_cal':float(np.corrcoef(blocks(X[4][:43200]),blocks(X[5][:43200]))[0,1]),'paired_block_delta_correlation_test':float(np.corrcoef(blocks(X[4][43200:]),blocks(X[5][43200:]))[0,1]),'common_shift_model':{'rank_relative':int(np.linalg.matrix_rank(B)),'rank_ideal_anchor':int(np.linalg.matrix_rank(A)),'max_relative_change_ns':common,'anchor_measured':False},'physical_admission':False,'autodidact_training':False,'scope':'held-out synthetic midpoint steps in real phase data, not labeled hardware relock, no calibrated FAR; 64 samples pre/post, not continuous change-point search'}
    for v in report['links'].values():
        for m in v['methods'].values():m['gate']=m['null_flagged']/m['test_blocks']<=.05 and min(m['injections'].values())/m['injection_cases_per_magnitude']>=.9
    out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.archive,a.out)
