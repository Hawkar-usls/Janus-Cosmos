"""IceCube DR2 chronological conditional sidereal permutation test."""
import argparse,hashlib,io,json,zipfile,time
from pathlib import Path
import numpy as np
PIN='6a717f98d17d123c0e2b22ca2731c828ebbda3eb97541373e36c20f384ff9cd0'
GRID='ab448b21f7fa70232f3e50bfec9387b4811b20cbece5bb99cc54ed9596d70714'
SEASONS='I II III IV V VI VII VIII IX X XI'.split()
H,W,N=12,24,199

def digest(p):return hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
def collect(src):
 if digest(src)!=PIN:raise ValueError('source SHA')
 groups=[];audit=[]
 with zipfile.ZipFile(src) as z:
  rec={r['name']:r for r in json.loads(z.read('acquisition.json'))['receipts']}
  for s in SEASONS:
   n=next(n for n in z.namelist() if 'events_' in n and n.endswith('_IC86_'+s+'_exp.tab'))
   u=next(n for n in z.namelist() if 'uptime_' in n and n.endswith('_IC86_'+s+'_exp.tab'))
   def load(name):
    raw=z.read(name)
    if hashlib.sha256(raw).hexdigest()!=rec[name]['sha256']:raise ValueError('member SHA')
    return np.loadtxt(io.BytesIO(raw))
   a=load(n);v=load(u);v=v[np.argsort(v[:,0])]
   if a.shape[1]!=10 or not np.isfinite(a).all():raise ValueError('event columns')
   if len(np.unique(a[:,:3].astype(np.int64),axis=0))!=len(a):raise ValueError('duplicate keys')
   if not np.all(v[:,1]>v[:,0]) or not np.all(v[1:,0]>=v[:-1,1]):raise ValueError('uptime intervals')
   mj,e,ra,dec=a[:,3],a[:,4],a[:,6],a[:,7]
   if not np.all((ra>=0)&(ra<360)&(dec>=-90)&(dec<=90)):raise ValueError('coordinates')
   j=np.searchsorted(v[:,0],mj,side='right')-1;ok=(j>=0)&(mj<=v[np.maximum(j,0),1]+1e-8)
   mj,e,ra,dec=mj[ok],e[ok],ra[ok],dec[ok]
   phase=np.mod(280.46061837+360.98564736629*(mj-51544.5),360.)
   local=np.mod(ra-phase,360.);db=np.clip(((np.sin(np.radians(dec))+1)*H/2).astype(int),0,H-1)
   _,lab=np.unique(np.stack([np.floor((mj-mj.min())/30),np.floor(e)],axis=1),axis=0,return_inverse=True)
   groups.append((ra,db,local,phase,[np.flatnonzero(lab==k) for k in range(lab.max()+1)]))
   audit.append(dict(season=s,source=n,sha256=rec[n]['sha256'],uptime=u,uptime_sha256=rec[u]['sha256'],rows=len(a),accepted=len(mj),outside_uptime=int((~ok).sum()),mjd_min=float(mj.min()),mjd_max=float(mj.max()),livetime_days=float(np.sum(v[:,1]-v[:,0]))))
 return groups,audit

def scan(groups,rng):
 obs=np.zeros(H*W,dtype=np.int64);null=np.zeros((N,H*W),dtype=np.int64)
 for ra,db,local,phase,sets in groups:
  obs+=np.bincount(db*W+np.floor(ra/360*W).astype(int),minlength=H*W)
  for k in range(N):
   swap=phase.copy()
   for s in sets:swap[s]=rng.permutation(phase[s])
   null[k]+=np.bincount(db*W+np.floor(np.mod(local+swap,360.)/360*W).astype(int),minlength=H*W)
 stack=np.vstack([obs,null]);mu=stack.mean(axis=0);sd=stack.std(axis=0,ddof=1);good=(mu>=25)&(sd>0)
 z=np.zeros_like(stack,dtype=float);z[:,good]=(stack[:,good]-mu[good])/sd[good]
 mx=np.max(abs(z[:,good]),axis=1)
 return obs,mu,good,z,float(np.mean(mx>=mx[0]))

def describe(a):
 o,m,g,z,p=a
 return dict(observed=o.reshape(H,W).tolist(),expected=m.reshape(H,W).tolist(),z=z[0].reshape(H,W).tolist(),eligible=g.reshape(H,W).tolist(),total=int(o.sum()),global_p=p,max_abs_z=float(np.max(abs(z[0,g]))),eligible_cells=int(g.sum()))
def bounds(i):
 y,x=divmod(i,W);return dict(cell=i,ra_deg=[x*360/W,(x+1)*360/W],dec_deg=[float(np.degrees(np.arcsin(2*y/H-1))),float(np.degrees(np.arcsin(2*(y+1)/H-1)))])
def cross(grids,late,candidates):
 if digest(grids)!=GRID:raise ValueError('grid SHA')
 with zipfile.ZipFile(grids) as z:
  f=np.load(io.BytesIO(z.read('fields.npz')),allow_pickle=False);out=[]
  for n in ['Auger:summary/dataSummarySD750.csv','Auger:summary/dataSummaryInclined.csv','Auger:summary/dataSummarySD1500.csv','Fermi_LAT_DR4','chime2.csv']:
   a=f[n].reshape(H,2,W,2).sum(axis=(1,3));mu=a.mean(axis=1,keepdims=True);zz=np.divide(a-mu,np.sqrt(mu),out=np.zeros_like(a),where=mu>0)
   valid=(mu[:,0]>=5)[:,None]&late[2].reshape(H,W)
   x=late[3][0].reshape(H,W)[valid];scores=[float(np.dot(x,np.roll(zz,k,axis=1)[valid])) for k in range(W)]
   out.append(dict(name=n,eligible_cells=int(valid.sum()),alignment=scores[0],cyclic_shift_p=float(np.mean(np.abs(scores)>=abs(scores[0]))),candidate_cells=[dict(cell=c['cell'],count=float(a.flat[c['cell']]),band_mean=float(mu[c['cell']//W,0])) for c in candidates]))
 return out

def main(src,grids):
 t=time.perf_counter();groups,audit=collect(src);rng=np.random.default_rng(20261130)
 print('input audit',sum(a['accepted'] for a in audit),flush=True)
 early=scan(groups[:5],rng);late=scan(groups[5:],rng)
 ids=np.flatnonzero(early[2]&late[2]);candidates=[]
 for sign in (1,-1):
  i=int(ids[np.argmax(sign*early[3][0,ids])]);z=late[3][:,i]*sign;p=float(np.mean(z>=z[0]))
  candidates.append(dict(**bounds(i),sign=sign,discovery_z=float(early[3][0,i]),holdout_z=float(late[3][0,i]),holdout_p_one_sided=p,holdout_pass=p<=.025,discovery_count=int(early[0][i]),discovery_expected=float(early[1][i]),holdout_count=int(late[0][i]),holdout_expected=float(late[1][i])))
 return dict(schema='janus.orion.r18.residual.v1',source_sha256=PIN,grid_sha256=GRID,design=dict(grid=[H,W],permutations=N,seed=20261130,early=SEASONS[:5],late=SEASONS[5:],strata='season/30-day/reconstructed muon log-energy integer bin',alpha_holdout_per_candidate=.025,global_statistic='max absolute exchangeably studentized residual, mean >=25'),audit=audit,discovery=describe(early),holdout=describe(late),candidates=candidates,cross_catalog=cross(grids,late,candidates),runtime_s=time.perf_counter()-t,scope='Conditional sidereal time scrambling; not absolute exposure/flux correction. Same detector chronological holdout; cross-catalog comparison exploratory with 24 cyclic shifts.',physical_admission=False)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--grids',required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=main(a.source,a.grids);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in r.items() if k not in ('audit','discovery','holdout')}));print({k:{n:v for n,v in r[k].items() if n in ('total','global_p','max_abs_z','eligible_cells')} for k in ('discovery','holdout')})
