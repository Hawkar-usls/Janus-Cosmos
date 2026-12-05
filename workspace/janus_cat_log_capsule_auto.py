import os, json, hashlib, pathlib, urllib.request as req, urllib.parse as up, xml.etree.ElementTree as ET, time
import numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.optimize import least_squares
from astropy.io import fits, ascii
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from datetime import datetime,timezone
import re
ledger=pathlib.Path('data/cat-log')
eligible=[]
for path in sorted((ledger/'findings').glob('allwise-*.json')):
    item=json.loads(path.read_text())
    if not item.get('designation') or not re.fullmatch(r'J\d{6}\.\d{2}[+-]\d{6}\.\d',item['designation']): continue
    if item.get('capsule',{}).get('auto_exam'): continue
    if item.get('capsule',{}).get('status')=='EMPIRICAL_W1_W3_WITHIN_CONTROL_RANGE': continue
    eligible.append((path,item))
if not eligible:
    print('CAPSULE_AUTO_NO_PENDING_TARGET'); raise SystemExit(0)
finding,item=eligible[0]
tid=item['designation']; ra=float(item['coordinates']['ra_deg']); dec=float(item['coordinates']['dec_deg'])
target=SkyCoord(ra,dec,unit='deg')
p=pathlib.Path('cat-log-capsule-artifacts')/finding.stem
p.mkdir(parents=True,exist_ok=True)
day=datetime.now(timezone.utc).date().isoformat()
run=os.environ.get('GITHUB_RUN_ID','')
if not run.isdecimal(): raise ValueError('requires GitHub run')
receipt_path=ledger/'capsule'/('auto-'+day+'.json')
if receipt_path.exists():
    print('CAPSULE_AUTO_DAILY_REPLAY_SUPPRESSED'); raise SystemExit(0)
provenance=[]
def get(name,base,params):
  url=base+'?'+up.urlencode(params); r={'name':name,'url':url}
  try:
    with req.urlopen(req.Request(url,headers={'User-Agent':'JANUS astronomy research'}),timeout=45) as q:
      data=q.read(30_000_001)
    if len(data)>30_000_000: raise ValueError('size cap')
    (p/name).write_bytes(data); r.update(status='RETRIEVED',sha256=hashlib.sha256(data).hexdigest(),bytes=len(data))
  except Exception as e: r.update(status='HOLD',error=repr(e))
  provenance.append(r); return r['status']=='RETRIEVED'
# Controls are selected using catalog information only, not observed morphology.
irsa='https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query'
ok=get('allwise.tbl',irsa,dict(catalog='allwise_p3as_psd',spatial='Cone',objstr=f'{ra} {dec:+}',radius=1200,radunits='arcsec',outfmt=1,outrows=20000,selcols='designation,ra,dec,nb,na,ext_flg,cc_flags,w1snr,w2snr,w3snr,w4snr,w1mpro,w2mpro,w3mpro,w4mpro'))
sia=get('sia.xml','https://irsa.ipac.caltech.edu/ibe/sia/wise/allwise/p3am_cdd',dict(POS=f'{ra},{dec}',SIZE='0.0002777778',FORMAT='ALL'))
result={'target':tid,'ra':ra,'dec':dec,'bands':[],'provenance':provenance,'scientific_status':'HOLD','independent_epochs':False,'projection_lensing':'NOT_TESTED','dust':'NOT_EXCLUDED'}
if ok and sia:
  tab=ascii.read(str(p/'allwise.tbl'),format='ipac')
  coords=SkyCoord(tab['ra'],tab['dec'],unit='deg'); distances=coords.separation(target).arcsec
  root=ET.parse(p/'sia.xml').getroot()
  for e in root.iter(): e.tag=e.tag.split('}')[-1]
  fields=[e.attrib['name'] for e in root.findall('.//TABLE/FIELD')]
  rows=[dict(zip(fields,[e.text or '' for e in tr.findall('TD')])) for tr in root.findall('.//TABLEDATA/TR')]
  (p/'sia_metadata.json').write_text(json.dumps(rows,indent=2))
  def val(i,k,default=np.nan):
    try: return float(tab[k][i])
    except: return default
  def st(i,k): return str(tab[k][i]).strip()
  tgt=int(np.argmin(distances))
  if distances[tgt]>.1 or st(tgt,'designation')!=tid: raise ValueError('target identity mismatch')
  for band in ['W1','W2','W3','W4']:
    r={'band':band,'status':'HOLD'}; result['bands'].append(r)
    b=band.lower(); nominal={'W1':8.3,'W2':9.1,'W3':9.5,'W4':16.8}[band]
    candidates=[]
    for i in range(len(tab)):
      if not 90<distances[i]<1100: continue
      if val(i,'nb')!=1 or val(i,'na')!=0 or val(i,'ext_flg')!=0 or st(i,'cc_flags')!='0000': continue
      if not (8 if band=='W4' else 12)<=val(i,b+'snr')<=150 or not np.isfinite(val(i,b+'mpro')): continue
      # Reject any neighbor in catalog within 2.5 nominal FWHM.
      sep=coords.separation(coords[i]).arcsec
      if np.any((sep>0.01)&(sep<2.5*nominal)): continue
      candidates.append(i)
    candidates.sort(key=lambda i:(abs(val(i,b+'mpro')-val(tgt,b+'mpro')),distances[i]))
    r['eligible_catalog_controls']=len(candidates)
    choices=[row for row in rows if row.get('sia_bp_id','').upper()==band]
    for row in choices[:1]:
      try:
        c=json.loads(row['cloud_access'])['aws']; uri='s3://'+c['bucket_name']+'/'+c['key']
        r['cloud_uri']=uri
        with fits.open(uri,use_fsspec=True,fsspec_kwargs={'anon':True,'client_kwargs':{'region_name':c['region']},'config_kwargs':{'connect_timeout':10,'read_timeout':30,'retries':{'max_attempts':1}}}) as h:
          w=WCS(h[0].header).celestial; shape=(h[0].header['NAXIS2'],h[0].header['NAXIS1'])
          n=61; yy,xx=np.mgrid[-30:31,-30:31]; rad=np.hypot(xx,yy)
          scale=float(abs(w.proj_plane_pixel_scales()[0].to_value(u.arcsec)))
          core=rad<=1.5*nominal/scale; ann=(rad>=23)&(rad<=29)
          def cut(i):
            x,y=w.world_to_pixel(coords[i]); ix,iy=int(round(float(x))),int(round(float(y)))
            if ix<32 or iy<32 or ix>=shape[1]-32 or iy>=shape[0]-32: raise ValueError('edge')
            raw=np.asarray(h[0].section[iy-32:iy+33,ix-32:ix+33],float)
            stamp=map_coordinates(raw,[yy+32+float(y)-iy,xx+32+float(x)-ix],order=1)
            if not np.isfinite(stamp).all(): raise ValueError('nonfinite')
            B=np.stack([np.ones(ann.sum()),xx[ann],yy[ann]],axis=1)
            bg=np.linalg.lstsq(B,stamp[ann],rcond=None)[0]
            z=stamp-(bg[0]+bg[1]*xx+bg[2]*yy)
            noise=1.4826*np.median(abs(z[ann]-np.median(z[ann])))
            if noise<=0: raise ValueError('bad noise')
            flux=float(z[core].sum())
            if flux<=0: raise ValueError('bad flux')
            return z,noise,flux
          stamps=[]; ids=[]; controls=[]
          for i in candidates[:24]:
            try:
              z,s,f=cut(i)
              stamps.append(z/f); ids.append(st(i,'designation'))
              controls.append({'id':ids[-1],'separation_arcsec':float(distances[i]),'mag':val(i,b+'mpro'),'snr':val(i,b+'snr'),'noise':s,'flux':f})
              if len(stamps)>=12: break
            except Exception: continue
          z,noise,flux=cut(tgt)
          r.update(controls=controls,n_controls=len(stamps),pixel_scale_arcsec=scale,target_mag=val(tgt,b+'mpro'))
          if core.sum()<10 or np.any(core&ann): raise ValueError('invalid aperture')
          if len(stamps)<5: raise ValueError('fewer than 5 usable catalog-selected controls')
          def fit(z,s,template):
            def predict(a):
              amp,dx,dy,width,b0,bx,by=a
              sm=gaussian_filter(template,width) if width>0 else template
              return amp*map_coordinates(sm,[yy+30-dy,xx+30-dx],order=1)+b0+bx*xx+by*yy
            amp=max(z[core].sum(),s)
            bounds=([0,-2,-2,0,-np.inf,-np.inf,-np.inf],[np.inf,2,2,4,np.inf,np.inf,np.inf])
            f=least_squares(lambda a:((z-predict(a))/s)[core],[amp,0,0,.1,0,0,0],bounds=bounds,max_nfev=120)
            resid=(z-predict(f.x))/s
            return {'extra_sigma_arcsec':float(f.x[3]*scale),'rms_sigma':float(np.sqrt(np.mean(resid[core]**2))),'success':bool(f.success)},resid
          stack=np.stack(stamps)
          template=np.median(stack,axis=0)
          template/=template[core].sum()
          loo=[]
          for j in range(len(stack)):
            t=np.median(np.delete(stack,j,axis=0),axis=0); t/=t[core].sum()
            d,_=fit(stack[j]*controls[j]['flux'],controls[j]['noise'],t); loo.append(d)
          d,resid=fit(z,noise,template)
          if not d['success'] or not all(q['success'] for q in loo): raise ValueError('fit nonconvergence')
          width=[q['extra_sigma_arcsec'] for q in loo]
          r.update(status='EMPIRICAL_DIAGNOSTIC_COMPLETE',target_fit=d,control_leave_one_out=loo,control_sigma_median=float(np.median(width)),control_sigma_max=float(max(width)),target_above_all_controls=bool(d['extra_sigma_arcsec']>max(width)),note='small catalog-selected control sample; not spectroscopically confirmed stars; coadd correlation and color dependence not calibrated')
          np.savez_compressed(p/(band+'_profiles.npz'),target=z,template=template,controls=stack,residual=resid)
          fig,ax=plt.subplots(1,3,figsize=(10,3.5))
          for a,img,title in zip(ax,[z,template,resid],['Target','Empirical template','Residual / local MAD']):
            a.imshow(img,origin='lower',cmap='gray',vmin=np.percentile(img,5),vmax=np.percentile(img,99));a.set_title(title)
          fig.savefig(p/(band+'_diagnostic.png'),dpi=150);plt.close(fig)
      except Exception as e: r.update(status='HOLD',error=repr(e))
(p/'summary.json').write_text(json.dumps(result,indent=2))
print('CAPSULE_RESULT '+json.dumps(result))
result.update(schema='janus.cat-log.capsule.auto.v1',run_id=run,utc_day=day,atlas_fwhm_arcsec=[8.3,9.1,9.5,16.8],control_type='catalog-selected compact-source proxies',artificial_origin_claim=False,artifact_name='janus-cat-log',artifact_members=[{'path':str(f),'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in sorted(p.iterdir()) if f.is_file()])
receipt_path.parent.mkdir(exist_ok=True)
receipt_path.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
item.setdefault('capsule',{})['auto_exam']={'receipt':str(receipt_path),'run_id':run,'scientific_status':'HOLD','bands_completed':sum(b['status']=='EMPIRICAL_DIAGNOSTIC_COMPLETE' for b in result['bands'])}
finding.write_text(json.dumps(item,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
print('CAPSULE_AUTO_RESULT '+json.dumps({'target':tid,'bands':[{k:v for k,v in b.items() if k in ('band','status','n_controls','target_fit','control_sigma_max','target_above_all_controls','error','eligible_catalog_controls')} for b in result['bands']]}))
