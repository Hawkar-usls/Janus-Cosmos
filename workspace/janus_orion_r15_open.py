"""ORION R1.5 real-data search adapter. Evaluation truth is a frozen data grid,
not a calibrated physical field. All methods access the same sampled cells."""
import argparse,csv,hashlib,io,json,math,re,time,zipfile
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from scipy.signal import spectrogram
from astropy.io import fits
import h5py
from janus_orion_physarum_donor import TeroNetwork,JonesSwarm
POLICIES=("UNIFORM","LOCAL","DIVERSITY","PHYSARUM","PHYSARIUS","FUSION")
BUDGETS=(60,120,240,480)
H,W=24,48
def skymap(ra,dec):
    ra=np.asarray(ra,float);dec=np.asarray(dec,float)
    good=np.isfinite(ra)&np.isfinite(dec)&(ra>=0)&(ra<360)&(dec>=-90)&(dec<=90)
    hist=np.histogram2d(np.sin(np.radians(dec[good])),ra[good],bins=(H,W),range=((-1,1),(0,360)))[0]
    return hist,int(good.sum()),int(len(ra)-good.sum())
def read_csv(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        r=csv.DictReader(f);return list(r),r.fieldnames
def coord_rows(rows,ra,dec):
    a=[];b=[]
    for row in rows:
        try:x,y=float(row[ra]),float(row[dec])
        except (TypeError,ValueError):x=y=float("nan")
        a.append(x);b.append(y)
    return skymap(a,b)
def collect(pinned,raw):
    fields=[];audit=[]
    def add(name,field,n,excluded,kind,provenance):
        x=np.asarray(field,float)
        if x.ndim!=2 or not np.isfinite(x).any():raise ValueError("empty 2D field")
        fields.append((name,x,kind));audit.append(dict(name=name,status="PARSED_FIELD",rows=n,excluded=excluded,shape=list(x.shape),kind=kind,provenance=provenance))
    def attempt(name,fn):
        try:fn()
        except Exception as e:audit.append(dict(name=name,status="BLOCKED_OR_UNSUPPORTED",error=f"{type(e).__name__}: {e}"))
    def summary():
        p=pinned/"summary.zip";pin="0499fb34d4d2bd968b1704ebc4cccace361b4841482994d2b4701816de18d8bd"
        if hashlib.sha256(p.read_bytes()).hexdigest()!=pin:raise ValueError("Auger pin")
        with zipfile.ZipFile(p) as z:
            for member in z.namelist():
                if not member.endswith(".csv"):continue
                def one():
                    with z.open(member) as f:rows=list(csv.DictReader(io.TextIOWrapper(f,encoding="utf-8-sig")))
                    groups=defaultdict(set)
                    for r in rows:
                        if r.get("id"):groups[r["id"]].add((r["sd_ra"],r["sd_dec"]))
                    unique=[dict(ra=next(iter(v))[0],dec=next(iter(v))[1]) for v in groups.values() if len(v)==1]
                    g,n,ex=coord_rows(unique,"ra","dec")
                    add("Auger:"+member,g,n,len(rows)-n,"event_direction_counts",pin)
                attempt(member,one)
    attempt("Auger summary",summary)
    for name in ("fermi_gbm.csv","rosat.csv","swift_bat.csv","chime2.csv"):
        def one(name=name):
            p=raw/name;rows,h=read_csv(p)
            if not {"ra","dec"}<=set(h or []):raise ValueError("coordinate schema "+str(h))
            if name=="chime2.csv":
                if "event_id" not in h:raise ValueError("CHIME event id absent")
                groups=defaultdict(set)
                for r in rows:
                    if r["event_id"]:groups[r["event_id"]].add((r["ra"],r["dec"]))
                old=len(rows);rows=[dict(ra=next(iter(v))[0],dec=next(iter(v))[1]) for v in groups.values() if len(v)==1]
                ex0=old-len(rows)
            else:ex0=0
            g,n,ex=coord_rows(rows,"ra","dec")
            add(name,g,n,ex+ex0,"catalog_entry_counts",hashlib.sha256(p.read_bytes()).hexdigest())
        attempt(name,one)
    def lat():
        p=raw/"fermi_lat.fit"
        with fits.open(p,memmap=True) as h:
            t=h["LAT_Point_Source_Catalog"].data;g,n,e=skymap(t["RAJ2000"],t["DEJ2000"])
        add("Fermi_LAT_DR4",g,n,e,"catalog_entry_counts",hashlib.sha256(p.read_bytes()).hexdigest())
    attempt("Fermi_LAT_DR4",lat)
    def threshold():
        p=raw/"fermi_threshold.fits"
        with fits.open(p,memmap=True) as hd:
            arr=next(np.squeeze(h.data) for h in hd if h.data is not None and np.squeeze(h.data).ndim==2)
            # Preserve native pixel coordinate system; aggregate disjoint bins, no sky reprojection.
            out=np.array([[np.nanmedian(v) if np.isfinite(v).any() else np.nan for v in np.array_split(row,W,axis=1)] for row in np.array_split(arr,H,axis=0)])
        add("Fermi_detection_threshold",out,int(np.isfinite(arr).sum()),int((~np.isfinite(arr)).sum()),"instrument_threshold_native_pixels",hashlib.sha256(p.read_bytes()).hexdigest())
    attempt("Fermi_detection_threshold",threshold)
    rec=json.loads((raw/"acquisition.json").read_text())["receipts"] if (raw/"acquisition.json").exists() else []
    for r in rec:
        if r.get("directory","").split("/")[0]!="events" or r["status"]!="BYTES_ACQUIRED":continue
        def one(r=r):
            p=raw/r["name"]
            # Original IceCube release has a commented whitespace or CSV header.
            with p.open(encoding="utf-8-sig") as f:
                header=f.readline().strip().lstrip("#").strip()
                split=lambda s:re.split(r"[,\s]+",s.strip())
                names=split(header)
                if not {"RA[deg]","Dec[deg]"}<=set(names):raise ValueError("unrecognized event header "+header[:250])
                i,j=names.index("RA[deg]"),names.index("Dec[deg]");g=np.zeros((H,W));n=e=0
                a=[];b=[]
                for line in f:
                    if not line.strip() or line.startswith("#"):continue
                    row=split(line)
                    try:x,y=float(row[i]),float(row[j])
                    except (IndexError,ValueError):x=y=float("nan")
                    a.append(x);b.append(y)
                    if len(a)>=50000:
                        gg,nn,ee=skymap(a,b);g+=gg;n+=nn;e+=ee;a=[];b=[]
                gg,nn,ee=skymap(a,b);g+=gg;n+=nn;e+=ee
            add(r["name"],g,n,e,"neutrino_candidate_direction_counts",r["sha256"])
        attempt(r["name"],one)
    for p in sorted([*pinned.glob("goes*.json"),*raw.glob("goes_*.json")]):
        def one(p=p):
            rows=json.loads(p.read_text());times=sorted({r["time_tag"] for r in rows});energies=sorted({str(r["energy"]) for r in rows})
            lookup={v:i for i,v in enumerate(times)};ei={v:i for i,v in enumerate(energies)};bins=defaultdict(list);n=0
            for r in rows:
                try:v=float(r["flux"])
                except (ValueError,TypeError):continue
                if math.isfinite(v) and v>=0:
                    bins[(ei[str(r["energy"])],min(47,lookup[r["time_tag"]]*48//len(times)))].append(v);n+=1
            g=np.full((len(energies),48),np.nan)
            for k,v in bins.items():g[k]=np.median(v)
            # Separate energy channels; normalize each row by its own measured median.
            for i in range(len(g)):
                a=g[i][np.isfinite(g[i])];med=np.median(a) if len(a) else np.nan
                if med>0:g[i]/=med
            add(p.parent.name+":"+p.name,g,n,len(rows)-n,"GOES_relative_flux_time_energy",hashlib.sha256(p.read_bytes()).hexdigest())
        attempt(p.name,one)
    for p in sorted(pinned.glob("nmdb-*.txt")):
        def one(p=p):
            bins=defaultdict(list);n=0
            for line in p.read_text(errors="replace").splitlines():
                m=re.match(r"^(2024-05-\d\d)[ T](\d\d):\d\d(?::\d\d)?\s*[;\s]+([+-]?\d+(?:\.\d+)?)\s*$",line)
                if m:
                    val=float(m[3])
                    if val>=0:bins[(int(m[1][-2:])-9,int(m[2]))].append(val);n+=1
            g=np.full((8,24),np.nan)
            for k,v in bins.items():
                if 0<=k[0]<8:g[k]=np.median(v)
            add(p.name,g,n,0,"station_count_rate_day_hour",hashlib.sha256(p.read_bytes()).hexdigest())
        attempt(p.name,one)
    for detector in ("H1","L1"):
        def one(detector=detector):
            p=raw/f"gw150914_{detector}.hdf5"
            with h5py.File(p,"r") as f:
                x=f["strain/Strain"][:];rate=round(1/float(f["strain/Strain"].attrs["Xspacing"]))
            if not np.isfinite(x).all() or rate!=4096:raise ValueError("unexpected strain")
            freq,t,s=spectrogram(x,fs=rate,nperseg=512,noverlap=384)
            s=s[(freq>=35)&(freq<=350)];s=np.log10(np.maximum(s,1e-100))
            g=np.array([[np.median(v) for v in np.array_split(row,48,axis=1)] for row in np.array_split(s,min(24,len(s)),axis=0)])
            add("GW150914_"+detector,g,len(x),0,"unwhitened_log_strain_spectral_power",hashlib.sha256(p.read_bytes()).hexdigest())
        attempt("GW150914_"+detector,one)
    def gwcat():
        p=raw/"gwosc.json";d=json.loads(p.read_text())
        e=d["events"];audit.append(dict(name="GWTC",status="CATALOG_ONLY",entries=len(e),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),reason="no common sky coordinate field"))
    attempt("GWTC",gwcat)
    return fields,audit
def search(field,policy,cap,seed):
    # The oracle is accessible to the algorithm exclusively via read().
    h,w=field.shape;size=h*w;cap=min(cap,size);seen={};visits=Counter();steps=0
    order=list(range(size));rng=np.random.default_rng(seed);rng.shuffle(order);order=iter(order)
    net=TeroNetwork() if policy in ("PHYSARUM","FUSION") else None
    swarm=JonesSwarm() if net else None
    tile=lambda p:min(4,(p%w)*5//w)+5*min(2,(p//w)*3//h)
    groups=defaultdict(list)
    for p in range(size):groups[tile(p)].append(p)
    # Shared seed one random cell from each macro-region.
    initial=[int(rng.choice(groups[t])) for t in sorted(groups)]
    def nbr(p):
        y,x=divmod(p,w)
        # Non-periodic for all domains, including RA seam; no artificial continuity.
        return [a*w+b for a,b in ((y-1,x),(y+1,x),(y,x-1),(y,x+1)) if 0<=a<h and 0<=b<w]
    def read(p):
        if p in seen or len(seen)>=cap:raise ValueError("oracle budget")
        v=float(field.flat[p]);seen[p]=v if math.isfinite(v) else None;visits[tile(p)]+=1
    start=time.perf_counter()
    for p in initial[:cap]:read(p)
    frontier=set(q for p in seen for q in nbr(p) if q not in seen)
    while len(seen)<cap:
        p=None
        if policy!="UNIFORM":
            explore=(len(seen)%4==0 or not frontier)
            if not explore:
                def strength(q):
                    v=[seen[k] for k in nbr(q) if k in seen and seen[k] is not None]
                    return max(v)-min(v) if len(v)>1 else 0.
                if frontier:p=max(frontier,key=lambda q:(strength(q),-visits[tile(q)],-q))
            else:
                candidates=[t for t,g in groups.items() if any(q not in seen for q in g)]
                if candidates:
                    nov={t:1/(1+visits[t]) for t in candidates}
                    if net and len(candidates)>1:
                        src=max(candidates,key=lambda t:(visits[t],-t));dst=max([t for t in candidates if t!=src],key=lambda t:(nov[t],-t))
                        net.step(src,dst);swarm.step([[nov.get(y*5+x,0.) for x in range(5)] for y in range(3)]);steps+=1
                    def rank(t):
                        score=nov[t]
                        if policy in ("PHYSARIUS","FUSION"):
                            vv=[v for q,v in seen.items() if tile(q)==t and v is not None]
                            spread=max(vv)-min(vv) if vv else 0.
                            score=.30/math.sqrt(1+visits[t])+.25*min(1.,len(vv)/8)+.20*spread/(1+spread)+.05*int(bool(vv))+.20*len([q for q in groups[t] if q not in seen])/len(groups[t])
                        if net:score+=.05*sum(abs(q) for q in net.last[t])+.02*swarm.trail[t//5][t%5]
                        return score,-t
                    if policy=="LOCAL":p=None
                    else:
                        t=max(candidates,key=rank);p=int(rng.choice([q for q in groups[t] if q not in seen]))
        if p is None:p=next(q for q in order if q not in seen)
        read(p);frontier.discard(p);frontier.update(q for q in nbr(p) if q not in seen)
    elapsed=time.perf_counter()-start
    # Evaluator only, after search. Quantile ties retained, no claim of physical anomaly.
    valid=np.flatnonzero(np.isfinite(field.ravel()));v=field.ravel()[valid]
    high=set(int(k) for k in valid[v>np.quantile(v,.9)]);low=set(int(k) for k in valid[v<np.quantile(v,.1)])
    obs={p for p,x in seen.items() if x is not None}
    return dict(policy=policy,budget=cap,queries=len(seen),observed=len(obs),unknown_reads=len(seen)-len(obs),runtime_s=elapsed,donor_steps=steps,
        hot_recall=len(obs&high)/len(high) if high else None,cold_recall=len(obs&low)/len(low) if low else None,hot_count=len(high),cold_count=len(low),coverage=len(obs)/len(valid))
def main():
    p=argparse.ArgumentParser();p.add_argument("--pinned",type=Path,required=True);p.add_argument("--raw",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True);fields,audit=collect(a.pinned,a.raw);rows=[]
    for name,g,kind in fields:
        for b in BUDGETS:
            for seed in (20261130,20261131,20261132):
                for m in POLICIES:
                    rows.append(dict(name=name,kind=kind,seed=seed,**search(g,m,b,seed)))
    result=dict(schema="janus.orion.r15.open.exam.v1",fields=audit,rows=rows,field_count=len(fields),passes=len(rows),physical_admission=False,native_tachyon_executed=False,native_retina_executed=False,
        scope="Descriptive sampled-grid retrieval only. No exposure correction, inference of source distance, flux anomaly or timing claim.")
    (a.out/"open-exam.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    np.savez_compressed(a.out/"fields.npz",**{name:g for name,g,_ in fields})
    aggregate={}
    for kind in sorted({r["kind"] for r in rows}):
        for b in BUDGETS:
            for m in POLICIES:
                rr=[r for r in rows if r["kind"]==kind and r["policy"]==m and r["budget"]==b]
                if not rr:continue
                aggregate[f"{kind}:{b}:{m}"]={k:float(np.mean([r[k] for r in rr if r[k] is not None])) if any(r[k] is not None for r in rr) else None for k in ("hot_recall","cold_recall","coverage","runtime_s")}
    result["aggregate"]=aggregate
    (a.out/"open-exam.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k!="rows"},allow_nan=False),flush=True)
    if not fields:raise SystemExit("no parsed field")
if __name__=="__main__":main()
