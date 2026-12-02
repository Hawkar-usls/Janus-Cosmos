"""HANDS R1.4 annual diagnostics with released cumulative exposure brackets."""
import argparse,bisect,csv,datetime as dt,hashlib,io,json,math,random,zipfile
from pathlib import Path
from janus_hands_r12 import grid,statistics,null_row
ROOT=Path(__file__).resolve().parents[1]
P=ROOT/"data/cosmos/JANUS-HANDS-R1.4-CONTRACT-2026-11-30.json"
BASE=dt.datetime(1980,1,6,tzinfo=dt.timezone.utc)
LEAPS=[dt.datetime(y,m,d,tzinfo=dt.timezone.utc) for y,m,d in [(1981,7,1),(1982,7,1),(1983,7,1),(1985,7,1),(1988,1,1),(1990,1,1),(1991,1,1),(1992,7,1),(1993,7,1),(1994,7,1),(1996,1,1),(1997,7,1),(1999,1,1),(2006,1,1),(2009,1,1),(2012,7,1),(2015,7,1),(2017,1,1)]]
def boundary(y):
    t=dt.datetime(y,1,1,tzinfo=dt.timezone.utc)
    return (t-BASE).total_seconds()+sum(t>=x for x in LEAPS)
def year(t):
    for y in range(2004,2022):
        if boundary(y)<=t<boundary(y+1):return y
    raise ValueError("out of epoch")
def records(path,member,sha):
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=sha:raise ValueError("source pin mismatch")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        with z.open(member) as f:yield from csv.DictReader(io.TextIOWrapper(f,encoding="utf-8-sig"))
def events(path):
    groups={}; total=0;excluded=0
    for r in records(path,"summary/dataSummarySD1500.csv","0499fb34d4d2bd968b1704ebc4cccace361b4841482994d2b4701816de18d8bd"):
        total+=1
        try:
            t,e,theta,ra,dec,flag=[float(r[k]) for k in ("gpstime","sd_energy","sd_theta","sd_ra","sd_dec","sd1500")]
            if not all(map(math.isfinite,(t,e,theta,ra,dec,flag))) or not (e>=10 and 0<=theta<60 and 0<=ra<360 and -90<=dec<=90 and flag==1 and r["id"].strip()):
                excluded+=1;continue
            groups.setdefault(r["id"].strip(),[]).append((t,e,theta,ra,dec))
        except (ValueError,TypeError):excluded+=1
    selected=[];duplicates=conflicts=0
    for rr in groups.values():
        if len(set(rr))!=1:conflicts+=len(rr);continue
        duplicates+=len(rr)-1;selected.append(rr[0])
    assert total==excluded+duplicates+conflicts+len(selected)
    return selected,dict(total=total,excluded=excluded,duplicates=duplicates,conflict_rows=conflicts,selected=len(selected))
def exposure(path):
    p={}
    for r in records(path,"auxiliary/sd1500exposure.csv","f86126d2fa838b8e6cc60d995b7721be566d581e50b26acd0e55d3e17c091d42"):
        t,v=float(r["gpstime"]),float(r["sd_exposure"])
        if not (math.isfinite(t) and math.isfinite(v) and t>0 and v>=0):raise ValueError("invalid exposure")
        if t in p and p[t]!=v:raise ValueError("conflicting cumulative exposure")
        p[t]=v
    ts=sorted(p);vs=[p[t] for t in ts]
    if len(ts)<2 or any(b<a for a,b in zip(vs,vs[1:])):raise ValueError("nonmonotone exposure")
    return ts,vs
def bracket(t,ts,vs):
    i=bisect.bisect_left(ts,t)
    if i<len(ts) and ts[i]==t:return [vs[i],vs[i]]
    if i==0 or i==len(ts):return None
    return [vs[i-1],vs[i]]
def annual_exposure(y,ts,vs):
    a,b=bracket(boundary(y),ts,vs),bracket(boundary(y+1),ts,vs)
    if a is None or b is None:return None
    return [max(0,b[0]-a[1]),max(0,b[1]-a[0])]
def geometry():
    # Ideal full-efficiency projected aperture averaged over sidereal angle.
    lat=math.radians(-35.2);cut=math.cos(math.radians(60));w=[]
    for band in range(4):
        s=0.
        for k in range(2048):
            dec=math.asin(-1+(band+(k+.5)/2048)/2)
            for j in range(256):
                q=math.sin(lat)*math.sin(dec)+math.cos(lat)*math.cos(dec)*math.cos(2*math.pi*(j+.5)/256)
                if q>=cut:s+=q
        w.append(s)
    return [v/sum(w) for v in w]
def run(summary,aux):
    p=json.loads(P.read_text());rows,audit=events(summary);ts,vs=exposure(aux)
    years=range(year(ts[0]),year(ts[-1])+1);g={y:grid([(a,d) for t,e,h,a,d in rows if year(t)==y]) for y in years}
    if sum(sum(map(sum,v)) for v in g.values())!=len(rows):raise ValueError("event outside exposure coverage")
    rng=random.Random(p["null"]["seed"]);trials=p["null"]["trials"]
    def peak(g):
        return max([abs(r["z"]) for r in statistics(g) if r["kind"]!="EDGE" and sum(g[r["band"]])>=16] or [0.])
    observed=max(map(peak,g.values()))
    null=[max(peak([null_row(sum(row),rng) for row in v]) for v in g.values()) for _ in range(trials)]
    glob=(1+sum(q>=observed-1e-12 for q in null))/(trials+1)
    out=[]
    for y,v in g.items():
        n=sum(map(sum,v));ex=annual_exposure(y,ts,vs)
        cells=[r for r in statistics(v) if r["kind"]!="EDGE" and sum(v[r["band"]])>=16]
        targets=[]
        for target in p["targets"]:
            i,j=target["band"],target["ra_bin"];m=sum(v[i])
            z=(v[i][j]-m/8)/math.sqrt(m*7/64) if m else None
            targets.append(dict(**target,count=v[i][j],band_total=m,z=z,eligible=m>=16))
        extrema={}
        for name,fn in (("max",max),("min",min)):
            val=fn([r["z"] for r in cells],default=None)
            extrema[name]=[r for r in cells if r["z"]==val]
        out.append(dict(year=y,n=n,grid=v,exposure_bounds_km2_sr_yr=ex,
                        rate_bounds=[n/ex[1],n/ex[0]] if ex and ex[0]>0 else None,
                        targets=targets,extrema=extrema))
    return dict(schema="janus.hands.r14.result.v1",audit=audit,exposure_points=len(ts),exposure_first_gps=ts[0],exposure_last_gps=ts[-1],
                ideal_declination_fractions=geometry(),epochs=out,global_annual_cell_p_mc=glob,
                exposure_status="CUMULATIVE_BRACKETS_NOT_DIRECTIONAL_CALIBRATION",
                motion_status="DESCRIPTIVE_EXTREMA_ONLY_NO_TRACK_ADMISSION",
                target_status="POSTHOC_SAME_DATA",periodicity="HOLD",native_tachyon_executed=False,physical_admission=False)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--summary",type=Path,required=True);a.add_argument("--aux",type=Path,required=True);a.add_argument("--out",type=Path,required=True);x=a.parse_args()
    r=run(x.summary,x.aux);x.out.parent.mkdir(parents=True,exist_ok=True);x.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print(json.dumps(r,allow_nan=False))
