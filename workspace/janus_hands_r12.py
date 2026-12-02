"""HANDS R1.2 conditional sky contrast; no calibrated physical inference."""
import argparse,csv,hashlib,io,json,math,random,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
CONTRACT=ROOT/"data/cosmos/JANUS-HANDS-R1.2-CONTRACT-2026-11-30.json"
CAT=ROOT/"data/cosmos/JANUS-HANDS-R1.1-AUGER-109-TABLE-2026-11-30.json"
MEMBER="summary/dataSummarySD1500.csv"

def grid(rows):
    g=[[0]*8 for _ in range(4)]
    for ra,dec in rows:
        if not (math.isfinite(ra) and math.isfinite(dec) and 0<=ra<360 and -90<=dec<=90):
            raise ValueError("invalid direction")
        g[min(3,int((math.sin(math.radians(dec))+1)*2))][int(ra//45)]+=1
    return g

def statistics(g):
    out=[]
    for i,row in enumerate(g):
        n=sum(row)
        if n==0: continue
        mu=n/8; sig=math.sqrt(n*7/64)
        for j,c in enumerate(row):
            out.append(dict(kind="HOT" if c>=mu else "COLD",band=i,ra_bin=j,count=c,expected=mu,z=(c-mu)/sig))
            out.append(dict(kind="EDGE",band=i,ra_bin=j,count=c-row[(j+1)%8],expected=0,z=(c-row[(j+1)%8])/math.sqrt(n/4)))
    return out

def null_row(n,rng):
    if hasattr(rng,"binomialvariate"):
        out=[]
        for k in range(8,1,-1):
            a=rng.binomialvariate(n,1/k);out.append(a);n-=a
        return out+[n]
    out=[0]*8
    for _ in range(n):out[rng.randrange(8)]+=1
    return out

def analyze(rows,seed=20261130,trials=4095):
    g=grid(rows);n=sum(map(sum,g))
    if not n:return {"status":"NO_DATA","physical_admission":False}
    obs=statistics(g); peak=max(abs(r["z"]) for r in obs)
    rng=random.Random(seed);exceed=0
    for _ in range(trials):
        simulated=[null_row(sum(r),rng) for r in g]
        z=max(abs(r["z"]) for r in statistics(simulated))
        exceed+=z>=peak-1e-12
    for r in obs:r["z"]=round(r["z"],6)
    moment=[sum(math.cos(math.radians(a)) for a,d in rows)/n,sum(math.sin(math.radians(a)) for a,d in rows)/n]
    return {"status":"CONDITIONAL_RA_DIAGNOSTIC_ONLY","n":n,"grid":g,"global_p_mc":(exceed+1)/(trials+1),
            "largest":sorted(obs,key=lambda r:abs(r["z"]),reverse=True)[:8],"first_ra_moment":moment,
            "empty_band_indices":[i for i,r in enumerate(g) if sum(r)==0],
            "physical_admission":False,"native_tachyon_executed":False}

def primary(archive,contract):
    raw=archive.read_bytes()
    pin=next(x for x in contract["acquisition"]["receipts"] if x["name"]=="summary.zip")
    if hashlib.sha256(raw).hexdigest()!=pin["sha256"]:raise ValueError("summary archive pin mismatch")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        with z.open(MEMBER) as f:
            reader=csv.DictReader(io.TextIOWrapper(f,encoding="utf-8-sig"))
            need={"id","gpstime","sd_energy","sd_theta","sd_ra","sd_dec"}
            if not need<=set(reader.fieldnames or []):raise ValueError("schema "+str(reader.fieldnames))
            out=[]; groups={}; total=0; excluded=0; invalid_id=0
            for r in reader:
                total+=1
                try:
                    t,e,theta,ra,dec=[float(r[k]) for k in ("gpstime","sd_energy","sd_theta","sd_ra","sd_dec")]
                    if not all(map(math.isfinite,(t,e,theta,ra,dec))) or not (t>0 and e>=10 and 0<=theta<60 and 0<=ra<360 and -90<=dec<=90):
                        excluded+=1;continue
                    ident=r["id"]
                    if not ident or not ident.strip():
                        invalid_id+=1;continue
                    groups.setdefault(ident.strip(),[]).append((t,e,theta,ra,dec))
                except (ValueError,TypeError):excluded+=1
    duplicate_exact=0; conflicting_rows=0; conflicting_ids=0
    for ident, records in groups.items():
        if len(set(records))!=1:
            conflicting_ids+=1;conflicting_rows+=len(records);continue
        duplicate_exact+=len(records)-1
        t,e,theta,ra,dec=records[0];out.append((t,e,ra,dec))
    if total != excluded+invalid_id+duplicate_exact+conflicting_rows+len(out):
        raise RuntimeError("row accounting")
    split=contract["frozen"]["split_gps_s"]
    bins=[sum(lo<=r[1]<hi for r in out) for lo,hi in [(10,20),(20,40),(40,80),(80,160),(160,math.inf)]]
    return {"source_rows":total,"selected":len(out),"excluded":excluded,"identity_audit":{"invalid_id":invalid_id,"duplicate_identical_selected_fields":duplicate_exact,"conflicting_ids":conflicting_ids,"quarantined_conflicting_rows":conflicting_rows},"energy_counts_10_20_40_80_160_inf":bins,
            "energy_claim":"DESCRIPTIVE_ONLY","epoch_early":analyze([(a,d) for t,e,a,d in out if t<split]),
            "epoch_late":analyze([(a,d) for t,e,a,d in out if t>=split]),
            "replication_claim":"NOT_ESTABLISHED: split is same instrument; sign and selection need independent validation"}

def main():
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--output",type=Path,required=True);args=p.parse_args()
    c=json.loads(CONTRACT.read_text());d=json.loads(CAT.read_text())
    result={"schema":"janus.hands.r12.result.v1","catalog_exploratory":analyze([(r[3],r[4]) for r in d["rows"]]),
            "primary":primary(args.archive,c),"timing":"HOLD","spectral":"NO_RESPONSE_MODEL","physical_admission":False}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n");print(json.dumps(result,indent=2,allow_nan=False))
if __name__=="__main__":main()
