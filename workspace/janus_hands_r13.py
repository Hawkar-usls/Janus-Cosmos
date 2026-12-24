"""HANDS R1.3: content-addressed immutable epoch records; no physical admission."""
import argparse,hashlib,json,math,sqlite3
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
PARENT=ROOT/"data/cosmos/JANUS-HANDS-R1.3-PARENT-RECEIPT-2026-11-30.json"
def digest(v):
    return hashlib.sha256(json.dumps(v,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()
def connect(path):
    c=sqlite3.connect(path)
    c.execute("CREATE TABLE IF NOT EXISTS epochs (id TEXT PRIMARY KEY, sha TEXT NOT NULL, body TEXT NOT NULL)")
    return c
def add(c,record):
    key=record["id"];h=digest(record)
    with c:
        c.execute("INSERT OR IGNORE INTO epochs VALUES (?,?,?)",(key,h,json.dumps(record,sort_keys=True,allow_nan=False)))
        row=c.execute("SELECT sha,body FROM epochs WHERE id=?",(key,)).fetchone()
        if row[0]!=h or digest(json.loads(row[1]))!=h:raise ValueError("immutable epoch conflict")
    return h
def epoch(record,label):
    r=record["result"]["primary"]["epoch_"+label];g=r["grid"]
    if len(g)!=4 or any(len(row)!=8 for row in g) or any(type(v)!=int or v<0 for row in g for v in row) or sum(map(sum,g))!=r["n"]:raise ValueError("invalid grid")
    return {"id":"auger-sd1500-10EeV-conditional-v1:"+label,"instrument":"AUGER_SD1500","provenance_root":"AUGER",
            "source_commit":record["commit"],"source_run":record["run"],"epoch":label,"split_gps_s":1072569616,
            "frame":"J2000","grid":"ra8_sindec4","n":r["n"],"counts":g,"global_p":r["global_p_mc"],"model":"uniform_RA_given_declination_band",
            "physical_admission":False}
def contrast(row,j):
    n=sum(row)
    return (row[j]-n/8)/math.sqrt(n*7/64) if n else None
def compare(a,b):
    if any(a[k]!=b[k] for k in ("instrument","frame","grid","model","split_gps_s")):raise ValueError("incomparable epochs")
    if a["epoch"]==b["epoch"]:raise ValueError("same epoch")
    rows=[]
    for i in range(4):
        for j in range(8):
            x,y=contrast(a["counts"][i],j),contrast(b["counts"][i],j)
            if x is None or y is None:status="NO_OBSERVATIONS"
            elif x*y>0:status="SAME_SIGN_DESCRIPTIVE"
            elif x*y<0:status="SIGN_CHANGE_DESCRIPTIVE"
            else:status="ZERO_RESIDUAL"
            rows.append({"band":i,"ra_bin":j,"early_count":a["counts"][i][j],"late_count":b["counts"][i][j],
                         "early_z":x,"late_z":y,"status":status,"physical_admission":False})
    return {"sectors":rows,"persistent_anomaly":"NOT_ESTABLISHED","periodic":"HOLD_NEEDS_MULTIPLE_CADENCES",
            "migration":"HOLD_NEEDS_TRACK_AND_EXPOSURE","independent_replication":False,"physical_admission":False}
def timing_gate(witnesses):
    # References are leads only. A shared detector/root cannot provide independent timing.
    roots={r.get("provenance_root") for r in witnesses if r.get("provenance_root")}
    return {"roots":sorted(roots),"status":"HOLD_PENDING_VALIDATED_MEASUREMENTS_AND_NATIVE_ADAPTER",
            "native_executed":False,"physical_admission":False}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    parent=json.loads(PARENT.read_text());early,late=[epoch(parent,l) for l in ("early","late")]
    c=connect(a.out/"memory.sqlite");h=[add(c,r) for r in (early,late)];assert h==[add(c,r) for r in (early,late)]
    assert c.execute("SELECT count(*) FROM epochs").fetchone()[0]==2;c.close()
    result={"schema":"janus.hands.r13.memory.v1","epoch_hashes":h,"epochs":[early,late],"comparison":compare(early,late),
            "timing":timing_gate([early,late]),"physical_admission":False}
    (a.out/"memory.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n");print(json.dumps(result,indent=2,allow_nan=False))
if __name__=="__main__":main()
