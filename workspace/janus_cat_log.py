"""Janus Cat-log: bounded, provenance-preserving astronomical source ledger."""
import argparse, csv, datetime as dt, hashlib, io, json, math, pathlib, re, time
import urllib.request as req
import urllib.parse as up
from astropy.io import ascii
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = pathlib.Path("data/cat-log")
IRSA = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
MAX_TARGETS = 2

def canonical(x):
    return json.dumps(x, sort_keys=True, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode()

def sha(b):
    return hashlib.sha256(b).hexdigest()

def write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False)+"\n", encoding="utf-8")

def coords(row):
    a,b = float(row["ra"]),float(row["dec"])
    if not math.isfinite(a) or not math.isfinite(b) or not 0 <= a < 360 or not -90 <= b <= 90:
        raise ValueError("invalid ICRS coordinate")
    return a,b

def identity(row):
    a,b=coords(row)
    name=row.get("designation","")
    if re.fullmatch(r"J\d{6}\.\d{2}[+-]\d{6}\.\d",name):
        return "allwise-"+name
    return "icrs-"+sha(canonical([round(a,7),round(b,7)]))[:24]

def sep(a,b,c,d):
    return float(SkyCoord(a,b,unit="deg").separation(SkyCoord(c,d,unit="deg")).arcsec)

def get(url):
    if not url.startswith((IRSA+"?",SIMBAD+"?",GAIA+"?")):
        raise ValueError("archive not allowlisted")
    time.sleep(1.0)
    with req.urlopen(req.Request(url,headers={"User-Agent":"JANUS Cat-log public archive research"}),timeout=30) as r:
        data=r.read(8_000_001)
    if len(data)>8_000_000: raise ValueError("response cap")
    return data

def save_raw(root, data):
    digest=sha(data)
    p=root/"evidence"/(digest+".txt")
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists() and sha(p.read_bytes())!=digest: raise ValueError("evidence collision")
    if not p.exists(): p.write_bytes(data)
    return {"sha256":digest,"path":str(p),"bytes":len(data)}

def classify(rows,a,b,radius,query_radius):
    near=[]
    for name,x,y in rows:
        d=sep(a,b,float(x),float(y))
        if d>query_radius+0.1: raise ValueError("row outside requested cone")
        near.append(dict(id=str(name),ra=float(x),dec=float(y),separation_arcsec=d))
    near.sort(key=lambda v:v["separation_arcsec"])
    return {"state":"POSITIONAL_MATCH" if any(v["separation_arcsec"]<=radius for v in near) else "NO_MATCH_WITHIN_RADIUS",
            "returned_rows":len(near),"nearest":near[:5],"match_radius_arcsec":radius,"query_radius_arcsec":query_radius,
            "caveat":"Position only; no completeness, proper-motion correction or physical association established."}

def parse_csv(raw,key,a,b):
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    if not reader.fieldnames or not {key,"ra","dec"}<=set(reader.fieldnames): raise ValueError("unexpected TAP schema")
    return classify([(r[key],r["ra"],r["dec"]) for r in reader],a,b,5,30)

def url(base,**kw):
    return base+"?"+up.urlencode(kw)

def catalog(root,row,name):
    a,b=coords(row)
    region=f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a},{b},0.00833333333333))=1"
    if name=="SIMBAD":
        endpoint=url(SIMBAD,REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY="SELECT main_id,ra,dec FROM basic WHERE "+region)
    elif name=="Gaia_DR3":
        endpoint=url(GAIA,REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY="SELECT source_id,ra,dec FROM gaiadr3.gaia_source WHERE "+region)
    else:
        endpoint=url(IRSA,catalog="fp_psc",spatial="Cone",objstr=f"{a} {b:+}",radius=30,radunits="arcsec",outfmt=1,outrows=1000,selcols="designation,ra,dec")
    out={"catalog":name,"url":endpoint,"state":"UNKNOWN"}
    try:
        raw=get(endpoint); out.update(save_raw(root,raw))
        if name=="2MASS":
            t=ascii.read(raw.decode(),format="ipac")
            if not {"designation","ra","dec"}<=set(t.colnames): raise ValueError("unexpected IPAC schema")
            result=classify([(r["designation"],r["ra"],r["dec"]) for r in t],a,b,5,30)
        else:
            result=parse_csv(raw,"main_id" if name=="SIMBAD" else "source_id",a,b)
        out.update(result)
    except Exception as e:
        out.update(state="UNKNOWN",error=type(e).__name__+": "+str(e)[:250])
    return out

def ingest(root,row,origin,run_key):
    a,b=coords(row); ident=identity(row)
    path=root/"findings"/(ident+".json")
    if path.exists():
        obj=json.loads(path.read_text())
        if sep(a,b,obj["coordinates"]["ra_deg"],obj["coordinates"]["dec_deg"])>1: raise ValueError("designation conflict")
    else:
        obj={"schema":"janus.cat-log.v1","id":ident,"designation":row.get("designation"),"coordinates":{"frame":"ICRS","ra_deg":a,"dec_deg":b},
             "discovery_claim":False,"artificial_origin_claim":False,"history":[]}
    event=sha(canonical([origin,run_key,ident]))
    if any(e["event_id"]==event for e in obj["history"]): return "REPLAY"
    checks=[catalog(root,row,c) for c in ["SIMBAD","Gaia_DR3","2MASS"]]
    obj["history"].append({"event_id":event,"origin":origin,"utc":dt.datetime.now(dt.timezone.utc).isoformat(),"observed_photometry":row.get("photometry",{}),
        "reason_for_interest":row.get("reason","Coordinate requires catalog cross-identification."),"catalog_checks":checks})
    obj["catalog_status"]={c["catalog"]:c["state"] for c in checks}
    obj["source_catalog"]="AllWISE" if ident.startswith("allwise-") else "NOT_ESTABLISHED"
    obj["scientific_status"]="CROSS_IDENTIFICATION_PENDING" if any(c["state"]=="UNKNOWN" for c in checks) else "CROSS_IDENTIFICATION_REVIEW"
    obj["capsule"] = obj.get("capsule",{"status":"NOT_TESTED","w4_recovery":"PENDING","gravity":"NOT_TESTED","dust":"NOT_EXCLUDED","independent_observation":"NOT_ESTABLISHED"})
    write(path,obj); return "WRITTEN"

def scan(root,day):
    # deterministic rotating sky fields; a pilot selection, not all-sky completeness.
    seed=int(sha(day.encode())[:12],16); a=(seed%360000)/1000; b=(seed//360000%100000)/1000-50
    endpoint=url(IRSA,catalog="allwise_p3as_psd",spatial="Cone",objstr=f"{a} {b:+}",radius=900,radunits="arcsec",outfmt=1,outrows=15000,
        selcols="designation,ra,dec,w1mpro,w2mpro,w3mpro,w4mpro,w2snr,w3snr,w4snr,cc_flags,ext_flg,nb,na,w4nm,w4m")
    raw=get(endpoint); evidence=save_raw(root,raw); t=ascii.read(raw.decode(),format="ipac")
    rows=[]
    for r in t:
        try:
            phot={k:float(r[k]) for k in ["w1mpro","w2mpro","w3mpro","w4mpro","w2snr","w3snr","w4snr","w4nm","w4m"]}
            if not all(math.isfinite(v) for v in phot.values()): continue
            if str(r["cc_flags"]).strip()!="0000" or float(r["nb"])!=1 or float(r["na"])!=0 or float(r["ext_flg"])!=0: continue
            if min(phot["w2snr"],phot["w3snr"],phot["w4snr"])<5 or phot["w4nm"]<2: continue
            if phot["w2mpro"]-phot["w4mpro"]<5: continue
            rows.append({"designation":str(r["designation"]),"ra":float(r["ra"]),"dec":float(r["dec"]),"photometry":phot,
                         "reason":"Red W2-W4 color and quality-filtered W4; infrared triage only, not structural evidence."})
        except (ValueError,TypeError,KeyError): continue
    rows.sort(key=lambda r:r["photometry"]["w2mpro"]-r["photometry"]["w4mpro"],reverse=True)
    return rows,{"url":endpoint,"evidence":evidence,"rows":len(t),"selected":len(rows),"center":[a,b]}

def selftest():
    assert identity({"designation":"J203635.31-395520.1","ra":309.1471493,"dec":-39.9222652})=="allwise-J203635.31-395520.1"
    assert parse_csv(b"main_id,ra,dec\n","main_id",1,2)["state"]=="NO_MATCH_WITHIN_RADIUS"
    assert parse_csv(b"source_id,ra,dec\n42,1,2\n","source_id",1,2)["state"]=="POSITIONAL_MATCH"
    for bad in [b"<html>error</html>",b"source_id,ra,dec\n42,15,2\n"]:
        try: parse_csv(bad,"source_id",1,2)
        except ValueError: pass
        else: raise AssertionError("bad response admitted")
    try: coords({"ra":360,"dec":0})
    except ValueError: pass
    else: raise AssertionError("invalid coord")
    print("CAT_LOG_TEST 6/6 PASS")

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--seed",action="store_true");ap.add_argument("--scan",action="store_true");args=ap.parse_args()
    if args.self_test: selftest()
    if not (args.seed or args.scan): return
    day=dt.datetime.now(dt.timezone.utc).date().isoformat()
    origin={"kind":"terminal_seed","run":47581196799,"artifact":15958761463,"url":"https://github.com/Hawkar-usls/-Terminal-for-Janus/actions/runs/47581196799"}
    rows=json.loads((ROOT/"seed.json").read_text()) if args.seed else []
    receipt={"utc_day":day,"mode":"seed" if args.seed else "scan","provider_paid_calls":0,"key_route":"DISABLED_NO_VERIFIED_ASTRONOMY_FREE_QUOTA","results":[]}
    if args.scan:
        try:
            rows,origin=scan(ROOT,day); origin["kind"]="IRSA_rotating_field"
        except Exception as e: receipt["scan_error"]=repr(e)
    for row in rows[:MAX_TARGETS]:
        try: receipt["results"].append({"id":identity(row),"status":ingest(ROOT,row,origin,day)})
        except Exception as e: receipt["results"].append({"status":"HOLD","error":repr(e)})
    write(ROOT/"receipts"/(day+"-"+receipt["mode"]+".json"),receipt)
    print("CAT_LOG_RECEIPT "+json.dumps(receipt,ensure_ascii=False))
if __name__=="__main__": main()
