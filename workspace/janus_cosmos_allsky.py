"""All-sky curriculum ledger plus bounded target identification; no automatic origin claims."""
import argparse
import json
import hashlib
from pathlib import Path
from io import BytesIO
import math
import csv
from io import StringIO
from janus_cosmos_aladin import run,fetch
TARGET=(84.8018891,35.0074540)
SURVEYS=("DSS2_RED","2MASS_K","ALLWISE_W1")
def curriculum(order=3):
    if not isinstance(order,int) or not 0<=order<=5:raise ValueError("order budget")
    from astropy_healpix import HEALPix
    from astropy.coordinates import ICRS
    h=HEALPix(nside=2**order,order="nested",frame=ICRS())
    n=int(h.npix)
    # Interleave faces rather than exhausting one hemisphere.
    per_face=4**order
    cells=[]
    for offset in range(per_face):
        for face in range(12):
            pix=face*per_face+offset
            p=h.healpix_to_skycoord(pix)
            cells.append({"order":order,"npix":pix,"ra_deg":float(p.ra.deg),"dec_deg":float(p.dec.deg),
                "survey_states":{s:"UNOBSERVED" for s in SURVEYS}})
    return {"schema":"JANUS.COSMOS.ALLSKY.R3","order":order,"total_cells":n,
            "completed_cells":0,"coverage_fraction":0,"training_status":"NOT_TRAINED",
            "coverage_rule":"Only validated complete HiPS tile per survey counts; point cutouts do not count",
            "cells":cells,"scientific_verdict":"HOLD"}
def target(out):
    from astropy.io.votable import parse_single_table
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    out=Path(out)
    r=run(*TARGET,0.005,out)
    center=SkyCoord(*TARGET,unit="deg",frame="icrs")
    result={"target":"J053912.45+350026.8","ra_deg":TARGET[0],"dec_deg":TARGET[1],
      "r1_receipt_sha256":hashlib.sha256((out/"receipt.json").read_bytes()).hexdigest(),
      "catalogs":{},"identity":"HOLD","technosignature":"NOT_ESTABLISHED"}
    def read_matches(raw,ra_key,dec_key,fields):
        tab=parse_single_table(BytesIO(raw)).to_table(use_names_over_ids=True)
        matches=[]
        for row in tab:
            try:
                ra,dec=float(row[ra_key]),float(row[dec_key])
                if not math.isfinite(ra) or not math.isfinite(dec):continue
                distance=float(center.separation(SkyCoord(ra,dec,unit="deg",frame="icrs")).arcsec)
                if distance>18:continue
                item={"ra_deg":ra,"dec_deg":dec,"separation_arcsec":distance}
                for name in fields:
                    if name in tab.colnames:
                        item[name]=str(row[name])
                matches.append(item)
            except (KeyError,ValueError,TypeError):continue
        return sorted(matches,key=lambda x:x["separation_arcsec"])[:5],list(tab.colnames)
    sim=out/"simbad.raw"
    if sim.exists():
        rows=[]
        for row in csv.DictReader(StringIO(sim.read_text(encoding="utf-8-sig"))):
            try:
                distance=float(center.separation(SkyCoord(float(row["ra"]),float(row["dec"]),unit="deg")).arcsec)
                rows.append({"id":row["main_id"],"type":row["otype"],"separation_arcsec":distance})
            except (ValueError,KeyError):continue
        result["catalogs"]["SIMBAD"]={"status":"QUERY_RETURNED","matches":sorted(rows,key=lambda x:x["separation_arcsec"])[:5],"count":len(rows)}
    else:result["catalogs"]["SIMBAD"]={"status":"UNKNOWN"}
    specs=[("2MASS","II/246/out","RAJ2000","DEJ2000",["_2MASS","2MASS","Jmag","Hmag","Kmag","Qflg"]),
      ("AllWISE","II/328/allwise","RAJ2000","DEJ2000",["AllWISE","W1mag","W2mag","W3mag","W4mag","ccf","ex"]),
      ("Gaia_DR3","I/355/gaiadr3","RA_ICRS","DE_ICRS",["Source","Plx","e_Plx","pmRA","pmDE","Gmag","BPmag","RPmag","RUWE"])]
    for name,cat,ra,dec,fields in specs:
        import time
        time.sleep(1)
        receipt,raw=fetch("vizier_"+name,"https://vizier.cfa.harvard.edu/viz-bin/votable",{"-source":cat,"-c":f"{TARGET[0]} {TARGET[1]}","-c.rs":18,"-out.max":20,"-out":",".join([ra,dec]+fields)})
        item={"receipt":receipt,"status":"UNKNOWN"}
        if raw is not None:
            try:
                matches,columns=read_matches(raw,ra,dec,fields)
                item.update(status="QUERY_RETURNED",matches=matches,columns=columns)
            except Exception as e:item["error"]=str(e)[:300]
        result["catalogs"][name]=item
    (out/"identification.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps(result,indent=2,allow_nan=False))
    return result
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",required=True)
    p.add_argument("--order",type=int,default=3)
    args=p.parse_args()
    root=Path(args.out)
    root.mkdir(exist_ok=False,parents=True)
    plan=curriculum(args.order)
    (root/"curriculum.json").write_text(json.dumps(plan,indent=2))
    print(json.dumps({k:v for k,v in plan.items() if k!="cells"}))
    target(root/"target")
if __name__=="__main__":main()
