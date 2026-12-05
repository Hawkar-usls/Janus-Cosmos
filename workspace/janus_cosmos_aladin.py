"""Bounded, read-only CDS ingestion. Receipt is transport evidence, not a scientific verdict."""
import argparse
import csv
import hashlib
import io
import json
import math
import pathlib
import time
from datetime import datetime, timezone
from urllib.parse import urlencode
from urllib.request import Request, build_opener, HTTPRedirectHandler
from xml.etree import ElementTree as ET

MAX_BYTES = 4 * 1024 * 1024
SURVEYS = ("CDS/P/DSS2/red", "CDS/P/2MASS/K", "CDS/P/AllWISE/W1")
MOC = "https://alasky.cds.unistra.fr/MocServer/query"
FITS = "https://alasky.cds.unistra.fr/hips-image-services/hips2fits"
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/conesearch/II/246/out"

class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None

def plan(ra, dec, radius):
    if not all(math.isfinite(x) for x in (ra, dec, radius)) or not (
        0 <= ra < 360 and -90 <= dec <= 90 and 0 < radius <= 0.25
    ):
        raise ValueError("ICRS coordinates or radius outside R1 limits")
    cone = dict(RA=ra, DEC=dec, SR=radius)
    q = ("SELECT TOP 100 main_id, ra, dec, otype FROM basic WHERE "
         "CONTAINS(POINT('ICRS',ra,dec),"
         f"CIRCLE('ICRS',{ra},{dec},{radius}))=1")
    requests = [
        ("moc", MOC, dict(cone, get="record", fmt="json", MAXREC=100,
                          fields="ID,obs_title,obs_regime,hips_service_url")),
        ("simbad", SIMBAD, dict(request="doQuery", lang="adql", format="csv", query=q)),
        ("vizier_2mass", VIZIER, dict(cone, VERB=1)),
    ]
    requests += [(f"hips_{i}", FITS, dict(hips=s, ra=ra, dec=dec,
                    fov=2*radius, width=256, height=256, projection="TAN",
                    coordsys="icrs", format="fits")) for i,s in enumerate(SURVEYS)]
    return requests

def validate(kind, body):
    if kind.startswith("hips_"):
        if len(body) < 2880 or len(body)%2880 or not body.startswith(b"SIMPLE  ="):
            raise ValueError("not a FITS primary HDU stream")
        cards = [body[i:i+80] for i in range(0,min(len(body),2880*16),80)]
        if not any(c[:8] == b"END     " for c in cards):
            raise ValueError("FITS header END missing")
        return "FITS_ENVELOPE_ONLY"
    if kind == "moc":
        rows = json.loads(body)
        if not isinstance(rows,list) or not all(isinstance(r,dict) for r in rows):
            raise ValueError("unexpected MOC record format")
        return f"RECORDS_{len(rows)}"
    if kind == "simbad":
        rows = list(csv.reader(io.StringIO(body.decode("utf-8-sig"))))
        if not rows or [x.strip().lower() for x in rows[0]] != ["main_id","ra","dec","otype"]:
            raise ValueError("unexpected TAP header")
        if any(len(row)!=4 for row in rows[1:]):
            raise ValueError("invalid TAP row")
        return f"ROWS_{len(rows)-1}_CAPPED_100"
    root = ET.fromstring(body)
    if root.tag.split("}")[-1] != "VOTABLE":
        raise ValueError("not VOTable")
    if any(e.attrib.get("value","").upper() in ("ERROR","OVERFLOW") or
           e.attrib.get("name","").upper()=="ERROR" for e in root.iter()
           if e.tag.split("}")[-1]=="INFO"):
        raise ValueError("catalog error or overflow")
    if not any(e.tag.split("}")[-1]=="TABLE" for e in root.iter()):
        raise ValueError("no catalog table")
    return "VOTABLE_ENVELOPE_ONLY"

def fetch(kind, url, params):
    target = url+"?"+urlencode(params)
    row = {"source":kind,"url":target,"query":params,
           "retrieved_utc":datetime.now(timezone.utc).isoformat(),
           "status":"UNKNOWN","scientific_verdict":"HOLD"}
    start = time.monotonic()
    body = None
    try:
        with build_opener(NoRedirect()).open(Request(target,headers={
             "User-Agent":"JANUS-Cosmos-Aladin-R1/1.0 (bounded research client)"
        }),timeout=15) as res:
            row["http_status"]=res.status
            row["content_type"]=res.headers.get("Content-Type")
            candidate=res.read(MAX_BYTES+1)
        if len(candidate)>MAX_BYTES:
            raise ValueError("byte budget exceeded")
        row["sha256"]=hashlib.sha256(candidate).hexdigest()
        row["bytes"]=len(candidate)
        row["validation"]=validate(kind,candidate)
        row["status"]="TRANSPORT_VALIDATED"
        body=candidate
    except (OSError,ValueError,ET.ParseError,csv.Error) as exc:
        row["error"]=str(exc)[:300]
    row["elapsed_seconds"]=round(time.monotonic()-start,3)
    return row,body

def run(ra,dec,radius,out):
    requests=plan(ra,dec,radius)
    out=pathlib.Path(out)
    out.mkdir(parents=True,exist_ok=False)
    receipts=[]
    for i,(kind,url,params) in enumerate(requests):
        if i:
            time.sleep(1)
        row,body=fetch(kind,url,params)
        if body is not None:
            name=kind+".raw"
            (out/name).write_bytes(body)
            row["artifact"]=name
        receipts.append(row)
    packet={"schema":"JANUS.COSMOS.CDS.R1","frame":"ICRS",
        "ra_deg":ra,"dec_deg":dec,"radius_deg":radius,
        "credit_policy":"PUBLIC_READ_ONLY_NO_PAID_PROVIDER",
        "scientific_verdict":"HOLD","independence":"NOT_ESTABLISHED",
        "learning_authorized":False,"receipts":receipts}
    (out/"receipt.json").write_text(json.dumps(packet,indent=2)+"\n")
    return packet

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--ra",type=float,required=True)
    p.add_argument("--dec",type=float,required=True)
    p.add_argument("--radius",type=float,default=0.05)
    p.add_argument("--out",required=True)
    args=p.parse_args()
    packet=run(args.ra,args.dec,args.radius,args.out)
    print(json.dumps(packet,indent=2))
    return 0 if all(r["status"]=="TRANSPORT_VALIDATED" for r in packet["receipts"]) else 1

if __name__=="__main__":
    raise SystemExit(main())
