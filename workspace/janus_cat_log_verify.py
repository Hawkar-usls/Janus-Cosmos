"""Independent ledger replay: no imports from writer, no network."""
import hashlib,json,math,pathlib
root=pathlib.Path("data/cat-log")
def check(cond,msg):
    if not cond: raise AssertionError(msg)
def digest(path): return hashlib.sha256(path.read_bytes()).hexdigest()
files=list((root/"findings").glob("*.json"))
check(len(files)>=4,"missing historical findings")
events=set(); checks=0
for f in files:
    obj=json.loads(f.read_text()); c=obj["coordinates"]
    check(obj["id"]==f.stem,"identity path mismatch")
    check(c["frame"]=="ICRS" and math.isfinite(c["ra_deg"]) and math.isfinite(c["dec_deg"]) and 0<=c["ra_deg"]<360 and -90<=c["dec_deg"]<=90,"invalid coordinates")
    check(obj["artificial_origin_claim"] is False and obj["discovery_claim"] is False,"claim promotion")
    for e in obj["history"]:
        check(e["event_id"] not in events,"duplicate event")
        events.add(e["event_id"])
        for q in e["catalog_checks"]:
            check(q["state"] in ("UNKNOWN","POSITIONAL_MATCH","NO_MATCH_WITHIN_RADIUS"),"unknown state")
            if q["state"]!="UNKNOWN":
                check("sha256" in q,"missing response hash")
            if "sha256" in q:
                p=root/"evidence"/(q["sha256"]+".txt")
                check(p.is_file() and digest(p)==q["sha256"],"missing or altered catalog bytes")
                checks+=1
        if "evidence" in e.get("origin",{}):
            sha=e["origin"]["evidence"]["sha256"];p=root/"evidence"/(sha+".txt")
            check(p.is_file() and digest(p)==sha,"missing raw source field")
for p in (root/"evidence").glob("*.txt"): check(digest(p)==p.stem,"raw evidence hash mismatch")
print(json.dumps({"ledger_replay":"PASS","findings":len(files),"events":len(events),"catalog_evidence_checks":checks,"raw_files":len(list((root/"evidence").glob("*.txt")))}))
