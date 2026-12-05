"""Read-only relay of daily KEY receipts; no credentials cross repositories."""
import datetime as dt, hashlib, json, pathlib, re
from urllib.request import Request,build_opener,HTTPRedirectHandler
from urllib.parse import urlsplit
class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self,*a,**k):return None
ROOT=pathlib.Path("data/cat-log/key")
BASE="https://raw.githubusercontent.com/Hawkar-usls/Janus-Demiurge/janus/key-observation-history/key-history/metabolism/"
def canon(x): return json.dumps(x,sort_keys=True,separators=(",",":"),ensure_ascii=True,allow_nan=False).encode()
def validate(raw,day):
    d=json.loads(raw); h=d.pop("receipt_sha256")
    assert hashlib.sha256(canon(d)).hexdigest()==h
    d["receipt_sha256"]=h
    assert d["task"]=="key-cat-log-daily-"+day and d["provider"]=="tavily" and d["organ"]=="CAT_LOG"
    assert d["search_attempts"]==1 and re.fullmatch(r"[0-9a-f]{40}",d["reservation"]) and d["paid_fallback"] is False
    assert d["training_admitted"] is False
    assert isinstance(d["sources"],list) and len(d["sources"])<=3
    for s in d["sources"]:
        u=urlsplit(s["url"])
        assert u.scheme=="https" and u.netloc=="arxiv.org" and not u.query and not u.fragment and s["source_status"]=="UNVERIFIED_DISCOVERY"
    return d
def main():
    ROOT.mkdir(parents=True,exist_ok=True)
    today=dt.datetime.now(dt.timezone.utc).date()
    report=[]
    for delta in (1,0):
        day=(today-dt.timedelta(days=delta)).isoformat()
        p=ROOT/("daily-"+day+".json")
        if p.exists():
            report.append({"day":day,"status":"ALREADY_STORED"});continue
        url=BASE+"key-cat-log-daily-"+day+".json"
        try:
            with build_opener(NoRedirect()).open(Request(url,headers={"User-Agent":"JANUS Cat-log read-only receipt relay"}),timeout=20) as res: raw=res.read(262145)
            if len(raw)>262144: raise ValueError("response cap")
            d=validate(raw,day)
            p.write_text(json.dumps({"source":url,"raw_sha256":hashlib.sha256(raw).hexdigest(),"receipt":d,"admission":"LITERATURE_LEADS_ONLY"},indent=2,ensure_ascii=False)+"\n")
            report.append({"day":day,"status":"IMPORTED","sources":len(d["sources"]),"meter_attribution":d.get("meter_attribution")})
        except Exception as e:
            report.append({"day":day,"status":"HOLD","error":str(e)[:180]})
    print("KEY_DAILY_RELAY "+json.dumps(report))
if __name__=="__main__": main()
