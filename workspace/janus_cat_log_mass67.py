"""Mass archival scan and empirical photometric novelty training, no provider credits."""
import json, pathlib, hashlib, os, math, datetime
import numpy as np
from astropy.io import ascii
from sklearn.ensemble import IsolationForest
from sklearn.metrics import roc_auc_score
import joblib
import janus_cat_log as cat
ROOT=cat.ROOT
BATCH="batch67-20261206"
OUT=ROOT/"mass"/BATCH
OUT.mkdir(parents=True,exist_ok=True)
FIELDS=12
COLS=["w1mpro","w2mpro","w3mpro","w4mpro","w2snr","w3snr","w4snr","w4nm","w4m"]
def features(p):
    a,b,c,d=[float(p[k]) for k in COLS[:4]]
    v=[a,b,a-b,b-c,c-d]
    if not np.isfinite(v).all(): raise ValueError("invalid features")
    return v
def field_records(origin):
    p=pathlib.Path(origin["evidence"]["path"])
    assert hashlib.sha256(p.read_bytes()).hexdigest()==origin["evidence"]["sha256"]
    t=ascii.read(str(p),format="ipac")
    out=[]
    for r in t:
        try:
            phot={k:float(r[k]) for k in COLS}
            if not all(np.isfinite(list(phot.values()))): continue
            if min(phot[k] for k in ("w2snr","w3snr","w4snr"))<5: continue
            if str(r["cc_flags"]).strip()!="0000" or int(r["nb"])!=1 or int(r["na"])!=0 or int(r["ext_flg"])!=0: continue
            if phot["w4nm"]<2: continue
            out.append((str(r["designation"]),features(phot)))
        except (ValueError,TypeError,KeyError,OverflowError): continue
    return out
def main():
    fields=[];queued={};train=[];dev=[];test=[];seen=set()
    # Freeze the split before acquisition; no train/test source overlap.
    for i in range(FIELDS):
        split="train" if i<8 else "dev" if i<10 else "test"
        try:
            rows,origin=cat.scan(ROOT,BATCH+"-"+str(i))
            origin.update(kind="IRSA_mass67",field_index=i,split=split)
            controls=field_records(origin)
            fields.append(origin|{"eligible_control_rows":len(controls)})
            bucket={"train":train,"dev":dev,"test":test}[split]
            for ident,x in controls:
                if ident not in seen: seen.add(ident);bucket.append(x)
            for r in rows: queued.setdefault(cat.identity(r),dict(r,origin=origin))
            print("MASS_FIELD",i,origin["rows"],len(rows),len(controls),flush=True)
        except Exception as e:
            fields.append({"field_index":i,"split":split,"status":"UNKNOWN","error":repr(e)})
            print("MASS_FIELD_HOLD",i,type(e).__name__,flush=True)
    # Store every passing candidate separately; crossmatch not inferred from queue.
    q=ROOT/"queue"/(BATCH+"-r2.json")
    cat.write(q,{"schema":"janus.cat-log.queue.v2","day":"2026-12-06","fields":fields,"candidates":list(queued.values()),"scientific_claim":False})
    # All selected coordinates retained in individual pre-identification JSONs.
    for ident,row in queued.items():
        cat.write(OUT/"candidates"/(ident+".json"),{"schema":"janus.cat-log.mass-candidate.v1","id":ident,"coordinates":{"frame":"ICRS","ra_deg":row["ra"],"dec_deg":row["dec"]},"photometry":row["photometry"],"reason":row["reason"],"origin":row["origin"],"catalog_state":"ALLWISE_REGISTERED__CROSSMATCH_PENDING","artificial_origin_claim":False})
    report={"batch":BATCH,"run_id":os.environ.get("GITHUB_RUN_ID"),"fields":fields,"rows":sum(x.get("rows",0) for x in fields),"queued":len(queued),"training":{"train":len(train),"dev":len(dev),"test":len(test)},"paid_provider_calls":0,"scientific_status":"HOLD"}
    if min(len(train),len(dev),len(test))>=30:
        model=IsolationForest(n_estimators=160,random_state=67,contamination="auto",n_jobs=2).fit(np.array(train))
        score=lambda x:-model.score_samples(np.array(x))
        threshold=float(np.quantile(score(dev),.99))
        real=np.array(test); modified=real.copy()
        # Inject a fixed red W4 excess (color c-d +3 mag), not physical structure.
        modified[:,4]+=3
        a=score(real);b=score(modified)
        report["training"].update(status="FITTED_EMPIRICAL_NOVELTY_MODEL",features=["W1","W2","W1-W2","W2-W3","W3-W4"],dev_99_threshold=threshold,test_reference_flag_rate=float(np.mean(a>threshold)),synthetic_W4_excess_recall=float(np.mean(b>threshold)),synthetic_vs_reference_auroc=float(roc_auc_score(np.r_[np.zeros(len(a)),np.ones(len(b))],np.r_[a,b])),note="Catalog-selected real reference population, not confirmed natural labels. Synthetic photometry perturbation, not technosignature sensitivity.")
        p=pathlib.Path("mass67-models");p.mkdir(exist_ok=True)
        joblib.dump(model,p/"photometric_novelty.joblib")
        report["training"]["model_sha256"]=hashlib.sha256((p/"photometric_novelty.joblib").read_bytes()).hexdigest()
        ranks=[]
        for ident,row in queued.items():
            ranks.append({"id":ident,"score":float(score([features(row["photometry"])])[0]),"physical_class":"UNKNOWN","in_sample_possible":row["origin"]["split"]=="train"})
        ranks.sort(key=lambda x:x["score"],reverse=True)
        cat.write(OUT/"novelty-ranking.json",ranks)
        # Existing findings excluded from fit except possible field coincidence; explicit IDs tracked.
        existing=[]
        for p0 in sorted((ROOT/"findings").glob("allwise-*.json")):
            try:
                obj=json.loads(p0.read_text());phot=obj["history"][-1]["observed_photometry"]
                existing.append({"id":obj["id"],"score":float(score([features(phot)])[0]),"physical_class":"UNKNOWN","seen_in_reference_fields":obj["designation"] in seen})
            except Exception as e: existing.append({"id":p0.stem,"status":"HOLD","error":type(e).__name__})
        cat.write(OUT/"existing-findings-novelty.json",existing)
    else: report["training"]["status"]="HOLD_INSUFFICIENT_FIELD_SPLIT"
    cat.write(OUT/"summary.json",report)
    print("MASS_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="fields"}))
if __name__=="__main__":main()
