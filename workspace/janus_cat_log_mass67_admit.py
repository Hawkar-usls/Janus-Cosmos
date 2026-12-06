"""Import hash-checked mass evidence; preserve training artifacts without promotion."""
import pathlib,json,hashlib,shutil
import numpy as np
from astropy.io import ascii
from sklearn.ensemble import IsolationForest
from sklearn.metrics import roc_auc_score
import joblib
import janus_cat_log as cat
ROOT=cat.ROOT
BATCH="batch67-20261206"
OUT=ROOT/"mass"/BATCH
SRC=pathlib.Path("/tmp/mass67")
GEO=pathlib.Path("/tmp/geo67")
def copy_exact(src,dst):
    raw=src.read_bytes()
    if dst.exists():
        if dst.read_bytes()!=raw:raise ValueError("refuse overwrite "+str(dst))
    else:
        dst.parent.mkdir(parents=True,exist_ok=True);dst.write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()
def main():
    receipt=OUT/"admission.json"
    if receipt.exists():
        print("MASS_IMPORT_REPLAY_SUPPRESSED");return
    src=SRC/"data/cat-log"
    mass=json.loads((src/"mass"/BATCH/"summary.json").read_text())
    assert mass["run_id"]=="47585117695" and mass["rows"]==41084 and mass["queued"]==19
    queue=src/"queue"/(BATCH+"-r2.json")
    q=json.loads(queue.read_text());assert len(q["candidates"])==19
    assert len({cat.identity(r) for r in q["candidates"]})==19
    for f in mass["fields"]:
        if "evidence" not in f:continue
        path=pathlib.Path(f["evidence"]["path"])
        assert path.parent==ROOT/"evidence"
        raw=src/"evidence"/path.name
        assert hashlib.sha256(raw.read_bytes()).hexdigest()==f["evidence"]["sha256"]==path.stem
        copy_exact(raw,path)
    for r in q["candidates"]:
        ident=cat.identity(r)
        rel=pathlib.Path("mass")/BATCH/"candidates"/(ident+".json")
        obj=json.loads((src/rel).read_text())
        assert obj["id"]==ident and obj["artificial_origin_claim"] is False
        assert [obj["coordinates"]["ra_deg"],obj["coordinates"]["dec_deg"]]==[r["ra"],r["dec"]]
        copy_exact(src/rel,ROOT/rel)
    copy_exact(queue,ROOT/"queue"/queue.name)
    copy_exact(src/"mass"/BATCH/"summary.json",OUT/"summary.json")
    geo=GEO/"data/cat-log/mass"/BATCH/"geometry-learning.json"
    gd=json.loads(geo.read_text())
    assert gd["train_sky_group"]=="J203455" and gd["heldout_sky_group"]=="J203635"
    model=GEO/"mass67-models/geometry_injection.joblib"
    assert hashlib.sha256(model.read_bytes()).hexdigest()==gd["model_sha256"]
    copy_exact(geo,OUT/"geometry-learning.json")
    copy_exact(model,OUT/"research-models/geometry_injection.joblib")
    models=[]
    for band_count in (2,3):
        bins={"train":[],"dev":[],"test":[]};seen=set()
        for f in mass["fields"]:
            if "evidence" not in f:continue
            t=ascii.read(f["evidence"]["path"],format="ipac")
            for r in t:
                try:
                    ident=str(r["designation"])
                    if ident in seen:continue
                    if str(r["cc_flags"]).strip()!="0000" or int(r["nb"])!=1 or int(r["na"])!=0 or int(r["ext_flg"])!=0:continue
                    if float(r["w2snr"])<10 or (band_count==3 and float(r["w3snr"])<5):continue
                    a,b=float(r["w1mpro"]),float(r["w2mpro"])
                    v=[a,a-b] if band_count==2 else [a,a-b,b-float(r["w3mpro"])]
                    if not np.isfinite(v).all():continue
                    seen.add(ident);bins[f["split"]].append(v)
                except (ValueError,TypeError,KeyError,OverflowError):continue
        d={"bands":band_count,"sample_counts":{k:len(v) for k,v in bins.items()},"scientific_status":"HOLD"}
        if min(map(len,bins.values()))>=30:
            model=IsolationForest(n_estimators=160,random_state=67,n_jobs=2).fit(np.array(bins["train"]))
            score=lambda a:-model.score_samples(np.array(a))
            threshold=float(np.quantile(score(bins["dev"]),.99));real=np.array(bins["test"])
            modified=real.copy();modified[:,-1]+=2
            a,b=score(real),score(modified)
            dst=OUT/"research-models"/("novelty-w"+str(band_count)+".joblib")
            dst.parent.mkdir(exist_ok=True);joblib.dump(model,dst)
            d.update(status="TRAINED_REFERENCE_NOVELTY",model_sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),dev_threshold=threshold,heldout_reference_flag_rate=float(np.mean(a>threshold)),injected_red_color_recall=float(np.mean(b>threshold)),injected_vs_reference_auroc=float(roc_auc_score(np.r_[np.zeros(len(a)),np.ones(len(b))],np.r_[a,b])),note="W1 SNR not provided by original field query; reference sample catalog-selected not physical labels; synthetic color test only.")
            scored=[]
            for row in q["candidates"]:
                p=row["photometry"];x,y=p["w1mpro"],p["w2mpro"];v=[x,x-y] if band_count==2 else [x,x-y,y-p["w3mpro"]]
                scored.append({"id":cat.identity(row),"score":float(score([v])[0]),"physical_class":"UNKNOWN","in_sample_possible":row["origin"]["split"]=="train"})
            for path in sorted((ROOT/"findings").glob("allwise-*.json")):
                try:
                    obj=json.loads(path.read_text());p=obj["history"][-1]["observed_photometry"];x,y=p["w1mpro"],p["w2mpro"];v=[x,x-y] if band_count==2 else [x,x-y,y-p["w3mpro"]]
                    scored.append({"id":obj["id"],"score":float(score([v])[0]),"physical_class":"UNKNOWN","seen_in_reference_fields":obj["designation"] in seen})
                except (KeyError,ValueError,TypeError):continue
            cat.write(OUT/("shadow-scores-w"+str(band_count)+".json"),scored)
        else:d["status"]="HOLD_INSUFFICIENT_SPLIT"
        models.append(d)
    report={"schema":"janus.cat-log.mass67.admission.v1","source_run":47585117695,"mass_rows":41084,"queued":19,"geometry_model":"RESEARCH_ONLY","four_band_model":"HOLD_INSUFFICIENT_FIELD_SPLIT","alternate_models":models,"scientific_status":"HOLD","new_findings_crossmatch":"QUEUED","raw_evidence_preserved":True}
    cat.write(receipt,report)
    print("MASS_ADMISSION "+json.dumps(report))
if __name__=="__main__":main()
