"""Natural-class supervised reference, SDSS spectra matched to WISE All-Sky.
Different sky zones; ambiguous associations removed; no artificial class.
"""
import csv,io,json,hashlib,pathlib,time
from urllib.request import Request,urlopen
from urllib.parse import urlencode
import numpy as np
from astropy.coordinates import SkyCoord
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score,confusion_matrix
import joblib
ROOT=pathlib.Path("data/cat-log/mass/batch67-20261206")
p=ROOT/"spectroscopic";p.mkdir(parents=True,exist_ok=True)
base="https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
classes=["STAR","GALAXY","QSO"]
report={"source":"SDSS DR17 SpecObj spectroscopy x WISE_allsky","groups":[],"scientific_status":"HOLD","claim":"Natural class classifier only; All-Sky to AllWISE transfer is not validated."}
def feat(w):
    a,b,c,d=map(float,w);return [a,b,a-b,b-c,c-d]
sets={"train":[],"test":[]}
for group,lo,hi in [("train",120,180),("test",200,250)]:
    for label in classes:
        q=f"""SELECT TOP 600 s.specobjid, s.class AS label, s.ra AS sra, s.dec AS sdec, w.cntr AS wid, w.ra AS wra, w.dec AS wdec, w.w1mpro AS w1, w.w2mpro AS w2, w.w3mpro AS w3, w.w4mpro AS w4, w.w1snr AS sn1, w.w2snr AS sn2, w.w3snr AS sn3, w.w4snr AS sn4 FROM SpecObj AS s JOIN wise_xmatch AS x ON s.bestobjid=x.sdss_objid JOIN wise_allsky AS w ON x.wise_cntr=w.cntr WHERE s.class='{label}' AND s.zWarning=0 AND s.ra BETWEEN {lo} AND {hi} AND w.w1snr>=5 AND w.w2snr>=5 AND w.w3snr>=5 AND w.w4snr>=5 ORDER BY s.specobjid"""
        url=base+"?"+urlencode({"cmd":q,"format":"csv"})
        rec={"group":group,"class":label,"query":q,"status":"HOLD"}
        try:
            with urlopen(Request(url,headers={"User-Agent":"JANUS astronomy research"}),timeout=45) as r: raw=r.read(2_000_001)
            if len(raw)>2_000_000:raise ValueError("response cap")
            name=f"{group}-{label}.csv";(p/name).write_bytes(raw)
            rec.update(sha256=hashlib.sha256(raw).hexdigest(),file=name)
            lines=raw.decode("utf-8-sig").splitlines()
            lines=[l for l in lines if not l.startswith("#")]
            reader=csv.DictReader(lines)
            if not set(["specobjid","label","sra","sdec","wid","wra","wdec","w1","w2","w3","w4","sn1","sn2","sn3","sn4"])<=set(reader.fieldnames or []): raise ValueError("unexpected SDSS schema")
            rows=list(reader);seen=set();valid=[]
            for x in rows:
                if x["label"].strip()!=label: raise ValueError("label mismatch")
                if not all(float(x[k])>=5 for k in ("sn1","sn2","sn3","sn4")): continue
                c1=SkyCoord(float(x["sra"]),float(x["sdec"]),unit="deg");c2=SkyCoord(float(x["wra"]),float(x["wdec"]),unit="deg")
                if c1.separation(c2).arcsec>1.5:continue
                if x["wid"] in seen:continue
                seen.add(x["wid"]);v=feat([x[k] for k in ("w1","w2","w3","w4")])
                if np.isfinite(v).all(): valid.append((x["wid"],label,v))
            sets[group]+=valid
            rec.update(status="VALIDATED",rows=len(rows),eligible=len(valid))
        except Exception as e:rec["error"]=repr(e)
        report["groups"].append(rec);print("SPECTRO_GROUP "+json.dumps(rec),flush=True);time.sleep(1)
# Drop repeated or conflicting WISE identities across all sampled rows.
from collections import Counter
counts=Counter(x[0] for rows in sets.values() for x in rows)
sets={k:[x for x in rows if counts[x[0]]==1] for k,rows in sets.items()}
n={g:{label:sum(x[1]==label for x in rows) for label in classes} for g,rows in sets.items()};report["counts"]=n
if min(v for group in n.values() for v in group.values())>=15:
    train,test=sets["train"],sets["test"]
    m=RandomForestClassifier(n_estimators=160,max_depth=10,random_state=67,class_weight="balanced",n_jobs=2).fit([x[2] for x in train],[x[1] for x in train])
    y=[x[1] for x in test];pred=m.predict([x[2] for x in test])
    report.update(status="TRAINED",balanced_accuracy=float(balanced_accuracy_score(y,pred)),confusion=confusion_matrix(y,pred,labels=classes).tolist(),class_order=classes)
    md=pathlib.Path("mass67-models");md.mkdir(exist_ok=True);joblib.dump(m,md/"natural_class.joblib");report["model_sha256"]=hashlib.sha256((md/"natural_class.joblib").read_bytes()).hexdigest()
    # Shadow scores only; cannot establish physical class on AllWISE sources.
    scores=[]
    for f in sorted(pathlib.Path("data/cat-log/findings").glob("allwise-*.json")):
        try:
            obj=json.loads(f.read_text());v=obj["history"][-1]["observed_photometry"];x=feat([v[k] for k in ("w1mpro","w2mpro","w3mpro","w4mpro")])
            scores.append({"id":obj["id"],"relative_model_scores":dict(zip(m.classes_,m.predict_proba([x])[0].tolist())),"physical_class":"UNKNOWN","transfer":"UNVALIDATED_ALLWISE"})
        except Exception:continue
    report["shadow_scores"]=scores
else:report["status"]="HOLD_INSUFFICIENT_LABELS"
(ROOT/"spectroscopic-learning.json").write_text(json.dumps(report,indent=2)+"\n")
print("SPECTRO_SUMMARY "+json.dumps({k:v for k,v in report.items() if k not in ("groups","shadow_scores")}))
