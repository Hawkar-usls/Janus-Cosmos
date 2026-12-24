"""CAPSULE laboratory motion receipt; reuse canonical RETINA motion gate."""
import argparse,json,math
from pathlib import Path
from janus_cosmos_capsule import bind

def evaluate(packet,gate):
    if packet.get("schema")!="JANUS.CAPSULE.LAB.MOTION.v1":raise ValueError("wrong schema")
    rows=packet["rows"]
    if len(rows)<2:raise ValueError("too few rows")
    t=[r["t_s"] for r in rows]
    if any(not math.isfinite(x) for x in t) or any(b<=a for a,b in zip(t,t[1:])):raise ValueError("non-monotonic timestamps")
    points=[[r["cx"],r["cy"]] for r in rows]
    widths=[r["width"] for r in rows]
    if any(not math.isfinite(v) for p in points for v in p) or any(not math.isfinite(w) or w<=0 for w in widths):raise ValueError("invalid observation")
    # Do not accept a claimed source track in this uncalibrated laboratory schema.
    hold=gate([],points,registration_status="PRELIMINARY_BACKGROUND",source_identity="UNVERIFIED")
    if hold.get("gain") is not None:raise ValueError("shared gate did not fail closed")
    return {"schema":"JANUS.COSMOS.CAPSULE.LAB.RESULT.v1","samples":len(rows),
      "centroid_endpoint_shift_px":math.dist(points[0],points[-1]),
      "width_range_px":[min(widths),max(widths)],
      "width_range_relative_to_mean":(max(widths)-min(widths))/(sum(widths)/len(widths)),
      "registration":"UNCALIBRATED","source_motion":hold,
      "physical_depth":"UNKNOWN","physical_origin":"UNKNOWN","scientific_verdict":"HOLD",
      "learning_authorized":False}

def main():
    p=argparse.ArgumentParser();p.add_argument("--shared",required=True);p.add_argument("--input",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    module,contract=bind(a.shared)
    result=evaluate(json.loads(Path(a.input).read_text()),module.motion_gain)
    result["canonical_revision"]=contract["revision"]
    with open(a.out,"x") as f:json.dump(result,f,indent=2,allow_nan=False)
    print(json.dumps(result,allow_nan=False))
if __name__=="__main__":main()
