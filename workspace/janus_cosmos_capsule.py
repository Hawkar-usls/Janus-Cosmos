"""Source-bound shared CAPSULE gate for ALADIN R2 screen packets."""
import argparse, hashlib, json, sys
from pathlib import Path
CONTRACT=Path(__file__).resolve().parents[1]/".janus/RETINA_CAPSULE_LINK.json"

def bind(shared):
    c=json.loads(CONTRACT.read_text())
    p=Path(shared).resolve()
    for name,sha in c["git_blob_sha1"].items():
        b=(p/name).read_bytes()
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=sha:
            raise ValueError("shared source mismatch")
    sys.path.insert(0,str(p))
    import topa_retina_capsule_r2 as module
    if Path(module.__file__).resolve()!=p/"topa_retina_capsule_r2.py":raise ValueError("wrong module")
    return module,c

def apply(packet,gate):
    if packet.get("schema")!="JANUS.COSMOS.ALADIN.R2":raise ValueError("wrong screen schema")
    rows=[]
    # A cross-band match is not independent evidence for physical geometry.
    for item in packet.get("candidates",[]):
        ref=item.get("reference",{})
        rows.append({"seed_band":item.get("seed_band"),"reference":ref,
            "observed_matches":item.get("other_bands_nearest",{}),
            "geometry":gate(wcs_verified=False,psf_verified=False,independent=False,medium_known=False),
            "hypotheses":["intrinsic_structure","instrument_psf","projection_or_resampling","foreground_or_diffuse_emission"],
            "technosignature":"NOT_ESTABLISHED"})
    return {"schema":"JANUS.COSMOS.CAPSULE.R2","screen_status":packet.get("status"),"source_receipt_sha256":packet.get("source_receipt_sha256"),
        "records":rows,"global_geometry":gate(wcs_verified=False,psf_verified=False,independent=False,medium_known=False),
        "coordinate_alignment_attempted":True,"independent_wcs_calibration":False,
        "scientific_verdict":"HOLD","physical_classification":"UNKNOWN","learning_authorized":False}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--shared",required=True);p.add_argument("--screen",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    module,contract=bind(a.shared)
    raw=Path(a.screen).read_bytes()
    result=apply(json.loads(raw),module.geometry_gate)
    result["screen_sha256"]=hashlib.sha256(raw).hexdigest()
    result["canonical_revision"]=contract["revision"]
    with open(a.out,"x") as f:json.dump(result,f,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in result.items() if k!="records"}|{"candidate_records":len(result["records"])}))
    return 0 if result["screen_status"]=="SCREENING_ONLY" else 1
if __name__=="__main__":raise SystemExit(main())
