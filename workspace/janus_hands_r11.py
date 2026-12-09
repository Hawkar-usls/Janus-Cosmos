"""HANDS R1.1: count-map replay and conservative timing admission.
No exposure model is implemented; no physical claims are authorized.
"""
import json
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data/cosmos/JANUS-HANDS-R1.1-AUGER-109-TABLE-2026-11-30.json"

def count_map(rows):
    if len(rows)!=109 or {r[0] for r in rows}!=set(range(1,110)):
        raise ValueError("catalog completeness/identity")
    bins=[[0]*8 for _ in range(4)]
    spectrum=[0]*5
    for ident,t,e,ra,dec in rows:
        if not all(math.isfinite(v) for v in (t,e,ra,dec)) or not (t>0 and e>0 and 0<=ra<360 and -90<=dec<=90):
            raise ValueError("invalid coordinate, energy or time")
        b=min(3,int((math.sin(math.radians(dec))+1)*2))
        bins[b][int(ra//45)]+=1
        spectrum[sum(e>=v for v in (80,100,120,150))]+=1
    return {"count":len(rows),"counts":bins,"spectrum_counts":spectrum,
            "empty_cells":sum(c==0 for row in bins for c in row),
            "physical_flux":None,"status":"COUNTS_ONLY_NO_EXPOSURE"}

def timing_gate(observation):
    # A schema/readiness firewall, not the native synthetic R1.9E.2F solver.
    required=("event_association_verified","time_frame_verified","clock_calibration_verified",
              "source_lag_independently_bounded","path_delay_bounded","independent_reference_verified",
              "selection_response_validated")
    missing=[k for k in required if observation.get(k) is not True]
    return {"status":"HOLD" if missing else "READY_FOR_NATIVE_ADAPTER_VALIDATION",
            "missing":missing,"native_executed":False,"physical_admission":False}

def main():
    d=json.loads(DATA.read_text())
    out=count_map(d["rows"])
    assert out["counts"]==d["diagnostics"]["bins_sin_dec_ascending"]
    assert out["spectrum_counts"]==d["diagnostics"]["energy_counts"]
    out["timing_gate"]=timing_gate({})
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=="__main__":
    main()
