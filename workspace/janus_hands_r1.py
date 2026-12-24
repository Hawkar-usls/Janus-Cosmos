#!/usr/bin/env python3
"""HANDS R1.0: descriptive diagnostics, not a native TACHYON or propagation test."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/cosmos/COSMOS-ALI-V4-FERMI-RAW-EVENT-DIAGNOSTICS-2026-10-18.json"
BLOB = "4da2dba5b0d825a81b5296f0e5d5e7e776cf94c6"

def summarize(source):
    events = source["events"]
    if len(events) < 2:
        raise ValueError("insufficient events")
    energy = [float(e["energy_MeV"]) for e in events]
    time = [float(e["after_trigger_s"]) for e in events]
    if not all(math.isfinite(v) and v > 0 for v in energy) or not all(map(math.isfinite, time)):
        raise ValueError("invalid observation")
    x = [math.log10(v) for v in energy]
    mx, my = mean(x), mean(time)
    xx, yy = [v-mx for v in x], [v-my for v in time]
    den = math.sqrt(sum(v*v for v in xx)*sum(v*v for v in yy))
    k = max(range(len(events)), key=energy.__getitem__)
    return dict(grb=source["grb"], n=len(events), pretrigger=sum(t<0 for t in time),
                min_s=min(time), max_s=max(time), max_GeV=energy[k]/1000,
                peak_time_s=time[k], r_log_energy_time=sum(a*b for a,b in zip(xx,yy))/den if den else None)

def run(path):
    raw = path.read_bytes()
    blob = hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
    if blob != BLOB:
        raise ValueError("source git blob mismatch")
    data = json.loads(raw)
    rows = [summarize(s) for s in data["sources"]]
    if sum(r["n"] for r in rows) != 175:
        raise ValueError("unexpected candidate count")
    return {"source_git_blob":blob,"observed_diagnostics":rows,"physical_admission":False,
            "native_tachyon_executed":False,"status":"DESCRIPTIVE_ONLY",
            "warning":"Trigger is not emission time; selection and exposure are not modeled."}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    args = parser.parse_args()
    print(json.dumps(run(args.source), indent=2, allow_nan=False))
