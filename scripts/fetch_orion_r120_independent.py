"""Acquire public testdata, inspect independent ROOT file schema, do not assert calibration."""
import hashlib,json,urllib.request
from pathlib import Path
import uproot
BASE="https://raw.githubusercontent.com/KM3NeT/km3net-testdata/270402f8978561c3f066da03c679caa2e1dce823/km3net_testdata/data/"
FILES=["online/KM3NeT_00000267_00025291_L1.root","online/KM3NeT_00000267_00025291_SN.root","online/km3net_online.root","offline/km3net_offline.root","detx/km3net_offline.detx"]
out=Path("/tmp/orion-r120-independent");out.mkdir(parents=True,exist_ok=True)
rows=[]
for name in FILES:
    row={"file":name,"url":BASE+name}
    try:
        with urllib.request.urlopen(urllib.request.Request(BASE+name,headers={"User-Agent":"JANUS research"}),timeout=30) as r:
            b=r.read(64*1024*1024+1)
        if not b or len(b)>64*1024*1024:raise ValueError("size")
        row.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        p=out/Path(name).name
        if name.endswith(".root"):
            if b[:4]!=b"root":raise ValueError("not ROOT")
            p.write_bytes(b)
            with uproot.open(p) as root:
                row["classes"]=root.classnames()
                row["trees"]=[dict(key=k,entries=int(root[k].num_entries),branches=root[k].keys()[:100]) for k in root.keys() if hasattr(root[k],"num_entries")]
        else:
            if len(b)<100 or b.startswith(b"version https://git-lfs"):raise ValueError("invalid geometry")
            p.write_bytes(b)
        row["status"]="ACQUIRED_SCHEMA_ONLY"
    except Exception as e:row.update(status="HOLD",error_type=type(e).__name__)
    rows.append(row)
report=dict(schema="janus.orion.r120.independent.acquisition.v1",rows=rows,physical_admission=False,independent_event_exam=False,scope="Root schema inspection only. Run-specific geometry, timing validity and event truth must be checked separately.")
(out/"result.json").write_text(json.dumps(report,indent=2)+"\n");print(json.dumps(report),flush=True)
