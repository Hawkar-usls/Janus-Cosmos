"""Public primary reference acquisition for TACHYON OBSERVATORY; no promotion."""
import argparse,hashlib,io,json,urllib.request,zipfile
from pathlib import Path
SOURCES={
 "txs":("https://icecube.wisc.edu/data-releases/20180712_IceCube_data_from_2008_to_2017_related_to_analysis_of_TXS_0506%2B056.zip",None),
 "km3":("https://zenodo.org/records/14860165/files/uhe-event-v1.0.zip","2f0ca07c01f15413e17a2540db5538a2")
}
def main(out):
    out.mkdir(parents=True,exist_ok=True);rows=[]
    for name,(url,md5) in SOURCES.items():
        r=dict(name=name,url=url)
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"JANUS scientific reference retrieval"}),timeout=35) as h:
                raw=h.read(32*1024*1024+1)
            if not raw or len(raw)>32*1024*1024:raise ValueError("size")
            r.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),md5=hashlib.md5(raw).hexdigest())
            if md5 and md5!=r["md5"]:raise ValueError("publisher checksum")
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                files=[f for f in z.infolist() if not f.is_dir()]
                if sum(f.file_size for f in files)>128*1024*1024:raise ValueError("expansion cap")
                r["members"]=[dict(name=f.filename,bytes=f.file_size,sha256=hashlib.sha256(z.read(f)).hexdigest()) for f in files]
            (out/(name+".zip")).write_bytes(raw);r.update(status="ACQUIRED_VERIFIED_ZIP",publisher_md5_verified=bool(md5))
        except Exception as e:r.update(status="HOLD",error_type=type(e).__name__)
        rows.append(r)
    report=dict(schema="janus.orion.r115.reference.acquisition.v1",receipts=rows,physical_admission=False)
    (out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n");print(json.dumps(report),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);main(p.parse_args().out)
