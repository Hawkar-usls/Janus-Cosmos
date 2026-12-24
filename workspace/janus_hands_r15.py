"""HANDS tomography: real measured sky-time-energy counts; distance remains unknown."""
import argparse,json,math
from collections import Counter
from pathlib import Path
from janus_hands_r14 import events,year
from janus_hands_orion import exam
def build(rows):
    counts=Counter()
    for t,e,theta,ra,dec in rows:
        band=min(3,int((math.sin(math.radians(dec))+1)*2))
        energy=sum(e>=q for q in (20,40,80,160))
        counts[(year(t),band,int(ra//45),energy)]+=1
    return [{"year":y,"sin_dec_band":b,"ra_bin":a,"energy_bin":e,"n":n,"distance_Mpc":None,
             "distance_status":"UNIDENTIFIED","kind":"ARRIVAL_DIRECTION_COUNT"} for (y,b,a,e),n in sorted(counts.items())]
def main():
    p=argparse.ArgumentParser();p.add_argument("--summary",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True);rows,audit=events(a.summary);cube=build(rows)
    assert sum(r["n"] for r in cube)==audit["selected"]
    result={"schema":"janus.hands.r15.tomography.v1","audit":audit,"axes":["ra","dec","distance_unknown","arrival_year","energy"],"energy_edges_EeV":[10,20,40,80,160,None],
            "occupied_cells":len(cube),"cells":cube,"missing_cells":"NOT_IMPUTED; omitted sparse cells are not calibrated zero flux",
            "native_tachyon_executed":False,"native_retina_executed":False,"physical_admission":False}
    (a.out/"tomography.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    r=exam();(a.out/"orion.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k!="cells"}))
    print(json.dumps({k:v for k,v in r.items() if k!="per_case"}))
if __name__=="__main__":main()
