import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_orion_r12 import search,topology,witness,METHODS,BUDGETS
from janus_orion_r11 import path
from janus_orion_r12_marching import run
class AdhesionTests(unittest.TestCase):
    def test_budget(self):
        for b in BUDGETS:
            for m in METHODS:
                hit,seen,_,t=search(lambda p:(1,1,1),[(12,12)],b,m)
                self.assertEqual(len(seen),b)
                self.assertEqual(t["global_topology"],"UNKNOWN")
    def test_missing(self):
        for m in METHODS:
            hit,seen,_,_=search(lambda p:None,[(12,12)],60,m)
            self.assertFalse(hit);self.assertEqual(len(seen),60)
    def test_common_mode(self):
        hit,_,_,_=search(lambda p:(1,1,0),[(12,12)],60,"ADAPTIVE_3OF3")
        self.assertFalse(hit)
        hit,_,_,_=search(lambda p:(1,1,1),[(12,12)],60,"ADAPTIVE_3OF3")
        self.assertEqual(len(hit),60)
    def test_radius(self):
        _,_,r,_=search(lambda p:(1,1,1) if p==(12,12) else None,[(12,12)],60,"ADAPTIVE_3OF3")
        self.assertGreater(r.get(3,0),0)
    def test_closed_unknown(self):
        p=path([(10,10),(15,10),(15,15),(10,15),(10,10)])
        t=topology(p,{v:(1,1,1) for v in p})
        self.assertEqual(t["supported_closed_components"],0)
        self.assertEqual(t["global_topology"],"UNKNOWN")
    def test_all_shared(self):
        _,_,d,obs,_,f=witness(125,0)
        self.assertEqual(f,"ALL_SHARED")
        self.assertTrue(any(obs(p)==(1,1,1) for p in d))
    def test_marching(self):
        for dim,b in [(2,81),(3,125)]:
            for method in ("UNIFORM","ADAPTIVE"):
                r=run("CIRCLE_SPHERE",dim,b,method)
                self.assertLessEqual(r["queries"],b);self.assertGreater(r["vertices"],0)
                self.assertEqual(r["topology"],"UNKNOWN_UNSTITCHED_CELL_PATCHES")
    def test_marching_missing(self):
        for method in ("UNIFORM","ADAPTIVE"):
            self.assertGreater(run("GAP",2,289,method)["masked_cells_skipped"],0)
if __name__=="__main__":unittest.main()
