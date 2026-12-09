import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_hands_orion import track,exam
from janus_hands_r15 import build
from janus_hands_r14 import boundary
class OrionTests(unittest.TestCase):
    def test_missing(self):
        for m in ("global","orion"):
            p,q=track(lambda x,y:None,m,n=10)
            self.assertTrue(all(v is None for v in p));self.assertLessEqual(q,80)
    def test_flat(self):
        for m in ("global","orion"):
            p,q=track(lambda x,y:1.,m,n=10)
            self.assertTrue(all(v is None for v in p));self.assertLessEqual(q,80)
    def test_midpoint_missing(self):
        for m in ("global","orion"):
            p,q=track(lambda x,y:None if abs(y)<.01 else y,m,n=1)
            self.assertEqual(p,[None])
    def test_simple_boundary(self):
        for m in ("global","orion"):
            p,q=track(lambda x,y:y-.2*x,m,n=50)
            self.assertTrue(all(v is not None and abs(v-.02*k)<.1 for k,v in enumerate(p)))
            self.assertLessEqual(q,400)
    def test_cube(self):
        rows=[(boundary(2010),10,20,1,0),(boundary(2010),19,20,1,0),(boundary(2011),80,20,46,-45)]
        c=build(rows);self.assertEqual(sum(v["n"] for v in c),3);self.assertEqual(len(c),2)
        self.assertTrue(all(v["distance_Mpc"] is None for v in c))
    def test_frozen_exam(self):
        r=exam();self.assertEqual(r["cases"],120);self.assertFalse(r["physical_admission"])
        self.assertEqual(r["flat_false_points"],{"global":0,"orion":0})
        self.assertEqual(r["missing_false_points"],{"global":0,"orion":0})
        for t in r["totals"].values():self.assertLessEqual(t["queries"],800)
if __name__=="__main__":unittest.main()
