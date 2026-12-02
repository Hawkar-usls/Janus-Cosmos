import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_orion_r13 import run,choose_lane
from janus_orion_r13_curvature import curvature,exact,uniform,adaptive
class HomeostasisTests(unittest.TestCase):
    def test_exploration_without_contact(self):
        self.assertEqual(choose_lane("HOMEOSTASIS",0,0,0,5),"EXPLORE")
    def test_exploration_floor(self):
        for k in (0,4,8):self.assertEqual(choose_lane("HOMEOSTASIS",k,0,5,1),"EXPLORE")
    def test_budget(self):
        for m in ("CROSSING_ONLY","FIXED_25","HOMEOSTASIS"):
            r=run("SHELL",3,125,m)
            self.assertLessEqual(r["queries"],125);self.assertFalse(r["physical_admission"])
    def test_hidden_shell_recovery(self):
        a=run("SHELL",3,729,"CROSSING_ONLY");b=run("SHELL",3,729,"HOMEOSTASIS")
        self.assertEqual(a["vertices"],0);self.assertGreater(b["vertices"],0)
    def test_masked(self):
        r=run("GAP",2,289,"HOMEOSTASIS")
        self.assertGreater(r["leaves"].get("MASKED",0),0)
        self.assertEqual(r["topology"],"UNKNOWN_UNSTITCHED_PATCHES")
    def test_curvature(self):
        self.assertEqual(curvature(2),.75)
        self.assertAlmostEqual(exact(2,20),.299997)
        with self.assertRaises(ValueError):curvature(0)
    def test_curvature_budget(self):
        for n in (33,65,129,257):
            for f in (uniform,adaptive):
                v,q,h=f(2,20,n);self.assertEqual(q,n);self.assertGreater(h,0)
    def test_convergence(self):
        for f in (uniform,adaptive):
            errors=[abs(f(2,20,n)[0]-exact(2,20)) for n in (33,65,129,257)]
            self.assertTrue(all(b<a for a,b in zip(errors,errors[1:])))
if __name__=="__main__":unittest.main()
