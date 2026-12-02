import sys,unittest,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_orion_physarum_donor import TeroNetwork,JonesSwarm
from janus_orion_r14_physarum import run,POLICIES
from janus_orion_r14_amr import kerr,prolong,restrict,admit
class R14Tests(unittest.TestCase):
    def test_flow(self):
        net=TeroNetwork();q=net.step(0,14)
        self.assertAlmostEqual(sum(q[0]),1);self.assertAlmostEqual(sum(q[14]),-1)
        self.assertTrue(all(abs(sum(q[i]))<1e-7 for i in range(1,14)))
    def test_swarm(self):
        a=JonesSwarm();b=JonesSwarm();x=[[1.]*5 for _ in range(3)]
        self.assertEqual(a.step(x),b.step(x))
    def test_budget(self):
        for m in POLICIES:
            r=run("SHELL",3,125,m)
            self.assertLessEqual(r["queries"],125);self.assertFalse(r["physical_admission"])
    def test_donor_execution(self):
        r=run("SHELL",3,729,"FUSION")
        self.assertGreater(r["donor_flow_steps"],0)
        self.assertGreater(r["vertices"],0)
    def test_conservation(self):
        for v in (0.001,1.,100.):
            for s in (-100.,0.,100.):self.assertAlmostEqual(restrict(prolong(v,s)),v)
    def test_kerr_limits(self):
        for r in (2.,3.,10.):
            self.assertAlmostEqual(kerr(r,.2,0),48/r**6)
            self.assertAlmostEqual(kerr(r,math.pi/2,.9),48/r**6)
            self.assertAlmostEqual(kerr(r,.4,.9),kerr(r,math.pi-.4,-.9))
    def test_no_grant(self):
        self.assertFalse(admit({"metric_constraints":True,"mass_budget":0,"intergrid_convergence":True,"curvature_cells":100})["native_write"])
if __name__=="__main__":unittest.main()
