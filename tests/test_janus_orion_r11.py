import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_orion_r11 import *
class TopologyTests(unittest.TestCase):
    def test_closed(self):
        p=path([(5,5),(15,5),(15,15),(5,15),(5,5)])
        self.assertEqual(cycle_rank(p),1);self.assertEqual(len(components(p)),1)
    def test_branch(self):
        p=path([(5,5),(15,5),(15,15)])|path([(10,5),(10,10)])
        self.assertTrue(any(sum(v in p for v in neighbors(x))>=3 for x in p))
        self.assertEqual(cycle_rank(p),0)
    def test_gap(self):
        p=path([(5,5),(15,5)])-{(10,5)}
        self.assertEqual(len(components(p)),2)
        for m in METHODS:
            hit,seen,_=scan(lambda v:None if v==(10,5) else (1,1) if v in p else (0,0),m,[(5,5)],400)
            self.assertNotIn((10,5),hit)
            self.assertTrue(hit<=p)
            self.assertEqual(len(seen),400)
    def test_two_fronts(self):
        p=path([(5,10),(25,10)])
        hit,seen,sides=scan(lambda v:(1,1) if v in p else (0,0),"BIDIRECTIONAL",[(15,10)],200)
        self.assertEqual(hit,p)
        self.assertTrue(all(x>0 for x in sides))
    def test_no_false_single_channel(self):
        for m in METHODS:
            hit,seen,_=scan(lambda v:(1,0),m,[(10,10)],100)
            self.assertFalse(hit)
            self.assertEqual(len(seen),100)
    def test_common_mode_limit(self):
        hit,seen,_=scan(lambda v:(1,1),"BIDIRECTIONAL",[(10,10)],100)
        self.assertEqual(len(hit),100)
    def test_no_data(self):
        for m in METHODS:
            hit,seen,_=scan(lambda v:None,m,[],100)
            self.assertFalse(hit);self.assertEqual(len(seen),100)
    def test_motion(self):
        self.assertEqual(displacement_error((0,0),(1,1),(3,3),(4,4)),0)
        self.assertIsNone(displacement_error(None,(1,1),(3,3),(4,4)))
    def test_bounds_and_families(self):
        for i in range(120):
            for f in range(4):
                p,missing,decoy,obs,seed=make(i,f)
                self.assertIn(seed,p)
                self.assertTrue(missing<=p)
                self.assertFalse(decoy&p)
                self.assertTrue(all(0<=v<N for q in p|decoy for v in q))
if __name__=="__main__":unittest.main()
