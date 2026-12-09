import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_hands_r14 import boundary,year,bracket,annual_exposure,geometry
class AnnualTests(unittest.TestCase):
    def test_gps(self):
        self.assertEqual(boundary(2014),1072569616)
        self.assertEqual(year(boundary(2017)-1),2016)
        self.assertEqual(year(boundary(2017)),2017)
    def test_leap(self):
        self.assertEqual(boundary(2017)-boundary(2016),366*86400+1)
    def test_bracket(self):
        self.assertEqual(bracket(5,[0,10],[2,8]),[2,8])
        self.assertEqual(bracket(10,[0,10],[2,8]),[8,8])
        self.assertIsNone(bracket(11,[0,10],[2,8]))
    def test_exposure(self):
        a,b=boundary(2010),boundary(2011)
        self.assertEqual(annual_exposure(2010,[a-1,a+1,b-1,b+1],[10,12,30,33]),[18,23])
        self.assertIsNone(annual_exposure(2010,[a+1,b+1],[12,33]))
    def test_geometry(self):
        w=geometry();self.assertAlmostEqual(sum(w),1);self.assertEqual(w[3],0)
        self.assertGreater(w[0],w[2])
if __name__=="__main__":unittest.main()
