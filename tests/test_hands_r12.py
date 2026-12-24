import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_hands_r12 import grid,statistics,analyze

class ContrastTests(unittest.TestCase):
    def test_hot(self):
        r=analyze([(1,-60)]*80,trials=255)
        self.assertEqual(r["largest"][0]["kind"],"HOT")
        self.assertLess(r["global_p_mc"],.05)
    def test_cold(self):
        rows=[(45*j+1,-60) for j in range(1,8) for _ in range(80)]
        r=analyze(rows,trials=255)
        self.assertEqual(r["largest"][0]["kind"],"COLD")
        self.assertLess(r["global_p_mc"],.05)
    def test_balanced(self):
        r=analyze([(45*j+1,-60) for j in range(8) for _ in range(10)],trials=255)
        self.assertEqual(r["global_p_mc"],1)
        self.assertEqual(r["empty_band_indices"],[1,2,3])
    def test_empty(self):
        self.assertEqual(analyze([])["status"],"NO_DATA")
    def test_edges_wrap(self):
        x=statistics([[10,0,0,0,0,0,0,0]])
        self.assertEqual(next(r["count"] for r in x if r["kind"]=="EDGE" and r["ra_bin"]==7),-10)
    def test_invalid(self):
        with self.assertRaises(ValueError):grid([(360,0)])
    def test_no_authority(self):
        r=analyze([(1,1)]*10,trials=31)
        self.assertFalse(r["physical_admission"])
        self.assertFalse(r["native_tachyon_executed"])
if __name__=="__main__":unittest.main()
