import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
import janus_cosmos_autodidact as m
class R4(unittest.TestCase):
    def test_split(self):
        p=m.plan()
        self.assertEqual(len({x["pixel"] for x in p}),12)
        self.assertEqual(sum(x["split"]=="train" for x in p),8)
        self.assertEqual(sum(x["split"]=="holdout" for x in p),4)
    def test_url_bound(self):
        self.assertTrue(m.tile_url("2MASS_K",64).endswith("/Norder3/Dir0/Npix64.fits"))
        with self.assertRaises(ValueError):m.tile_url("unknown",0)
    def test_properties(self):
        self.assertEqual(m.props(b"hips_frame=equatorial\nhips_tile_format=fits jpg\nhips_order=9\nhips_tile_width=512")["width"],512)
        with self.assertRaises(ValueError):m.props(b"hips_frame=galactic")
    def test_missing_not_learning(self):
        self.assertEqual(m.fit_eval([])["status"],"HOLD_INSUFFICIENT_DATA")
    def test_holdout_not_fitted(self):
        records=[]
        for i,c in enumerate(m.plan()):
            f={"bright_fraction":i/100,"components_per_100k":i,"largest_component_fraction":0.01,"p95_robust_z":1}
            records.append({**c,"features":{s:dict(f) for s in m.SURVEYS}})
        a=m.fit_eval(records)
        for r in records:
            if r["split"]=="holdout":r["features"]["ALLWISE_W1"]["components_per_100k"]+=100
        b=m.fit_eval(records)
        self.assertEqual(a["model"],b["model"])
        self.assertNotEqual(a["mae"],b["mae"])
