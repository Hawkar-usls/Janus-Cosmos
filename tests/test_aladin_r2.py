import unittest
import importlib.util
from pathlib import Path
import tempfile
import hashlib
import numpy as np
from astropy.wcs import WCS
from astropy.io import fits
from io import BytesIO

spec=importlib.util.spec_from_file_location("r2",Path(__file__).resolve().parents[1]/"workspace/janus_cosmos_aladin_r2.py")
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

def wcs(dx=0):
    w=WCS(naxis=2)
    w.wcs.crpix=[32+dx,32]
    w.wcs.cdelt=[-1/3600,1/3600]
    w.wcs.crval=[10,20]
    w.wcs.ctype=["RA---TAN","DEC--TAN"]
    return w

class TestAladinR2(unittest.TestCase):
    def test_alignment_shift(self):
        y,x=np.indices((64,64))
        a=np.exp(-((x-35)**2+(y-31)**2)/4)
        b=m.align(a,wcs(4),wcs(),a.shape)
        self.assertEqual(np.unravel_index(np.nanargmax(b),b.shape),(31,31))
        self.assertTrue(np.isnan(b[:,-1]).all())
    def test_features_and_centroid(self):
        a=np.random.default_rng(4).normal(size=(64,64))
        a[29:34,29:34]+=25
        f,s=m.features(a,wcs())
        self.assertEqual(s,"SCREENED")
        self.assertEqual(len(f),1)
        self.assertGreaterEqual(f[0]["area_pixels"],25)
        self.assertLess(abs(f[0]["ra_deg"]-10),.001)
    def test_blank_and_missing(self):
        self.assertEqual(m.features(np.zeros((64,64)),wcs())[1],"UNINFORMATIVE_BACKGROUND")
        self.assertEqual(m.features(np.full((64,64),np.nan),wcs())[1],"INSUFFICIENT_COVERAGE")
    def test_catalog_nearest_wrap(self):
        q=m.nearest({"ra_deg":359.999,"dec_deg":0},[{"ra_deg":.001,"dec_deg":0},{"ra_deg":30,"dec_deg":0}])
        self.assertAlmostEqual(q["separation_arcsec"],7.2,places=4)
        self.assertIsNone(m.nearest({"ra_deg":0,"dec_deg":0},[]))
    def test_fits_wcs(self):
        b=BytesIO()
        fits.PrimaryHDU(np.ones((64,64)),header=wcs().to_header()).writeto(b)
        a,w,meta=m.load_image(b.getvalue())
        self.assertEqual(a.shape,(64,64))
        self.assertTrue(w.has_celestial)
    def test_ir_only_seeding(self):
        f={"ra_deg":10,"dec_deg":20}
        c=m.screen_candidates({"DSS2_RED":[],"2MASS_K":[f],"ALLWISE_W1":[f]},[])
        self.assertEqual(len(c),2)
        self.assertEqual({x["seed_band"] for x in c},{"2MASS_K","ALLWISE_W1"})
        self.assertTrue(all(x["coincidences_within_10_arcsec"]==1 for x in c))
        self.assertTrue(all(x["scientific_verdict"]=="HOLD" and not x["technosignature"] for x in c))
    def test_hash_gate(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/"a.raw").write_bytes(b"a")
            r={"artifact":"a.raw","status":"TRANSPORT_VALIDATED","bytes":1,"sha256":hashlib.sha256(b"a").hexdigest()}
            self.assertEqual(m.read_bound(p,r,"a.raw"),b"a")
            (p/"a.raw").write_bytes(b"b")
            with self.assertRaises(ValueError):m.read_bound(p,r,"a.raw")

if __name__=="__main__":unittest.main()
