import importlib.util
import pathlib
import unittest
from unittest.mock import patch
import tempfile
import hashlib

spec=importlib.util.spec_from_file_location("aladin",pathlib.Path(__file__).resolve().parents[1]/"workspace/janus_cosmos_aladin.py")
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

class TestAladin(unittest.TestCase):
    def test_bounds(self):
        for args in [(360,0,.1),(0,91,.1),(0,0,0),(0,0,.3),(float("nan"),0,.1)]:
            with self.subTest(args=args),self.assertRaises(ValueError):
                m.plan(*args)
    def test_budget(self):
        p=m.plan(10.684,41.269,.05)
        self.assertEqual(len(p),6)
        self.assertEqual(len(set(x[0] for x in p)),6)
        self.assertTrue(all(x[1].startswith("https://") for x in p))
        self.assertEqual(p[3][2]["width"],256)
    def test_catalogs(self):
        self.assertEqual(m.validate("simbad",b"main_id,ra,dec,otype\n"),"ROWS_0_CAPPED_100")
        self.assertEqual(m.validate("moc",b"[]"),"RECORDS_0")
        self.assertEqual(m.validate("vizier_2mass",b"<VOTABLE><RESOURCE><TABLE/></RESOURCE></VOTABLE>"),"VOTABLE_ENVELOPE_ONLY")
    def test_bad_payload(self):
        for kind in ("simbad","moc","vizier_2mass","hips_0"):
            with self.subTest(kind=kind),self.assertRaises((ValueError,m.ET.ParseError)):
                m.validate(kind,b"<html>outage</html>")
    def test_votable_error(self):
        with self.assertRaises(ValueError):
            m.validate("vizier_2mass",b'<VOTABLE><INFO value="ERROR"/><TABLE/></VOTABLE>')
    def test_fits(self):
        body=b"SIMPLE  ="+b" "*71+b"END     "+b" "*72
        body=body.ljust(2880,b" ")
        self.assertEqual(m.validate("hips_0",body),"FITS_ENVELOPE_ONLY")
    def test_unknown_preserved(self):
        with patch.object(m,"build_opener",side_effect=OSError("offline")):
            r,b=m.fetch("moc",m.MOC,{})
        self.assertEqual(r["status"],"UNKNOWN")
        self.assertEqual(r["scientific_verdict"],"HOLD")
        self.assertIsNone(b)
    def test_receipt_never_promotes(self):
        with tempfile.TemporaryDirectory() as root,patch.object(m,"fetch",return_value=({"status":"UNKNOWN"},None)),patch.object(m.time,"sleep"):
            p=m.run(0,0,.01,pathlib.Path(root)/"new")
            self.assertEqual(p["scientific_verdict"],"HOLD")
            self.assertFalse(p["learning_authorized"])
            self.assertEqual(len(p["receipts"]),6)
            with self.assertRaises(FileExistsError):
                m.run(0,0,.01,pathlib.Path(root)/"new")

if __name__=="__main__":
    unittest.main()
