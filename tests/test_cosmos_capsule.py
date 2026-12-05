import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
import janus_cosmos_capsule as m
class CapsuleCosmos(unittest.TestCase):
    def gate(self,**kwargs):
        self.assertFalse(any(kwargs.values()))
        return {"status":"HOLD","origin_authority":False}
    def test_no_promotion(self):
        p={"schema":"JANUS.COSMOS.ALADIN.R2","status":"SCREENING_ONLY","candidates":[{"seed_band":"W1","reference":{"ra_deg":1,"dec_deg":2},"technosignature":True}]}
        r=m.apply(p,self.gate)
        self.assertEqual(r["records"][0]["technosignature"],"NOT_ESTABLISHED")
        self.assertEqual(r["scientific_verdict"],"HOLD")
        self.assertFalse(r["learning_authorized"])
    def test_wrong_schema(self):
        with self.assertRaises(ValueError):m.apply({},self.gate)
    def test_empty_not_proof(self):
        r=m.apply({"schema":"JANUS.COSMOS.ALADIN.R2","candidates":[]},self.gate)
        self.assertEqual(r["global_geometry"]["status"],"HOLD")
