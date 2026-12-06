import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_capsule_lab_motion import evaluate

def gate(s,o,**kwargs):
    assert kwargs["registration_status"]=="PRELIMINARY_BACKGROUND"
    assert kwargs["source_identity"]=="UNVERIFIED"
    return {"gain":None,"status":"HOLD"}

class LabMotion(unittest.TestCase):
    def packet(self):
        return {"schema":"JANUS.CAPSULE.LAB.MOTION.v1","rows":[{"t_s":0,"cx":0,"cy":0,"width":10},{"t_s":1,"cx":3,"cy":4,"width":12}]}
    def test_shift(self):
        r=evaluate(self.packet(),gate)
        self.assertEqual(r["centroid_endpoint_shift_px"],5)
        self.assertEqual(r["width_range_px"],[10,12])
    def test_hold(self):
        r=evaluate(self.packet(),gate)
        self.assertIsNone(r["source_motion"]["gain"])
        self.assertFalse(r["learning_authorized"])
    def test_bad_time(self):
        p=self.packet();p["rows"][1]["t_s"]=0
        with self.assertRaises(ValueError):evaluate(p,gate)
    def test_gate_violation(self):
        with self.assertRaises(ValueError):evaluate(self.packet(),lambda *a,**k:{"gain":0})
