import json
import sys
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_hands_r11 import DATA,count_map,timing_gate

class HandsTests(unittest.TestCase):
    def setUp(self):
        self.data=json.loads(DATA.read_text())
    def test_replay(self):
        r=count_map(self.data["rows"])
        self.assertEqual(r["counts"],self.data["diagnostics"]["bins_sin_dec_ascending"])
        self.assertEqual(r["spectrum_counts"],[14,59,22,10,4])
        self.assertEqual(sum(map(sum,r["counts"])),109)
        self.assertEqual(r["empty_cells"],9)
        self.assertIsNone(r["physical_flux"])
    def test_duplicates_rejected(self):
        rows=self.data["rows"]
        with self.assertRaises(ValueError): count_map(rows[:-1]+[rows[0]])
    def test_missing_rejected(self):
        with self.assertRaises(ValueError): count_map(self.data["rows"][:-1])
    def test_invalid_declination(self):
        rows=self.data["rows"]; rows[0][4]=199
        with self.assertRaises(ValueError): count_map(rows)
    def test_no_reference_no_claim(self):
        r=timing_gate({})
        self.assertEqual(r["status"],"HOLD")
        self.assertEqual(len(r["missing"]),7)
        self.assertFalse(r["physical_admission"])
    def test_all_boolean_flags_no_physical_claim(self):
        r=timing_gate({k:True for k in timing_gate({})["missing"]})
        self.assertFalse(r["native_executed"])
        self.assertFalse(r["physical_admission"])
if __name__=="__main__": unittest.main()
