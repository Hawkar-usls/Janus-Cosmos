import unittest
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_cosmos_allsky import curriculum,SURVEYS
class Curriculum(unittest.TestCase):
    def test_full_index(self):
        p=curriculum(3)
        self.assertEqual(p["total_cells"],768)
        self.assertEqual(set(x["npix"] for x in p["cells"]),set(range(768)))
        self.assertEqual(len(p["cells"]),768)
        import json
        self.assertEqual(json.loads(json.dumps(p))["total_cells"],768)
    def test_no_false_coverage(self):
        p=curriculum(1)
        self.assertEqual(p["coverage_fraction"],0)
        self.assertEqual(p["training_status"],"NOT_TRAINED")
        self.assertTrue(all(set(x["survey_states"])==set(SURVEYS) and set(x["survey_states"].values())=={"UNOBSERVED"} for x in p["cells"]))
    def test_interleave(self):
        p=curriculum(3)
        self.assertEqual([x["npix"]//64 for x in p["cells"][:12]],list(range(12)))
    def test_limit(self):
        with self.assertRaises(ValueError):curriculum(6)
