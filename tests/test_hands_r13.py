import json,sqlite3,sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_hands_r13 import PARENT,connect,add,epoch,compare,timing_gate
class MemoryTests(unittest.TestCase):
    def setUp(self):
        self.p=json.loads(PARENT.read_text());self.a=epoch(self.p,"early");self.b=epoch(self.p,"late")
    def test_replay(self):
        c=connect(":memory:");self.assertEqual(add(c,self.a),add(c,self.a));self.assertEqual(c.execute("SELECT count(*) FROM epochs").fetchone()[0],1)
    def test_conflict(self):
        c=connect(":memory:");add(c,self.a)
        with self.assertRaises(ValueError):add(c,{**self.a,"n":999})
        self.assertEqual(c.execute("SELECT count(*) FROM epochs").fetchone()[0],1)
    def test_corrupt(self):
        c=connect(":memory:");add(c,self.a);c.execute("UPDATE epochs SET body='{}'")
        with self.assertRaises(ValueError):add(c,self.a)
    def test_compare(self):
        r=compare(self.a,self.b);self.assertEqual(len(r["sectors"]),32)
        self.assertEqual(sum(s["status"]=="NO_OBSERVATIONS" for s in r["sectors"]),8)
        self.assertFalse(r["physical_admission"]);self.assertFalse(r["independent_replication"])
    def test_mismatched_model(self):
        with self.assertRaises(ValueError):compare(self.a,{**self.b,"model":"other"})
    def test_same_epoch(self):
        with self.assertRaises(ValueError):compare(self.a,self.a)
    def test_shared_root(self):
        r=timing_gate([self.a,self.b]);self.assertEqual(r["roots"],["AUGER"]);self.assertFalse(r["native_executed"])
    def test_fake_independent(self):
        self.assertFalse(timing_gate([{"provenance_root":"A"},{"provenance_root":"B"}])["physical_admission"])
if __name__=="__main__":unittest.main()
