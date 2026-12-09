import sys,unittest,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
import numpy as np
from janus_orion_r16_routing import dijkstra,route,solve,known_graph
from janus_orion_r16_discovery import run,MODES
from janus_orion_r15_open import skymap,coord_rows
class RoutingTests(unittest.TestCase):
    def test_shortest(self):
        g={0:{1:2,2:9},1:{2:3},2:{}}
        d,p,_=dijkstra(g,0);self.assertEqual(d[2][0],5);self.assertEqual(route(p,0,2),[0,1,2])
    def test_negative(self):
        with self.assertRaises(ValueError):dijkstra({0:{1:-1}},0)
    def test_missing(self):
        d,p,_=dijkstra({0:{1:1},1:{},2:{}},0)
        self.assertIsNone(route(p,0,2))
    def test_tie(self):
        g={0:{1:1,2:1},1:{3:1},2:{3:1},3:{}}
        d,p,_=dijkstra(g,0,secondary={(0,1):10})
        self.assertEqual(d[3][0],2);self.assertEqual(route(p,0,3),[0,2,3])
    def test_fusion_optimal(self):
        for s in range(6):
            g=known_graph(s);a=solve(g,0,14,"DIJKSTRA");b=solve(g,0,14,"FUSION_DIJKSTRA")
            self.assertEqual(a["cost"],b["cost"])
    def test_pair_parse(self):
        g,n,e=coord_rows([{"a":"1","b":"bad"},{"a":"3","b":"2"}],"a","b")
        self.assertEqual((n,e),(1,1))
    def test_discovery(self):
        a=np.arange(1152,dtype=float).reshape(24,48);a[:2,:]=np.nan
        for m in MODES:
            r=run(a,m,60,20261130);self.assertLessEqual(r["queries"],60);self.assertTrue(0<=r["coverage"]<=1)
    def test_blocked(self):
        a=np.full((6,6),np.nan);a[0,0]=1
        for m in MODES:self.assertLessEqual(run(a,m,60,0)["queries"],36)
if __name__=="__main__":unittest.main()
