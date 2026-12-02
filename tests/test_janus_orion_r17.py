import sys,unittest,random
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
from janus_orion_r17_dynamic import DStarLite,astar,grid
from janus_orion_r16_routing import dijkstra,route,path_cost
from janus_orion_r17_discovery import run
import numpy as np
class DynamicTests(unittest.TestCase):
    def check_path(self,g,s,t,w,ds):
        d,p,_=dijkstra(g,s,{t});expected=path_cost(g,route(p,s,t))
        a,_=astar(g,s,t,w);b,_=ds.compute()
        self.assertEqual(path_cost(g,a),expected);self.assertEqual(path_cost(g,b),expected)
    def test_dynamic(self):
        g=grid(6,6,random.Random(4));ds=DStarLite(g,0,35,6)
        self.check_path(g,0,35,6,ds)
        for u,v,c in [(0,1,None),(7,8,30),(0,1,1),(14,20,None)]:
            if c is None:g[u].pop(v,None);g[v].pop(u,None)
            else:g[u][v]=g[v][u]=c
            ds.edge(u,v,c);self.check_path(g,0,35,6,ds)
        ds.move(7);self.check_path(g,7,35,6,ds)
    def test_unreachable_recovery(self):
        g={0:{1:1.},1:{0:1.,2:1.},2:{1:1.}};ds=DStarLite(g,0,2,3)
        self.assertEqual(ds.compute()[0],[0,1,2])
        ds.edge(1,2,None);self.assertIsNone(ds.compute()[0])
        ds.edge(1,2,2);self.assertEqual(ds.compute()[0],[0,1,2])
    def test_no_updates(self):
        g=grid(8,8,random.Random(2));d=DStarLite(g,0,63,8)
        a,n=d.compute();b,k=d.compute();self.assertEqual(a,b);self.assertEqual(k,0)
    def test_unknown_gate(self):
        x=np.arange(1152,dtype=float).reshape(24,48)
        for m in ("DIJKSTRA","ADAPTIVE_NO_DONOR","ADAPTIVE_FUSION"):
            r=run(x,m,60,20261130);self.assertEqual(r["queries"],60)
            if m!="ADAPTIVE_FUSION":self.assertEqual(r["flow_steps"],0)
    def test_small_budget(self):
        x=np.arange(1152,dtype=float).reshape(24,48)
        self.assertEqual(run(x,"ADAPTIVE_FUSION",15,20261130)["flow_steps"],0)
if __name__=="__main__":unittest.main()
