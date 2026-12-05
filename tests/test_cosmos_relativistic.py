import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"workspace"))
import janus_cosmos_relativistic as m
import numpy as np
class Delay(unittest.TestCase):
 def test_synthetic(self):
  t=np.arange(0,300,2.);g=[]
  for i in range(3):
   a=np.zeros((len(t),9));a[:,0]=t+i*400;a[:,3]=np.sin(t/13)+.3*np.cos(t/7);a[:,7]=np.sin((t-40)/13)+.3*np.cos((t-40)/7)+.002*t;g.append(a)
  self.assertEqual(m.fit(g)[0]["lag_days"],40)
 def test_holdout_not_used(self):
  t=np.arange(0,300,2.);a=np.zeros((len(t),9));a[:,0]=t;a[:,3]=np.sin(t/13);a[:,7]=np.sin((t-40)/13)
  self.assertIsNotNone(m.score([a,a],40))
  self.assertIsNone(m.score([a],40))
