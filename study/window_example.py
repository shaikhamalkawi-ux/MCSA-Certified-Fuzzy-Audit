"""Executable two-observation example with known exact endpoints and a counterexample."""
import numpy as np
import json
from mcsa import Model,reliability_window,verify_window,inner_window
m=Model(np.zeros((1,1)),np.ones((2,1)),np.zeros(1),np.ones(1),np.array([1.5,1.]),1.)
query=(m,1,1,[0.],[1.],1.)
w=reliability_window(*query)
assert verify_window(*query,w)
assert inner_window(w,1)==(.5,1.5)
assert inner_window(w,1,.25)==(.75,1.25)
assert inner_window(w,1,.50) is None
print(json.dumps(w,indent=2))
