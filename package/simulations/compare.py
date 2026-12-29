"""Finite-network checks of two distinct criteria."""
from direct import run,np
rng=np.random.default_rng(182806)
for a,lo in [(.05,38),(.08,33),(.1,29),(.12,24),(.13,19),(.1356,13),(.138,12)]:
    run(2000,a,[i/100 for i in range(lo,lo+13)],40,96,rng)
for a,ds in [(.05,[.35,.36,.38,.39]),(.08,[.29,.315]),(.12,[.15,.175,.225]),(.1365,[.035])]:
    run(12000,a,ds,5,32,rng)
