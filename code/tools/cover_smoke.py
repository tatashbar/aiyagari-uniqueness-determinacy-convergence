"""Exercise endpoint checks, positive powers, and the stage driver. No grid data."""
from fractions import Fraction as F
from pathlib import Path
from json import loads
import z3
from finite_pair import build
from share_cover import stage,check
if not __debug__: raise RuntimeError("enable assertions")
c=loads((Path(__file__).parent/'finite_pair.json').read_text())
check(c)
for d in [0,'1/10']:
    for exponent in [2,'3/2']:
        a=dict(c,d=d,gamma=exponent,r_low=d,r_high=d)
        assert build(a,'positive').check()==z3.sat
        assert build(a,'negative').check()==z3.unsat
        assert build(a,'outer').check()==z3.unsat
assert build(c).check()==z3.unsat
z=stage(c,1)
assert z['remaining']=='1'
print('PASS outer tests at both lower endpoints, local exclusion and inconclusive stage')
