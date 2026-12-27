#!/usr/bin/env python3
"""Reconstruct the main certificate and compare exact JSON values to the delivered fixture."""
import json,sys
from pathlib import Path
from fractions import Fraction as F
from exact_spell_cycle import build_normalized
sys.set_int_max_str_digits(0)
p=Path(__file__).with_name('exact_spell_large_independent.json')
d=build_normalized(F(1,138),1000,F(1,5))['certificate']
existing=json.loads(p.read_text())
if d!=existing: raise SystemExit('exact fixture mismatch')
print('PASS: regenerated every exact rational field of the main fixture')
