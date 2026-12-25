# check_bound.py cert.json BOUND : runs check_cert.py (unchanged, exact fractions) and then checks C < BOUND exactly.
import sys, runpy
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
bound = F(sys.argv[2]); sys.argv = [sys.argv[0], sys.argv[1]]
g = runpy.run_path(__file__.replace('check_bound.py', 'check_cert.py'))
C = g['C']
print('C < %s exactly:' % bound, C < bound)
assert C < bound
