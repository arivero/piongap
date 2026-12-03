"""Exact scalar checks for the finite-mass bound, independent of any chain diagonalization."""
from fractions import Fraction as F

lam = F(1,8)
mu = F(2048)
r = F(1,128)
assert r*r == lam/mu
D = 3*r
M = 1+D
d = 3
row = d*M*M + M*D
col = d*M*M + 4*M*D
field2 = 4*12*r*r*d*row*col
V = F(114615,100000)
rest = 6*lam + 4*M*D
assert rest < V and field2 < (V-rest)**2
WB = 1-2*d*r*r/mu-V*V/3
assert WB > F(562,1000)
# sqrt(WB)>0.7496 and 2sqrt(3)r < 0.0271, with exact comparisons.
assert F(7496,10000)**2 < WB and 12*r*r < F(271,10000)**2
assert (F(7496-271,10000))**2 > F(52,100)
assert 1-(F(1,3)/(F(4,3)-F(1,3)))**2 == F(8,9)
print('Pass. Explicit finite-mass and strong-scaling bounds hold by rational comparisons.')
assert WB-6*d*r*r/mu > F(561,1000)
assert F(52,100)-6*(2*d*r*r/mu+3*(d+1)*r*r)>F(515,1000)
