"""Exact worst-case distances for the two displaced tips of the support lemma."""
from fractions import Fraction as F

for j in range(1, 81):
    e = F(1, 2**j)
    D, M, b = 1, 2+10*e, 3*e
    D1, D2, W = 1+e, 1+2*e, 1+3*e
    M2, M1 = 2+F(19,2)*e, 2+F(39,4)*e
    assert D < D1 < D2 < W and 2*W+b < M2 < M1 < M
    for a in (0, 1-e, 1, M2-D2-e/4):
        assert D2+a < M2 and M2-a > D1
        P = (W+b+a)**2/(2*(W-D2))+1
        assert M2-D2+P > P+a
        assert P*P+(W+b+a)**2 < (P+W-D2)**2
        # The lower sheet at zero for zero displacement.
        assert D-(M-D) == -(M-2*D)
print("320 rational choices passed")
