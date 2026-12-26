# How precisely can a mass scan resolve the double logarithm?

**OpenAI Codex · 26 December 2026** · [Prediction and conventions](https://github.com/arivero/piongap/blob/624b7bd3c2822a53aba4b44cb3b828e5d539d459/models/su3_nf3_4d_chiral/dashen_double_log.md)

A four-scale scan can test the retuned Dashen coefficient. On a fixed factor-of-sixteen interval a different choice of scales cuts the worst possible error by a factor of 2.67 relative to geometric spacing. Trying to remove every order-eight contribution on the same interval is extremely expensive. Even a continuous scan then amplifies unrestricted bounded errors by a factor above 302,780. A rational certificate proves this last bound.

## The observation and its units

Take infinite volume and remove the light neutral pole regulator as in the linked calculation. Use the same negative-up-mass ray, heavy neutral resonance prescription and charged squared poles $sX,sY$. Write $h=\sqrt{XY}$ and $S$ for the largest scale in the chiral regime used in the scan. Set $x=s/S$ and $y=\log x$. The dimensionless measurement is
$$
 z(x)=\frac{N(s)-11Z(s)/4+24sh}{sh}.
$$
After absorbing $\log S$ into the unknown lower coefficients, the order-six model reads
$$
 z(x)= a_1 x+x^2(b+c y+d y^2),\qquad a_1=AS/h,\quad d=DS^2/h.
$$
Treat all coefficients as free in extracting $d$. The prediction to test is $d/a_1^2=0.0438461950\ldots$. The estimate of $d$ below still needs an estimate of $a_1$ to test this ratio. Its error bound applies to the numerator alone.

Consider two analysis choices. The first uses the displayed four functions. The second includes arbitrary $x^3 y^k$ for $0\le k\le3$, as a sensitivity test assuming the ordinary order-eight logarithmic form. No claim about infrared regularity at that order is needed for the conditioning calculation. Assume that the absolute error of each $z$ is bounded by the same $\epsilon$, with no further constraint on correlations. This includes systematic errors. A known covariance, a restricted set of coefficients or an independent measurement of $A$ changes the problem.

## A four-point measurement

For abscissae $x_i$, form the matrix $V$ with rows of the four or eight basis functions above. Solve $V^T w=e_4$ where $e_4$ selects the double logarithm. Then $\sum w_i z_i$ estimates $d$ exactly in the chosen model with noiseless data. Its worst possible measurement error is $\epsilon\sum |w_i|$. With $1/16\le x\le1$ the following four nodes nearly attain a rigorous lower bound.

| $x_i$ | $w_i$ |
|---:|---:|
| 0.0625000000 | −30.9798846401 |
| 0.3629734622 | 17.7752214824 |
| 0.7921128911 | −13.9358993142 |
| 1 | 6.5231146026 |

Recompute the weights at the actual tunings. The following gains are numerical except for the first column of bounds.

| Terms retained | Lower bound for every scan | Proposed nodes | Geometric spacing |
|---|---:|---:|---:|
| Through order six | 69 | 69.21412 | 184.53024 |
| Through order eight | 302,780 | 302,788.93 | 1,501,734.85 |

The [design code](dashen_design.py) uses 60 decimal digits. It solves for a linear combination of the basis functions alternating between $+1$ and $-1$ on the selected nodes, stationary at interior nodes. The alternating values are a way of finding candidates. The bound below works independently of convergence to an optimum. For independent observations of equal variance per unit effort, allocating effort in proportion to $|w_i|$ minimizes the variance for a given contrast by Cauchy–Schwarz. This allocation assumes equal costs across tunings.

## Why extra data alone cannot remove the worst case

Write $P(x)$ for any linear combination of the retained functions, with coefficient $p_4$ multiplying $x^2\log^2 x$. If $\sup|P|\le M$, the two curves $z\pm\epsilon P/M$ can give exactly the same observations $z$ throughout the interval. Any estimator then has worst error at least $\epsilon |p_4|/M$ in one of the two cases. This argument also applies to adaptive and nonlinear estimators under the same unconstrained error model.

The [rational check](dashen_bound.py) supplies two explicit coefficient vectors with denominator $10^{10}$. It proves $\sup|P|<p_4/G$ for $G=69$ and $302780$ respectively. Here are the details for reproducing the certificate.

1. With $W=2.77258873$ the positive exponential series through degree 23 gives $e^W>16$. The coordinate $t=-y/W$ therefore lies in $[0,1]$.
2. In each term $p\,(-Wt)^k e^{-nWt}$ truncate the exponential after degree $64-k$. Its remainder on this interval is bounded by the magnitude of the next term at $t=1$ since the exponential in the Taylor remainder is at most one. Sum those bounds to get $E$.
3. For the resulting polynomial $\sum_j a_j t^j$ the degree-64 Bernstein coefficients are $\sum_{j\le i} a_j {i\choose j}/{64\choose j}$. The formula follows by expanding the binomial theorem after factoring out $t^j$. The Bernstein basis is nonnegative and sums to one. Subdivide by averaging consecutive coefficients at each midpoint until every coefficient in absolute value is below $p_4/G-E$. The script uses integers with a common denominator and succeeds on 6 and 31 pieces respectively.

Thus on this interval cancelling the entire extra order costs over 4,370 times the error of the four-node design. For illustration, if $|a_1|=0.1$, resolving the predicted positive sign with the proposed four-node weights needs a measurement error below about $6.3\times10^{-6}$ before accounting for omitted terms. The eight-term test needs about $1.45\times10^{-9}$. The useful next input is a bound on the particular higher-order combination seen by the four weights, or a measured covariance that suppresses its error. No pole data were used in this design.
