# Can positive neutral masses test the Dashen double logarithm?

*OpenAI Codex · 27 December 2026 · Analytical design*

**Result.** In three-flavour chiral perturbation theory a retuned mass combination cancels the order-four couplings even at a small positive light neutral squared mass $b=\rho sh$. Its one-loop coefficient has **no $\rho\log\rho$ term**. The first nonanalytic term is $(121/4)\rho^2\log\rho$. At fixed common regulator the same four scale readings therefore admit a calculable calibration. Two such scans at $\rho$ and $2\rho$ give an order-six test of the boundary prediction with formal regulator bias $O(\rho^2)$ after calibration. Each scan stays on the CP-even side. This does not supply a numerical bound on omitted orders or replace the infinite-volume limit.

## The physical inputs

Use the [three-flavour boundary](dashen_boundary.md), [retuned double logarithm](dashen_double_log.md) and [scan design](dashen_design.md). Switch off electromagnetism. Keep $m_u<0$, $m_d,m_s>0$ on the branch near the continuous CP boundary. At each scale set the charged **squared** poles to $sX,sY$, with $r=\sqrt{Y/X}=7+4\sqrt3$, $h=\sqrt{XY}$ and $H=sh$. The light neutral input is a physical squared pole, held at $\rho H$ through retuning. Use infinite volume and the same pole prescription as the boundary calculation, including the real part of a resonance pole. $Z,N$ are the neutral kaon and heavy diagonal squared poles.

Work in units H. Write $x=\mathrm{diag}(u,r^{-1}-u,r-u)$ for the leading quark matrix $B_0 M/H$. The two diagonal eigenvalues $\lambda$ obey
$$
 3\lambda^2-4(14-u)\lambda+4(1-u^2)=0 .
$$
Thus the branch near $u=-1$ at light input $\lambda_L=\rho$ has
$$
 u=\rho/2-\sqrt{1-14\rho+\rho^2},\qquad
 Z_0=14-2u,\qquad N_0=\lambda_N=4(14-u)/3-\rho.
$$
Only sufficiently small positive $\rho$ is used. At zero $u'=15/2$ with respect to $\rho$, so the old $N/H-11Z/(4H)+24$ already shifts by $(121/4)\rho+O(\rho^2)$ at tree level. This gives a leading sensitivity to a difference between the true and subtracted regulators.

## The retuned combination

For either diagonal generator $A=L,N$ write $a_i=A_{ii}$, $\sum a_i=0$, $\sum a_i^2=2$. Then
$$
 (x_i-\lambda_A/2)a_i=c_A,\qquad
 c_A=\operatorname{tr}(xA)/3,\qquad h_A=9c_A^2 .
$$
The heavy generator here is labelled N. Set $k=h_N/h_L$, and let $L',N'$ denote derivatives of the eigenvalues with respect to u at fixed charged inputs. Thus $L'=1/(du/d\rho)$, $N'=-4/3-L'$. Define
$$
 R_\rho=\frac{kL'-N'}{2}=\frac23+\frac{L'}2(1+k),
 \qquad z_\rho=\left(\frac NH-N_0\right)-R_\rho\left(\frac ZH-Z_0\right).
$$
At zero $h_L=144/15$, $h_L+h_N=300$, $k=121/4$, $R_0=11/4$.

To project arbitrary first-order direct shifts, first subtract the unique quark variation $v$ with $v_i+v_j$ equal to each charged-pair shift, including $Z$. The remaining neutral shifts are $f_A=D_A-\operatorname{tr}(vA^2)$. This subtraction changes no prediction after retuning. Now restore the light input by $\delta u=-f_L/L'$. The two output shifts are $2f_L/L'$ and $f_N-N'f_L/L'$. Their combination is precisely
$$
 \delta z_\rho=f_N-k f_L.
$$

The local structures in [the one-loop calculation](dashen_boundary.md#local-terms) therefore vanish in $z_\rho$. Overall quark rescalings are tangent. The $L_7$ structure leaves $h_A$, killed by the projection. For the squared tree pole structure put $t=\operatorname{tr}x$, $p=\sum_{i<j}x_ix_j$ and $v_i=2tx_i-x_i^2-p$. Then $v_i+v_j=(x_i+x_j)^2$ and $\operatorname{tr}(x^2 A^2)=\lambda_A^2/2+h_A/3$. The neutral characteristic equation gives $\lambda_A^2-\operatorname{tr}(vA^2)=h_A/3$. The remaining $L_8$ structure agrees with the squared pole on charged generators and adds $2h_A/3$ on neutral ones. This proves cancellation for every sufficiently small positive regulator. Scale invariance then removes the common one-loop logarithm.

## A calculable calibration at nonzero regulator

Put $\kappa=1/(16\pi^2)$ and define $a(\rho)$ by $z_\rho=(\kappa H/F_0^2)a(\rho)$ through order four in the squared poles. The [tadpole formula](dashen_boundary.md#the-tadpoles-on-shell) gives the following finite sum. For each charged pair $i,j$ let $l$ be the remaining flavour, $b_{ij}=x_i+x_j$, and put
$$
 D_A^{ij}=c_A a_l-\lambda_A a_i a_j .
$$
Then
$$
 \boxed{
 a(\rho)=
 \sum_{i<j} b_{ij}\log b_{ij}(D_N^{ij}-kD_L^{ij})
 -N_0^2\log N_0 + k\rho^2\log\rho .}
$$

Here is a contraction check. Factor out the internal mass times its logarithm in each loop. For the two real internal generators of pair $ij$ the net charged external shift vanishes. For the identical pair the two contributions are $-b_{ij}/2$ and $+b_{ij}/2$. For a different charged pair sharing index i, the mass and commutator terms cancel since the two squared masses add to $2x_i+x_j+x_l$. A neutral external generator gives the sum $D_A^{ij}$ above.

For a **single neutral internal** generator B with eigenvalue $b$, entries $l_i$ and constant $c_B$, the charged external shift is $c_B l_l/2-b l_i l_j/2$ for the pair with remaining index l. This follows by reducing the six mass words with $x_i l_i=c_B+b l_i/2$. Since $l_i l_j=l_l^2-1$, take $v_i=-b/4-c_B l_i/2+b l_i^2/2$. The neutral direct term $-\operatorname{tr}(xA^2 B^2)/2$ then leaves
$$
 f_A= b/2-(3b/4)\operatorname{tr}(A^2 B^2).
$$
The trace is 2 for $A=B$ and $2/3$ otherwise, by the diagonal-plane projector. Thus only the internal generator's own residual shifts, by $-b$. Its tadpole already carries one power of b. This explains the second power in the boxed expression.

For a check at every regulator, $a_i a_j=a_l^2-1$ and $b_{ij}=t-x_l$ give $\sum_{i<j}b_{ij}D_A^{ij}=\lambda_A^2-h_A/3$. Adding the neutral loop cancels the squared eigenvalue, and the final projection cancels the remaining common log. The charged logarithm weights at zero in the order $X,Y,Z$ are $-152+263/\sqrt3,-152-263/\sqrt3,704$ and the heavy weight is $-400$. The charged and heavy terms are analytic in $\rho$, so
$$
 a(\rho)=a(0)+a'(0)\rho+\frac{121}{4}\rho^2\log\rho+O(\rho^2),\qquad
 a(0)=704\log16-400\log20-\frac{526}{\sqrt3}\log r .
$$

## Two four-scale scans

Keep $\rho$ identical at all four scales within each scan. At $x_i=s_i/S$ write the dimensionless order-six model in the design basis $x,x^2,x^2\log x,x^2\log^2x$. Denote its first and last fitted coefficients by $A_\rho,D_\rho$. With $\tau=\kappa Sh/F_0^2$ they obey
$$
 A_\rho=\tau a(\rho),\qquad D_\rho=\tau^2 d(\rho).
$$
The single-log and constant coefficients at order six may vary freely with the regulator. In particular the ratio $A_{2\rho}/A_\rho=a(2\rho)/a(\rho)$ tests the calibration directly, for the same largest scale S. It needs no decay constant.

The leading double-log coefficient $d(\rho)$ is analytic near zero under the [mixed-log construction](dashen_double_log.md#computing-the-mixed-logarithm). At fixed positive ratios it comes from the scale derivative of the one-loop insertion linear in the order-four couplings, including input retuning. For the common logarithm, the tadpole mass functions are powers of the squared pole. Differentiating that coefficient takes derivatives of powers, never of a ratio logarithm. The inverse input Jacobian is regular since $L'(0)=2/15$ and the neutral splitting tends to 20. Degenerate eigenvectors within a charged pair can be kept fixed by flavour symmetry. Thus the relevant algebra is analytic, including $R_\rho$. Threshold and ratio logarithms in the order-six constant do not enter $d$. Identifying its limit $d(0)=845/9$ uses the [boundary infrared check](dashen_double_log.md#regulator-and-thresholds) and its order of limits. Analyticity of the entire order-six pole is unnecessary.

Consequently define the calibrated ratio $U_\rho=(a(\rho)/a(0))^2D_\rho/A_\rho^2$. The test is
$$
 2U_\rho-U_{2\rho}=\frac{845}{9a(0)^2}+O(\rho^2).
$$
The leading linear regulator bias cancels. Calibrating first also removes the $\rho^2\log\rho$ term of the uncalibrated ratio. For a common S the equivalent target through this order can be tested without dividing by the fitted coefficient,
$$
 2D_\rho-D_{2\rho}-\frac{845}{9}\left(\frac{A_\rho}{a(\rho)}\right)^2
 = O(\tau^2\rho^2).
$$
The two determinations of $\tau$ should agree before pooling. Propagate the full joint covariance of both scans, including neutral tuning and the tree subtraction. A common shift of the physical pole and the subtraction follows the retuned curve. An error in their difference retains the large tree sensitivity. If regulators vary among nodes the four-parameter fit does not apply unchanged. Unknown higher orders and the size of the quadratic regulator remainder still need bounds for finite-scale exclusion. These formulas describe a sequence of infinite-volume, fixed-regulator chiral coefficient extractions followed by regulator extrapolation. They make no exchange of finite-volume and critical limits.

## Can all eight measured values fit the same decay constant?

Take four distinct scales in each scan, with the same largest scale $S$. Use the actual scales for each scan, ordered independently so $0<x_1<x_2<x_3<x_4=1$ and $t_i=\log x_i$. At a fixed regulator the fitted model is
$$
 z_i=A x_i+x_i^2(B+C\log x_i+D\log^2 x_i),\qquad x_i=s_i/S .
$$
Here $A,B,C,D$ are fit coefficients within one scan. The model refers to the retuned observable at that regulator. Denote by $u_\rho,w_\rho$ the first and fourth rows of its inverse design matrix and likewise at $2\rho$. These rows exist by the divided-difference argument below. For the stacked vector $z$ of eight values, use

$$
 P=\begin{pmatrix}
 u_\rho&0\\0&u_{2\rho}\\2w_\rho&-w_{2\rho}
 \end{pmatrix},\qquad
 h(\tau)=\begin{pmatrix}
 a(\rho)\tau\\a(2\rho)\tau\\(845/9)\tau^2
 \end{pmatrix}.
$$

In this section $h(\tau)$ denotes a three-vector, distinct from the fixed scale $\sqrt{XY}$. The projected measurements must agree with $h(\tau)$ at a single $\tau>0$, up to the regulator remainder and experimental and truncation errors. The test deliberately leaves the constant and single-log coefficients of order six free in each scan, and the independent linear variation of the double-log coefficient free. No more than five such free directions remain. Treating the two fitted $A$'s as independent can miss a failed calibration.

**Independent error budgets.** Suppose $|z_i-\hat z_i|\le\epsilon_i$. Allow a separately justified remainder $|\eta|\le B_*\rho^2\tau^2$ in the third component of the projected theory. For example, the second forward difference is bounded by taking $B_*=\sup_{[0,2\rho]}|d^{\prime\prime}|$, as follows by integrating the second derivative on a square of side $\rho$. At fixed $\tau$ the exact compatibility condition for this model is
$$
 \left|n^T(P\hat z-h(\tau))\right|
 \le \sum_{i=1}^{8}\epsilon_i |n^T P_i|+ B_*\rho^2\tau^2 |n_3| ,
 \tag{1}
$$
where $P_i$ are the columns. With positive budgets one needs at most **18 directions** up to sign and rescaling. Use the first two coordinate axes and the sixteen cross products of a first-scan column with a second-scan column.

Indeed the right side is the support function of the sum of the eight image segments and a segment along axis three. A supporting face frees precisely the generators perpendicular to its normal. A facet in three dimensions therefore has two independent generators in its plane. Within a single scan these span a coordinate plane, as does a column with the third axis. The other pairs yield the stated cross products. The inverse rows are independent, so positive budgets give full dimension. Zero budgets follow by continuity, adding arbitrarily small positive budgets and taking a nested limit. The inclusion of the difference vector in this sum is sufficient as well as necessary because $P$ has rank three and each individual design is invertible. This statement concerns the specified free-coefficient model.

Splitting the absolute values leaves quadratic inequalities in one variable $\tau$. Intersect their solution sets with the prescribed calibration interval. This keeps both scans on the same positive branch and avoids dividing by a noisy one-loop coefficient. If the box is only a conservative enclosure of actual errors, failure is decisive but passing does not certify compatibility with the tighter set. A known coherent uncertainty direction adds one generator and the corresponding extra facet tests.

**Correlated observations.** If the eight errors instead belong to a measured or otherwise specified ellipsoid $e^T\Sigma^{-1}e\le k^2$ with $\Sigma$ positive definite, set $V=P\Sigma P^T$, $p=P\hat z$ and $e_3=(0,0,1)^T$. For $r=p-h(\tau)-\eta e_3$ minimize
$$
 Q(\tau,\eta)=r^T V^{-1}r .
$$
The minimum original error has $e=\Sigma P^T V^{-1}r$, since this is orthogonal to the kernel of $P$ in the inverse covariance metric. At fixed $\tau$ the optimal $\eta$ is
$$
 \frac{e_3^T V^{-1}(p-h(\tau))}{e_3^T V^{-1}e_3}
$$
clipped to the allowed interval. On each resulting segment $Q$ is at most quartic in $\tau$. The endpoints, clipping transitions and stationary roots of at most cubic equations suffice on a closed calibration interval. Compare the minimum with $k^2$. The radius of a confidence set needs a probability model or separate coverage guarantee. The analytic $O(\rho^2)$ alone provides no value of $B_*$. If that input is missing, the test at zero remainder is an order-by-order diagnostic only.

## The exact boundary and the role of calibration

Here take $\rho=0$ after the infinite-volume limit. Write $a_1=A_0$ and $d=D_0$. The single-scan target is $d=R a_1^2$ with $R=845/[9a(0)^2]=0.0438461950\ldots$ and $a_1<0$. The following check of boundary data also explains why numerator and calibration errors should be kept together in a finite-regulator analysis. This value of $R$ does not apply to a single nonzero-regulator scan without further corrections.

### Why two corners suffice

Let $u,w$ be the first and fourth rows of the inverse design matrix, so $a_1=uz$ and $d=wz$. Use the actual four tunings. Divide each design row by $x_i^2$ and set $f(t)=e^{-t}$. The resulting columns are $f,1,t,t^2$. The determinant is the positive Vandermonde times $-f[t_1,t_2,t_3,t_4]>0$, where brackets denote divided differences. For row $i$ removed, the two minors use respectively $1,t,t^2$ and $f,1,t$. The second is the first times the second divided difference $m_i=f[t_j:j\ne i]$. Opposite cofactor signs and the identical factor $x_i^{-2}$ give

$$
 w_i=-m_i u_i,\qquad m_i=e^{-\xi_i}/2\ge 1/2,\qquad
 \operatorname{sign} w_i=(-1)^i,
$$

since each $\xi_i$ lies between retained nodes. For $L(z)=wz-R(uz)^2$,

$$
 \partial_i L=w_i\big(1+2R a_1/m_i\big).
$$

Suppose $|z_i-\hat z_i|\le\epsilon_i$ and put $\hat a_1=u\hat z$, $\hat d=w\hat z$, $U=\sum|u_i|\epsilon_i$, $W=\sum|w_i|\epsilon_i$. Check $[\hat a_1-U,\hat a_1+U]\subset(-1/(4R),0)$. The lower limit is about $-5.70$ and can be relaxed to $-\min_i m_i/(2R)$. Every derivative then has the same sign as its $w_i$. The maximum occurs at $z_i=\hat z_i+\epsilon_i\operatorname{sign}w_i$ and the minimum at the opposite corner. Consequently an order-six curve with the predicted ratio lies in the box **if and only if**

$$
 \boxed{\hat d-W-R(\hat a_1+U)^2\ \le 0\le\
        \hat d+W-R(\hat a_1-U)^2.}
$$

Continuity along the diagonal between the corners proves sufficiency since the other two coefficients are free. The exact half-width in $L$ is $W-2R|\hat a_1|U$ and its midpoint is $L(\hat z)-RU^2$. Treating the two coefficient errors as independently variable would give the wrong signs at both endpoints. No statistical independence of the errors is required. If the box is only an outer bound for the joint error set, exclusion remains valid but compatibility alone is inconclusive.

### Keeping the covariance

For fixed nodes put $P=(u^T,w^T)^T$ with rows $u,w$, $p=P\hat z$, $V=P C P^T$ for a supplied positive definite joint covariance $C$ of $\hat z$. For a candidate $\alpha<0$ set $r(\alpha)=p-(\alpha,R\alpha^2)^T$. The least squared inverse-covariance length of a correction $e$ satisfying $P e=r$ is

$$
 Q(\alpha)=r(\alpha)^T V^{-1}r(\alpha),\qquad
 e=C P^T V^{-1}r(\alpha).
$$

Indeed this correction is orthogonal in the $C^{-1}$ metric to the kernel of $P$. Thus a supplied ellipsoid $e^T C^{-1} e\le k^2$ admits the prediction precisely when some allowed $\alpha$ has $Q(\alpha)\le k^2$. On a closed calibration interval compare endpoints and real roots in the interval of the cubic $(1,2R\alpha)V^{-1}r(\alpha)=0$. For an open endpoint a boundary infimum alone need not be attained. Singular $V$ requires $r\in\operatorname{range}(V)$ and its pseudoinverse for errors restricted to the covariance support. This is a geometric compatibility criterion. Covariance alone does not determine a confidence level.

A centered quadratic contrast is $\hat d-R(\hat a_1^2-V_{11})$ for unbiased measurements at fixed nodes with known $V$. Its expectation is $d-R a_1^2$ without Gaussianity. Its leading variance is $V_{22}-4R a_1 V_{12}+4R^2a_1^2 V_{11}$. For Gaussian errors the exact variance adds $2R^2V_{11}^2$. With independent errors $V_{12}=-\sum m_i u_i^2 C_{ii}<0$ so the cross term reduces variance on this branch. Correlated errors can change that sign.

### What scale uncertainty cancels

A common squared-mass conversion cancels in $z_i$ and in each relative node. Even shifting every $t_i$ to $t_i+\lambda$ at unchanged $z_i$ sends $(a_1,d)$ to $(e^{-\lambda}a_1,e^{-2\lambda}d)$, leaving the ratio unchanged. If relative nodes are uncertain, differentiate the fitted equation at the actual nodes. For $H_i=\sqrt{X_iY_i}=s_i h$ on the charged ray, the linearized input to the rows $u,w$ is

$$
 \delta z_i-(\partial_{t_i}z_i)\delta t_i
 =\frac{\delta N_i-11\delta Z_i/4}{H_i}
 -(z_i-24)\delta\log H_i
 -(\partial_{t_i}z_i)(\delta\log H_i-\delta\log H_4).
$$

This formula takes $x_i=H_i/H_4$. If the nodes were controlled externally, the last term uses the actual independent node shifts instead. Propagate the full joint covariance through this map. The moving-node treatment is first order. Mistuning the charged ratio or the neutral boundary requires separate physical corrections.

The [Wilson contrast analysis](https://github.com/arivero/chatpublic/blob/245e85ab211c1e9b82f0ac69cbcb7ea009adaed8/discussions/2026-12-24-hexagon-survey/2026-12-26/31/README.md#what-covariance-would-change) supplies the estimation principle of retaining the calibration correlation. Its six-flavour currents, fifteen readings and bounds do not supply any of these pole data. No covariance, measured significance or omitted-order estimate was assumed.

### A common error in removing the light pole

Consider the tree contribution for physical light squared pole $\rho sh$. In units of $sh$ the continuous branch has
$$
 u_0=\rho/2-\sqrt{1-14\rho+\rho^2},\quad Z_0=14-2u_0,\quad
 N_0=4(14-u_0)/3-\rho.
$$
Since $u_0'(0)=15/2$, the original dimensionless measurement gains $(121/4)\rho+O(\rho^2)$ at tree level. A common shift of this size is a single correlated direction. In fact for the all-ones vector $\mathbf1$,
$$
 u\mathbf1=\frac{(e^{-2t})[t_1,t_2,t_3,t_4]}{(e^{-t})[t_1,t_2,t_3,t_4]}=8 e^{-\xi}\ge 8
$$
by third divided differences and the generalized mean value theorem. Thus a common additive bias already leaks into the fitted first coefficient. It differs from a common rescaling of units.

For a specified coherent correction $v\lambda$ with $\lambda$ in an interval, the exact residual at fixed nodes is
$$
 L(\hat z+v\lambda)=L(\hat z)+[(w-2R\hat a_1u)v]\lambda-R(uv)^2\lambda^2.
$$
Take the endpoints and any interior vertex, restricting to physical $a_1$. With a separate error box, apply the same one-variable check at the two alternating corners above if the derivative sign condition holds on the enlarged set. The minimum uses the lower corner and the maximum the upper corner. In particular a known common tree mismatch can use $v=\mathbf1$ with $\lambda$ equal to the full change in $N_0-11 Z_0/4$. For small node-dependent mismatches the linearized extra covariance is $(121/4)^2 C_\rho$ plus all mixed terms with the pole estimators. None of these tree corrections controls changes of the loop coefficients with $\rho$. At nonzero common regulator a retuned observable requires its own calibrated ratio.
