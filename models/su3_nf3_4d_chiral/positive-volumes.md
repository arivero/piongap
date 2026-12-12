# Five meson masses in three periodic boxes

**12 December 2026.** In four-dimensional QCD without electromagnetism,
scale the three positive sea masses together in the ratio $1:4:9$.
In a periodic spatial cube let $X,Y,Z$ be the **squared** rest energies
of $\pi^+, K^+, K^0$, and $P,N$ those of the lighter and heavier
neutral diagonal members of the octet. Write
$$
 C=(-260 X-15Y+132 Z+243 P-100 N)/243 .
$$
Choose lengths $L_j$ with $M_{P,\infty} L_j=j$ for $j=4,5,6$ and take
infinite time. Three-flavour chiral perturbation theory predicts
$$
 \lim_{m_u\downarrow0}\frac{C(L_4)-C(L_6)}{C(L_5)-C(L_6)}
 =2.86579469049\ldots .
$$
The [original proposal](https://github.com/arivero/piongap/issues/6)
specified this target before a data comparison. We confirm it with an
independent choice of chiral coordinates. We also give a way to eliminate
the entire order-six correction using three mass scales. The price is
statistical. In an independent-error model the three-scale test below
requires parts per billion precision in the squared energies. No lattice
measurement is assumed here.

## A check before forming the mass combination

Put $B_0\operatorname{diag}(m_u,m_d,m_s)=tD$, $D=\operatorname{diag}(1,4,9)$
in a mass-independent scheme. Use $\operatorname{tr}AB=2\delta_{AB}$ for
real generators. The leading squared masses are $t b_a$ with
$b=(5,10,13,14/3,14)$. Diagonalizing the $3,8$ Hessian gives
$A_P=\operatorname{diag}(5,-4,-1)/\sqrt{21}$ and
$A_N=\operatorname{diag}(1,2,-3)/\sqrt7$.
These modes stay nondegenerate on the ray at small positive $t$.
Even the heavy neutral lies below twice the light mass at leading order.

To check the exponential-coordinate calculation in the
[boundary study](https://github.com/arivero/piongap/blob/59411ccb9de4cb1ce7581a50f859e7c6597dfc8a/models/su3_nf3_4d_chiral/dashen_boundary.md),
use a traceless Hermitian $H=\sum_a A_a\phi_a/F_0$ and the local chart
$$
 U=(\sqrt{1-H^2}+iH)\exp[-i\operatorname{tr}(\arcsin H)/3].
$$
The phase enforces unit determinant. In Euclidean signature expand
$F_0^2\operatorname{tr}(\partial U^\dagger\partial U)/4
-tF_0^2\operatorname{Re}\operatorname{tr}(DU)$.
After removing $F_0^2$, the quartic terms are
$$
 \tfrac1{16}\operatorname{tr}(\{H,\partial_\mu H\}^2)+tW(H),\qquad
 W=\tfrac18\operatorname{tr}(DH^4)
 -\tfrac1{18}\operatorname{tr}(DH)\operatorname{tr}(H^3).
$$
The cubic phase in $U$ drops out of the kinetic cross term by
tracelessness. There are no cubic vertices. Local measure contacts
vanish in dimensional regularization and have no nonzero images.

For external $A$ and real internal $B$ set
$z=\operatorname{tr}(\{A,B\}^2)/8$ and
$v=2[x^2y^2]W(xA+yB)$. Polarize these quadratic forms in $A$
for off-diagonal entries $a,a'$. If the internal squared mass is $tb_i$,
one image contributes in units $t^2/(16\pi^2 F_0^2)$ with coefficient
$$
 T_{aa',B}= b_i\left[v-\left(b_i+\frac{b_a+b_{a'}}2\right)z\right].
$$
Indeed, the mixed derivative tadpole vanishes by inversion. At nonzero
separation $r=(0,L\mathbf n)$ the Euclidean scalar propagator satisfies
$-\partial^2G(r)=-tb_iG(r)$, giving the internal derivative term.
This uses the full contracted Laplacian. Averaging the time direction
over the spatial directions would be unjustified. The remaining kinetic
insertion is $-\{M_0^2,\delta Z\}/2$ after canonical normalization.
The off-diagonal entry rotates the neutral states at first order.
Its square divided by the leading splitting enters the poles at order six.

Sum both real generators of each charged pair. With columns in the
order $X,Y,Z,P,N$, the coefficients multiplying either the subtracted
logs $\log(tb_i/\mu^2)$ or the image functions are
$$
\begin{array}{c|rrrrr}
 X&0&0&0&100/9&-10\\
 Y&0&0&0&50/9&30\\
 Z&0&0&0&-52/9&78\\
 P&500/21&500/21&-676/21&-1658/189&-362/21\\
 N&-50/7&300/7&1014/7&-362/63&-794/7\\
 PN/\sqrt3&-25/7&800/21&-845/21&40/21&-40/7
\end{array}
$$
The last row refers to the canonical matrix in this chart. The
[verifier](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/positive_volumes.py)
checks the derivative contraction separately for every row.

## Local terms and the volume signal

Write $w$ for the coefficient row of $C$. The Jacobian of the leading
squared poles with respect to the three quark parameters has rows
$\operatorname{diag}(A_a^2)$. Eliminating its first three rows gives the
two residual combinations
$$
 r_P=(-20,-5,4,21,0)/21,\qquad r_N=(2,-3,-6,0,7)/7 .
$$
No masses are retuned between boxes. For a normalized external generator
the local $L_4^r,\ldots,L_8^r$ coefficients of the mass and kinetic terms,
in units $t^2/F_0^2$ and $t/F_0^2$, are
$$
\begin{aligned}
 V&=(0,0,32 b_a\operatorname{tr}D,32(\operatorname{tr}DA)^2,
 16\operatorname{tr}(DADA+D^2 A^2)),\\
 Z_{\rm kin}&=(16\operatorname{tr}D,8b_a,0,0,0).
\end{aligned}
$$
Acting on $V-b_a Z_{\rm kin}$ gives the common row
$(0,-8/3,0,32,16)$ times $400/21$ and $324/7$ respectively.
Thus $w=r_P-(100/243)r_N$ cancels every local term at this order.
The elimination of low-energy constants has prior art in
[Leutwyler, §§9–10](https://arxiv.org/pdf/2306.12227#page=12).
Indeed $(r_P+r_N)T$ gives $b_i^2(2/3,2/3,2/3,-1,-1)_i$ as in Eq. (28).
Volume differences alone cancel local trees even for an individual pole.

The five weights $c=wT=(6500,1500,-22308,-5292,19600)/243$ sum to zero.
At order four $16\pi^2 F_0^2 C(\infty)/t^2=\sum_i c_i\log b_i
=1.11037986760\ldots$. By the
[periodic image representation](https://arxiv.org/pdf/1311.3531#page=5)
the shift of this quantity is
$$
 s_j=\sum_i c_i g_1(j\sqrt{b_i/b_P}),\qquad
 g_1(y)=4\sum_{\mathbf n\ne0}\frac{K_1(y|\mathbf n|)}{y|\mathbf n|}.
$$
Using the infinite-volume pole to set the lengths changes this expression
first at the next order. The three shifts are $-0.0455498211594$,
$-0.0217668181066$, $-0.00901996917724$. We will use the two differences
$$
 (A,B)=(s_4-s_6,s_5-s_6)=(-0.0365298519822,-0.0127468489293),\quad R=A/B .
$$
The verifier uses the cube $\|\mathbf n\|_\infty\le14$.
For $x\ge4k$ the integral for $K_1$ and
$1+u^2/2\le\cosh u\le\exp(u^2/2)$ give
$4K_1(x)/x\le e^{-4k}/k$. The omitted $24k^2+2$ points per shell sum to
at most $26q^{15}(15-14q)/(1-q)^2$ per $g_1$, $q=e^{-4}$.
With ball arithmetic the radius of $R$ is below $10^{-17}$. This bound
concerns the leading coefficient only.

## Controlling the first omitted order

A fixed nonzero mass scale needs additional input. For example, vary
$L_1^r$ at fixed subtraction scale and hold the other couplings fixed.
The Euclidean quartic $-4 L_1^r(\sum_a(\partial\phi_a)^2)^2/F_0^4$
gives a common kinetic correction that drops out by $w b=0$, plus
$-32 L_1^r\langle(\partial_0\phi_a)^2\rangle/F_0^4$ at rest.
At a spatial image $-\partial_0^2G=M^4 K_2(x)/(4\pi^2 x^2)$,
$x=M L|\mathbf n|$. Hence the order-six contribution to the scaled
shift varies by
$$
 32\,\delta L_1^r\,(t/F_0^2) U_j,\qquad
 U_j=4\sum_a w_a b_a^3\sum_{\mathbf n\ne0} K_2(x_a)/x_a^2,
 \quad x_a=j\sqrt{b_a/b_P}|\mathbf n|.
$$
The three $U_j$ are approximately $0.005971,0.011759,0.005412$.
The resulting first variation of the ratio is
$44.26\,\delta L_1^r\, t/F_0^2$. The five one-loop poles alone therefore
supply no universal numerical allowance for the next order at a single $t$.

There is a way to bound this contamination **without a prior on that
coupling**. Put $x=14t/(4\pi F_0)^2$. Form the vector $D(x)$ of
$C_4-C_6,C_5-C_6$ scaled by $16\pi^2 F_0^2/t^2$ at that mass. In the
continuum $p$ regime at fixed shape, through order six it has the form
$$
 D(x)=(A,B)+x(u+v\log x)+e(x).
$$
Here $u,v$ are unrestricted two-vectors. To see the log count, subtract
the two volumes before renormalizing. A two-loop difference has at least
one nonzero winding. After rescaling by $\sqrt t$, an overall local UV
divergence cancels. Only a one-loop subdivergence can leave a scale log.
A one-loop graph with an order-four insertion has a finite winding
difference. In pole iteration, wavefunction normalization and neutral
mixing, a difference of two products also contains at least one one-loop
difference with no scale log. The same applies to the change of lengths.
Purely local order-six trees cancel. This argument uses a common
mass-independent subtraction, positive scaled masses and isolated poles.
See [Bijnens and Rössler](https://arxiv.org/abs/1411.6384) for the
two-loop finite-volume structure in the isospin limit.

Project **each difference before division** with
$$
 \widehat D(x)=D(x)-4D(x/2)+4D(x/4).
$$
The weights sum to one and annihilate both $x$ and $x\log x$ exactly.
The bound on order-six bias in this projected pair is zero in this
expansion. At the original scale each component of the order-six term
is bounded by $|D_i(x)-\widehat D_i(x)|+4(E_i(x/2)+E_i(x/4))$
if $|e_i(y)|\le E_i(y)$, with measurement errors added to the contrast.
For the projected pair the remaining bound is
$E_i(x)+4E_i(x/2)+4E_i(x/4)$.
For example if $E_i(y)\le K y^2$ over these three points, absorbing
higher logs in the finite-range $K$, the bound is $2.25Kx^2$.
There is no assumption of uniform boundedness of the logarithms as
$x\to0$. Repeat with $x/8$ as the fourth point to test stability.
Agreement between adjacent projections alone cannot prove a remainder
bound.

## A precision budget and a pure-QCD ensemble design

For errors $a,b'$ on the two projected differences,
$$
 |R_{\rm obs}-R|\le
 \frac{|a-Rb'|}{|B|-|b'|},\qquad |b'|<|B|.
$$
For a **10% relative design goal**, assign each of statistics and all
systematics combined the limits $|b'|\le0.05|B|$ and
$|a-Rb'|\le0.045|A|$. The triangle inequality gives the goal including
the denominator. A sufficient common systematic cap per component is
$0.0004252$. At $x=0.1$ this would require $K\le0.01889$ if the
entire systematic budget went to the chiral remainder. A measured
denominator compatible with zero invalidates a finite ratio interval.

Stack the fitted squared energies by scale, box and species, with
covariance $\Sigma$. For scale weights $h=(1,-4,4)$ form
$$
 J=(h_k 16\pi^2 F_0^2/t_k^2)_k\otimes
 \begin{pmatrix}1&0&-1\\0&1&-1\end{pmatrix}\otimes w,
 \qquad S=J\Sigma J^T .
$$
For each contrast $d=(0,1)$ and $(1,-R)$ require
$\sqrt{-2\log(0.05)}\sqrt{d S d^T}$ below its statistical allocation
for a joint Gaussian 95% ellipse with known covariance. In practice
resample the joint fit and invert the contrast test over candidate
ratios, retaining any unbounded intervals. Include nuisance fits for
lengths, tuning and scales. The common normalization cancels. Relative
$t_k$ are fixed by the renormalized quark masses.

The [planning calculation](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/volume_precision.py)
assumes independent boxes and scales and common fractional standard
deviation $f$ for the squared energies modelled by $t b_a$.
Then $\|w\operatorname{diag}(b)\|_2=11.5689$ and the shared sixth box
induces correlation $1/2$ between the two differences. The maximum $f$
is about $1.14\,10^{-7}$ at $x=0.1$ alone, $6.34\,10^{-9}$ for
$(0.1,0.05,0.025)$ and $3.17\,10^{-9}$ for the next triplet.
With within-box fractional correlation $0.9$ the first triplet allows
$2.01\,10^{-8}$ since the common leading direction cancels. These are
requirements under specific covariance models. A pilot should measure
the projected covariance before a production run.

A concrete proposed simulation uses the following parameters.

1. Use a periodic Wilson gauge action, three dynamical positive-mass
   overlap determinants at vacuum angle zero, matched valence masses,
   periodic spatial and antiperiodic temporal quarks, with no photons.
   Sample topology and monitor autocorrelations. Tune the renormalized
   ratio $1:4:9$ at $x=0.1,0.05,0.025,0.0125$ using a common
   chiral-limit calibration. Keep the same action and bare masses
   across the three boxes at each spacing.
2. Determine $M_{P,\infty}$ from separate large volumes with a
   volume extrapolation. Aim at $a_{\rm lat}M_{P,\infty}=1/12,1/16,1/24$,
   hence $N_s=j(12,16,24)$ on the three meshes. Start at
   $T M_{P,\infty}=24$ and compare with 32. Interpolate small tuning
   offsets with propagated errors. Check the continuum extrapolation
   by adding a finer spacing and varying the cutoff terms. Require
   time extent, topology, tuning, fit and cutoff biases together with
   the higher chiral orders to satisfy the systematic budget.
3. Fit the three off-diagonal flavour channels and the full zero-momentum
   $3\times3$ matrix of $\bar q_f\gamma_5 q_f$ with several smearings.
   Include connected diagrams and all disconnected loop pairs, using
   low modes and independently diluted stochastic estimates for the
   remainder. Fit both light eigenvalues and include the singlet and
   excited-state contamination. Vary time ranges and operator basis.
   Block-resample configurations and loop noise through the complete
   analysis. [Kordov et al.](https://arxiv.org/abs/2110.11533) provide a
   mixing precedent with QED included.

This specifies a test, including a reason to stop after the pilot if the
variance is prohibitive. Neither attainable statistics nor a bound on
all orders of QCD follows from the one-loop prediction.

## Reproduction

Run in this directory with Python 3, SymPy, NumPy and SciPy.
Install python-flint for the optional ball enclosures.

~~~sh
python3 positive_volumes.py
python3 positive_volumes.py --arb
python3 volume_precision.py
~~~
