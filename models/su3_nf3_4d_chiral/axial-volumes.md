# An axial-current test of neutral mixing in a periodic box

**12 December 2026.** In three-flavour QCD the two neutral octet
poles couple to two independent diagonal octet currents. Choose the
currents along the leading mass eigenvectors. An orthogonal rotation
of the states would keep the two rows of decay constants orthogonal.
At one loop the row overlap has a definite sign for every strictly
ordered positive quark-mass ray with two isolated light poles. A
periodic box increases the overlap. Both statements follow from
convexity of a function of the three *charged-channel* squared masses.

We give an observation time at which the two poles have equal weight
in the axial correlator. This leads to a direct test of the overlap.
For sea masses in the ratio $1:4:9$, a scaled difference between two
boxes tends to $0.1860242721$. At an illustrative mass scale we
calculate a $-0.95\%$ correction to that signal from the full
three-Goldstone tree spectrum. This is one contribution at the next
order. We give a three-scale projection that removes that order and
a separate test using only two masses. No ensemble data enter the
predictions.

## The observable and its conventions

Work in four dimensions at zero vacuum angle without QED, with
periodic space and infinite time. Write $B_0 m_i=t d_i$,
$0<d_1<d_2<d_3$, $D=\operatorname{diag}(d_i)$, in a common
mass-independent scheme. Take $t$ small in the chiral $p$ regime.
Use the three-flavour theory with the singlet integrated out. Assume
the light and heavy neutral poles $P,N$ are isolated, with no decay
channel opening in the limit under study. Very hierarchical rays
may violate this assumption.

For Hermitian traceless generators use $\operatorname{tr} A_a A_b
=2\delta_{ab}$. The diagonal generators $A_P,A_N$ diagonalize the
leading neutral Hessian $\operatorname{tr}(D A_a A_b)$ with ordered
eigenvalues $b_P,b_N$. Orient both by positive first components.
The currents and rest-frame decay constants obey
$$
 J_\mu^a=\bar q\gamma_\mu\gamma_5\frac{A_a}{2}q,\qquad
 \langle 0|J_0^a|\alpha,\mathbf0\rangle=i E_\alpha F_{a\alpha},
 \qquad a,\alpha=P,N .
$$
Use state norm $2E_\alpha L^3$ and the usual continuation of the
temporal current to a positive Euclidean spectral measure. Phases can
be chosen real for $F$. Spatial components need not have the same
decay constants in a box. Define
$$
 G=F F^T,\qquad
 \rho=\frac{G_{PN}}{\sqrt{G_{PP}G_{NN}}}.
$$
Only the two specified columns enter. Each product in $G$ is a pole
residue with the energy factors removed. State signs cancel. Right
multiplication by any orthogonal matrix leaves $G$ unchanged. In
particular, $F=\operatorname{diag}(f_P,f_N)O$ would give $\rho=0$.
This tests that particular single-angle description in **specified
currents**. A rotation of the currents changes $G$ by conjugation and
can diagonalize it. Reversing one current reverses the sign. Positive
rescalings of the two rows leave $\rho$ unchanged. Measurements of
$G$ itself require the physical nonsinglet axial normalization.

The distinction between mixing of interpolating fields and
mixed-current pole residues is established in
[Maltman](https://arxiv.org/abs/hep-ph/9504252).
[Amorós, Bijnens and Talavera, §§2–3](https://arxiv.org/pdf/hep-ph/0101127#page=3)
treat all four neutral decay constants through two loops without
expanding the leading isospin angle.
[Kaiser and Leutwyler, Eq. (51)](https://arxiv.org/pdf/hep-ph/9806336#page=13)
use a row product for the different octet–singlet system.
[Bijnens and Relefors, §6](https://arxiv.org/pdf/1402.1385#page=8)
separate direct and mixing contributions in a box with twists.
Here the boundary conditions preserve flavour. We specialize the
currents, derive the sign and volume dependence, and construct the
finite-time measurement.

## The one-loop row product

At tree level $F=F_0 I$. At the next order its antisymmetric part
drops out of $G$. This includes the rotation required to diagonalize
the canonically normalized mass matrix. The local kinetic and current
terms from $L_4^r,L_5^r$ have off-diagonal entries proportional to
$\operatorname{tr}(A_P A_N)$ and $\operatorname{tr}(D A_P A_N)$.
Both vanish. Local potential terms can change the rotation. They
cannot contribute to the row product at this order.

For a direct loop calculation let $H=\sum A_a\phi_a/F_0$. With a
common current sign chosen to give $F_0$ at tree level, use
$$
 J_\mu^a=\frac{F_0^2}{4i}\operatorname{tr}
 A_a(\partial_\mu U\,U^\dagger+U^\dagger\partial_\mu U).
$$
In the [square-root chart](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/positive-volumes.md),
$U=(\sqrt{1-H^2}+iH)\exp[-i\operatorname{tr}(\arcsin H)/3]$.
The phase derivative drops out of this trace. The terms through cubic
order inside the parentheses, modulo the identity, are
$2i\partial_\mu H+iH\partial_\mu H H$. A derivative on one
contracted field gives zero by inversion. For external generators
$A,A'$ and a real internal generator $B$, the direct vertex and
wavefunction correction to $F/F_0$, multiplying a scalar tadpole
divided by $F_0^2$, sum to
$$
 \frac14\operatorname{tr}(ABA'B)
 -\frac1{16}\operatorname{tr}(\{A,B\}\{A',B\})
 =\frac1{16}\operatorname{tr}([A,B][A',B]).
$$
In exponential coordinates the direct and wavefunction coefficients
of the commutator trace are $1/12$ and $-1/48$, respectively.

A diagonal internal generator commutes with both currents. For
each off-diagonal pair $ij$ sum the two real generators. Write
$p_i=(A_P)_{ii}$, $n_i=(A_N)_{ii}$ and
$$
 z_{ij}=d_i+d_j,\qquad
 R_{ij}=-\tfrac14(p_i-p_j)(n_i-n_j).
$$
The three squared masses are $t z_{ij}$ at leading order. The
subtracted scalar tadpole of squared mass $t z$ is
$t z[\log(t z/\mu^2)+g_1(L\sqrt{t z})]/(16\pi^2)$ up to a common
scheme constant times $t z$. Thus at fixed $L\sqrt t$,
$$
 \begin{aligned}
 G_{PN}&=\frac{t}{8\pi^2}\mathcal H(L\sqrt t)
  +O\!\left(\frac{t^2}{F_0^2}(1+|\log(t/\mu^2)|^2)\right),\\
 \mathcal H(\ell)&=\sum_{i<j}R_{ij}z_{ij}
     [\log z_{ij}+g_1(\ell\sqrt{z_{ij}})],\\
 g_1(y)&=4\sum_{\mathbf m\in\mathbb Z^3\setminus\{0\}}
       \frac{K_1(y|\mathbf m|)}{y|\mathbf m|}.
 \end{aligned}
$$
The factor two in the product comes from the two equal symmetric
entries of the decay matrix. To this accuracy $\rho=G_{PN}/F_0^2$.
For the [finite-volume integral conventions](https://arxiv.org/pdf/1311.3531#page=5)
we use a positive Euclidean image propagator.

## Why the sign is fixed

In the order $12,13,23$ the three $z$'s increase. Tracelessness and
the two orthogonality relations give
$$
 \sum R_{ij}=0,\qquad \sum z_{ij}R_{ij}=0 .
$$
Indeed, multiplying the second sum by $-4$ gives
$3\sum_i d_i p_i n_i+(\sum_i d_i)\sum_i p_i n_i$. These identities
also remove the tadpole subtraction scale. In the traceless plane a
neutral eigenvector has components proportional to $1/(2d_i-b)$.
The zeros of $\sum_i(2d_i-b)^{-1}$ lie one in each successive
interval. With our orientation $p_1>0>p_2$ and $n_2>n_1>0$.
Consequently $R_{12}>0$ and the row is a positive multiple of
$$
 (z_{23}-z_{13},\; -(z_{23}-z_{12}),\; z_{13}-z_{12}).
$$
It acts positively on every strictly convex function of $z$.
In particular $z\log z$ gives $\mathcal H(\infty)>0$.

For each nonzero image the function replacing $z\log z$ is
$$
 \frac{4 z K_1(\ell\sqrt z |\mathbf m|)}
      {\ell\sqrt z |\mathbf m|}
 =\int_0^\infty\frac{du}{u^2}
   e^{-u z-\ell^2 |\mathbf m|^2/(4u)} .
$$
At every $u>0$ the row acting on $e^{-u z}$ is positive. The excess
over infinite volume is therefore a positive superposition of
exponentials in $\ell^2$. The positive masses and nonzero lengths
give convergence for every differentiated sum on compact intervals
away from zero. The excess is strictly completely monotone. In
particular for $0<j<k<l$ proportional to the lengths, denoting
the corresponding values by $\mathcal H_j$, one gets
$$
 \frac{\mathcal H_j-\mathcal H_l}{\mathcal H_k-\mathcal H_l}
 >\frac{l^2-j^2}{l^2-k^2}.
$$
This is a statement about the leading chiral coefficient. Equal
quark masses can restore a symmetry that makes the overlap vanish.

## A contrast invisible to the five masses

Take $d=(1,4,9)$ and use the squared rest energies $X,Y,Z,P,N$ in
the order $12,13,23$, light neutral, heavy neutral. Here
$$
 b=(5,10,13,14/3,14),\qquad
 p=(5,-4,-1)/\sqrt{21},\qquad n=(1,2,-3)/\sqrt7.
$$
Write $j=L\sqrt{t b_P}$ to leading order. With
$g_i(j)=g_1(j\sqrt{b_i/b_P})$ the result reads
$$
 \mathcal H_j=S\cdot(\log b+g(j)),\qquad
 S=\frac{(45,-240,195,0,0)}{28\sqrt3}.
$$

| $j$ | $\mathcal H_j-\mathcal H_\infty$ | $\mathcal H_j$ |
|---:|---:|---:|
| 2.5 | 0.4089841302 | 0.8207463924 |
| 3 | 0.1894634189 | 0.6012256811 |
| 4 | 0.0461173947 | 0.4578796569 |
| 5 | 0.0122829882 | 0.4240452504 |
| 6 | 0.0034391468 | 0.4152014090 |
| $\infty$ | 0 | 0.4117622622 |

The [five-mass calculation](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/positive-volumes.md)
gives the matrix $T$ of five diagonal pole responses to these same
five tadpole functions. It has rank four, with
$$
 (39,-52,25,0,0)T=0,\qquad
 T v=0,\quad v=(507,-338,125,0,0)^T.
$$
Since $S v=3055\sqrt3/2$, adjoining the current measurement gives
rank five. This concerns the linear responses to the five internal
species. A single physical change of $L$ varies all the tadpoles
together. The calculation does not assume five independently
adjustable box parameters.

## Measuring the overlap at one Euclidean time

Let $C_{ab}(\tau)$ be the zero-spatial-momentum temporal axial
two-point function, spatially integrated at the sink. For $\tau>0$
the two-pole contribution is
$$
 C^{(2)}_{ab}(\tau)=\tfrac12\sum_{\alpha=P,N}
  E_\alpha e^{-E_\alpha\tau} F_{a\alpha} F_{b\alpha}.
$$
The two kinematic weights cross once, at
$$
 \tau_* =\frac{\log(E_N/E_P)}{E_N-E_P},\qquad
 K_*=E_P e^{-E_P\tau_*}=E_N e^{-E_N\tau_*}.
$$
Then $2C^{(2)}(\tau_*)/K_*=G$ exactly. The corresponding normalized
mixed correlator gives $\rho$. At generic times a state rotation
alone can generate a mixed correlator. At this time it cancels.
The ratio $E_N/E_P$ tends to $\sqrt3$ on our ray, so
$E_P\tau_*\to\kappa=\log(\sqrt3)/(\sqrt3-1)=0.75036615$.

Two lattice times bracketing the crossing suffice. Let $u_i$ be the
difference of the light and heavy kinematic weights at time $\tau_i$.
The weights $(u_2,-u_1)/(u_2-u_1)$ are positive and make the two
weighted kinematic factors equal. Apply the same linear combination
to every matrix entry before division by the common factor.
Varying the bracket probes excited states.

For an independent check, suppose the remaining spectrum starts at
a known $E_+>E_N$ and the correlator has a positive spectral measure.
Let $U_\delta$ shift time forward by $\delta>0$. Form
$$
 D_\delta=(1-e^{\delta E_P}U_\delta)
          (1-e^{\delta E_N}U_\delta),\qquad
 c_+=\prod_{\alpha=P,N}(1-e^{-\delta(E_+-E_\alpha)}).
$$
This annihilates both poles and multiplies each remaining exponential
by at least $c_+>0$. Each omitted diagonal entry is bounded by
$D_\delta C_{aa}/c_+$. The mixed entry is bounded in absolute value
by the geometric mean of these two caps. The same proof applies to
the positive interpolation. This conditional bound needs a justified
threshold and propagated energy and correlator errors. At finite
temporal extent the thermal trace needs its own control. The bound
can be weak when the third level approaches the second.

For a direct chiral test even the heavy neutral fit can be avoided.
Use $M_* =\sqrt{b_P/b_X}\,M_{X,\infty}$ to set $M_*L_j=j$ and define
the inclusive measurement
$$
 \widetilde G_j=\frac{2e^\kappa}{M_*}
   C_{PN}(\kappa/M_*;L_j).
$$
The clock and normalization then differ from the exact crossing by
relative chiral corrections. Both mixed residues already vanish at
tree level. The change first affects the next order. The same limit
holds with $M_{P,\infty}$ as scale. A fixed timing error would not
disappear. Use a common scale across the boxes and propagate timing
uncertainty. For example, a common additive shift $u$ in $M_*\tau$
at fixed prefactor gives logarithmic slope $-1.5584$ at $u=0$ for the
$3-6$ difference. To obtain it, set
$\Theta=T_{PN}/(b_N-b_P)$ using the canonical mixing row in the
five-mass calculation. In its coordinates the two mixed residue
shifts, in units $t/(16\pi^2)$, are $(S-\Theta)\cdot\Delta g$ and
$(S+\Theta)\cdot\Delta g$. Multiply them by $e^{-u}$ and
$e^{-\sqrt3 u}$ respectively. Only the sum at the crossing is
needed for the sign theorem.

## A two-box test with controlled order counting

Take three mass scales $t_k=\lambda_k t$ with
$\lambda=(1,1/2,1/4)$ and $h=(1,-4,4)$. Use the charged squared
energy $X_6$ in the larger box at each mass. Our proposed test is
$$
 \boxed{\displaystyle
 \lim_{t\downarrow0}8\pi^2 b_X
 \frac{\sum_k h_k (\widetilde G_3-\widetilde G_6)(t_k)/\lambda_k}
      {\sum_k h_k X_6(t_k)/\lambda_k}
 =\mathcal H_3-\mathcal H_6=0.1860242721\ldots .}
$$
The same test applies to separately fitted $G_{PN}$. The denominator
retains a leading squared mass. The normalization $F_0$ cancels
already in the absolute mixed row product at one loop. A simpler
alternative with no axial currents uses the ratio of the two shifts
$P_3-P_6$ and $X_3-X_6$. For that test replace $1/\lambda_k$ by
$1/\lambda_k^2$ in both sums and drop the prefactor. The limit
is $1.089990197\ldots$.

To check the projection put $x=14t/(4\pi F_0)^2$. Divide both axial
sums including their prefactors by $b_X t$. Each unprojected
component then has form
$$
 y(x)=y_0+x(a+b\log x)+e(x).
$$
For the denominator this is ordinary one-loop mass counting.
For the numerator the order-six pole terms are volume differences.
An overall UV divergence cancels and only a one-loop subdivergence
can multiply a winding correction by a log. In products of one-loop
terms at least one difference is log-free. This includes the clock
and length corrections from a common infinite-volume scale. Local
order-six terms cancel. Three-Goldstone states enter here at tree
level with no log, as shown below. This log count would generally
fail for an unsubtracted single box. It also assumes a continuum
limit, infinite time and fixed dimensionless box shape.

The weights preserve the constant and kill $x,x\log x$.
If $|e(\lambda_k x)|\le K(\lambda_k x)^2$ over these masses, the
remaining error is at most $2.25Kx^2$ per component, allowing a
different $K$ for each. Logs beyond the calculated order must be
included in these finite-range bounds. A fourth, lighter scale
tests stability. Power counting alone supplies no numerical $K$.

## Computing the small mixed entry

The flavour cancellation can be performed on each gauge configuration.
Write $C_i$ for the connected contraction of unit flavour $i$ and
$L_i$ for its loop, with the usual Wick signs assigned to the connected
and disconnected terms. Apart from $1/(28\sqrt3)$, the connected
combination is $5C_1-8C_2+3C_3$. The two loops to multiply are
$$
 5(L_1-L_2)+(L_2-L_3),\qquad (L_1-L_2)+3(L_2-L_3).
$$
Use independent noise for the two factors, with correlated mass
differences within each. See [Giusti et al. on split-even
estimators](https://arxiv.org/abs/1903.10447).

For a mass-linear Dirac operator $D_0+mK$ write $S_i=(D_0+m_i K)^{-1}$.
Then $S_i-S_j=(m_j-m_i)S_i K S_j$. If the subtracted bare masses are
$m(1,4,9)$ and the insertions are mass independent, write
$C_i=\mathcal B(S_i,S_i)$ for a common bilinear contraction. The second
divided difference gives the exact identity
$$
 \begin{aligned}
 5C_1-8C_2+3C_3=120m^2\big[&
 \mathcal B(S_1,S_{123})+\mathcal B(S_{12},S_{23})\\
 &+\mathcal B(S_{123},S_3)\big],\qquad
 S_{ij}=S_i K S_j,\quad S_{123}=S_1 K S_2 K S_3 .
 \end{aligned}
$$
This keeps the cancellation explicit even with stochastic estimates.
The low modes can grow as the masses fall, so the factor $m^2$ alone
implies no variance bound. With mass-dependent improvement or a
different bare mass relation, include those terms before differencing.

## How precise would the test have to be?

Use the [same error criterion as for the five masses](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/positive-volumes.md).
Express the projected axial numerator and denominator in units
$b_X t$, with target $(R,1)$. For errors $(a,b')$ require separately
for statistics and for combined systematics
$$
 |b'|\le0.05,\qquad |a-R b'|\le0.045|R|.
$$
Adding the budgets gives a $10\%$ relative ratio bound. At $x=0.1$
a sufficient common component cap for systematics at $j=3$ is
$0.045R/(1+R)=0.00706$ approximately. For a known Gaussian covariance
use $\sqrt{-2\log .05}$ times each contrast standard deviation
for a joint $95\%$ ellipse. In practice resample the full analysis,
including the current normalization, common scale and clock.

The following planning numbers assume independent entries, boxes and scales,
$x=0.1,0.05,0.025$, and fractional standard deviation $0.001$ on
$X_6$. The two axial columns use **alternative** noise assumptions.
The first gives the permissible common absolute standard deviation
of $\widetilde G_j/F_0^2$. The second assumes a common fractional
error on each mixed entry, modeled at its leading value.
The last column instead assumes independent equal fractional errors
on the individual squared energies $P,X$ in the mass-only test.

| Boxes | Axial $R$ | Absolute SD | Fractional SD | Shift ratio | Mass SD |
|---|---:|---:|---:|---:|---:|
| 2.5, 6 | 0.405545 | $3.99\,10^{-6}$ | 0.00134 | 1.11552 | $9.63\,10^{-6}$ |
| 3, 6 | 0.186024 | $1.83\,10^{-6}$ | 0.000774 | 1.08999 | $3.91\,10^{-6}$ |
| 4, 6 | 0.042678 | $4.20\,10^{-7}$ | 0.000210 | 1.03190 | $7.48\,10^{-7}$ |

For example, the denominator variance is $33(0.001)^2$. At
absolute noise $f$ the numerator variance is
$2(7f/x)^2\sum_k(h_k/\lambda_k)^2$.
At fractional noise $f$ it is
$33 f^2(\mathcal H_j^2+\mathcal H_6^2)$.
The mass-only $3,6$ test tolerates about 617 times the fractional
squared-energy noise of the earlier $4,5,6$ five-mass combination
under its independent-error model. The two tests probe different
combinations. Axial and mass errors cannot be compared directly.
Mixed neutral correlators require the disconnected contractions,
and cancellation between contractions may invalidate the fractional
model. Measure the covariance in a pilot. Smaller boxes increase
the signal but also raise the importance of higher orders. At
$x=0.1$, $F_0L_3$ is only about 1.31 at leading order.

## What enters at a time this early?

At fixed $M_*\tau>0$ any state with a nonvanishing mass in the
chiral limit is exponentially suppressed as $t\to0$. The ordinary
axial current couples first to one and three Goldstone bosons.
For three particles the two momentum sums give order $p^6$, the
three normalization factors $p^{-3}$, and the two current amplitudes
$p^2/F_0^2$, where $p\sim\sqrt t$. Relative to a diagonal pole of
order $F_0^2p$ this is $p^4/F_0^4$. Relative to the mixed signal
it is only one chiral order down.

We calculate this contribution explicitly. Use exponential
coordinates, $U=\exp(i\Phi/F_0)$, $\Phi=\sum A_i\phi_i$. For
three external fields with generators $B_1,B_2,B_3$ define
$$
 \begin{aligned}
 W_a&=\tfrac16\sum_{\sigma\in S_3}
   \operatorname{tr}(D A_a B_{\sigma_1}B_{\sigma_2}B_{\sigma_3}),\\
 c_{ar}&=\tfrac1{12}\sum_{\sigma:\sigma_3=r}
   \operatorname{tr}\big(A_a[B_{\sigma_1},[B_{\sigma_2},B_r]]\big).
 \end{aligned}
$$
In units $M=\sqrt{t b_P}$ let $e_r$ be the three energies,
$E=\sum e_r$. The temporal matrix element, up to a common phase,
is $-t H_a/(M F_0)$ with
$$
 H_a=\frac{E W_a-b_a\sum_r c_{ar}e_r}{E^2-b_a/b_P}.
$$
For the derivation, the cubic part of the current gives
$-M\sum c_{ar} e_r/F_0$. Write the strong four-field vertex with
one incoming virtual field $a$ as $t V_a/F_0^2$. Its exchange adds
$-M E V_a/[F_0(E^2-b_a/b_P)b_P]$.
The axial Ward identity gives
$V_a=W_a-b_P E\sum c_{ar}e_r$.
Indeed the divergence along a diagonal generator is proportional to
$tF_0^2\operatorname{tr}(D A_a\sin(\Phi/F_0))$.
The verifier independently expands the strong vertex from
$t\operatorname{tr}(D\Phi^4)/24$ and
$\operatorname{tr}([\Phi,\partial_\mu\Phi][\Phi,\partial^\mu\Phi])/48$
after stripping $1/F_0^2$, and checks this identity at rest and
at nonzero momenta.

For integer triples of momenta $\mathbf n,\mathbf m,-\mathbf n-\mathbf m$
and all ordered octet flavour triples take
$e_r=\sqrt{b_r/b_P+(2\pi/j)^2 |\mathbf n_r|^2}$. The two independent
momentum sums carry $L^{-6}$. The factors $1/3!$, $\prod(2M e_r)^{-1}$
and the crossing normalization give
$$
 \frac{\delta\widetilde G_j^{(3)}}{F_0^2}
 =\left(\frac{t}{F_0^2}\right)^2 Q_j,\qquad
 Q_j=\frac1{24 j^6}
 \sum\frac{H_P H_N}{e_1 e_2 e_3}e^{-\kappa(E-1)} .
$$

| $j$ | $Q_j$ from triples at rest | $Q_j$ with all momenta |
|---:|---:|---:|
| 3 | $-1.87827\,10^{-5}$ | $-1.42242\,10^{-5}$ |
| 4 | $-3.34292\,10^{-6}$ | $+2.05063\,10^{-6}$ |
| 6 | $-2.93480\,10^{-7}$ | $+5.57743\,10^{-6}$ |

Keeping only states at rest gets the sign wrong in the larger
boxes. A mixed spectral weight can have either sign even when each
matrix contribution is positive semidefinite. At $x=0.1$ the
unprojected $3-6$ test shifts by $-0.001764$, or $-0.948\%$ of
its leading prediction, from this mechanism alone.
The term scales as $x$ in the scaled numerator and cancels in
the projected test. It gives no bound on the other two-loop terms.
In the equal-mass two-flavour diagonal limit the code reproduces
the at-rest coefficient $5/512$ of
[Bär and Golterman, Eq. (3.16)](https://arxiv.org/pdf/1209.2258#page=8).

For a truncation check retain all three momentum norms at most $N$.
In a shell where the largest norm lies in $[k,k+1)$ there are at
most $(2k+1)^6$ ordered momentum pairs. Set $c=2\pi/j$. Then
$E\ge2ck$, $e_1e_2e_3\ge c^2 k^2/2$ and
$E^2-b_a/b_P\ge2E^2/3$. The generator operator norms are at most
$\sqrt2$, so $|W_a|\le56$, $|c_{ar}|\le8$ and
$|W_a-b_a c_{ar}|\le168$. The omitted absolute contribution is
bounded by
$$
 \frac{9\cdot8^3\cdot168^2 e^\kappa}{8\cdot24 c^4j^6}
 (2+1/N)^6\sum_{k=N}^\infty k^2 e^{-2\kappa c k}.
$$
This is below $3\,10^{-12}$ for the cuts $13,18,26$ used at
$j=3,4,6$. It bounds the momentum tail alone. The code uses
floating-point sums and also checks the one-loop Bessel values by
independent proper-time quadrature.

## Reproduction

Run in this directory with Python 3, SymPy, NumPy and SciPy.
The [verifier](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/axial_volumes.py)
imports the generator and quadratic-vertex routines from
[positive_volumes.py](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/positive_volumes.py).

~~~sh
python3 axial_volumes.py --triples
~~~
