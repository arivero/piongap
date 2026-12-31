---
title: "Pions without quarks at short distances"
subtitle: "An autonomous compact action, a Gaussianity criterion and matched lattices in two, three and four dimensions"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

We start directly from the two-flavour chiral field
$U=\sigma\,1+i\boldsymbol\tau\cdot\boldsymbol p$.
There are no fermion determinants, gauge links or fluctuating
radial lengths. We exhibit a continuum trajectory giving three
free massive pion fields and the correct physical transfer gap.
Its stiffness diverges.

For the harder question at fixed finite stiffness we give an
exact reduction. Match the transverse second-moment mass and
a source response on a physical torus. All renormalized
spin moments then have subsequential limits. **A single
susceptibility ratio tends to one if and only if all these
limits are Gaussian.** The proof passes from the spatially
constant mode to every smeared field using two orthogonal
planes of the spin and a correlation inequality.

The equivalence persists when the physical box also
grows. In that case the longitudinal and transverse
covariances detect a nonzero four-pion correlation on
disjoint supports. A separate tail test on the transverse
covariance decides the vacuum gap. At and
above four dimensions a non-Gaussian relativistic limit
would force the cumulative transverse and longitudinal
spectral weights to change their ordering. We give a
finite-energy test of this condition. We also construct
a matched quantum rotor, evaluate the large-component
limit and measure the four-component model in $D=2,3,4$.

Existence of a probability field, existence of a
relativistic interacting continuum theory and existence of a
positive mass gap are separate conclusions. We state the
remaining estimates for each. The four-dimensional finite-size
results test a proposed ultraviolet behaviour. They do not
establish four-dimensional triviality.

## 1. The action and the target

Take a periodic hypercubic lattice of side $L$ in each of $D$
Euclidean directions, $V=L^D$, with $n_x=(\sigma_x,p_x^1,
p_x^2,p_x^3)$ distributed by
$$
     \frac1Z\exp\left(\beta\sum_{\langle xy\rangle} n_x\cdot n_y
                   +h\sum_x\sigma_x\right)
                         \prod_x d\Omega_3(n_x) .
 \tag{1}
$$
Here $d\Omega_3$ is uniform probability on the unit three-sphere,
and $\beta,h\ge0$. The group $SU(2)$ is the target of the
pion field. Its use introduces no gauge symmetry. The
identification with a vector spin gives an exact regulator for
the two-derivative nearest-neighbour action with a common
explicit breaking. It selects a particular completion to lattice
momenta. Results using its ferromagnetic signs do not bind every
possible chiral action.

Our ultraviolet question is intrinsic. Can a field with
propagating pions and a nonvanishing interaction remain when
the spacing goes to zero at fixed physical measurements?
A low-energy Lagrangian used below a finite cutoff need not have
this property. A continuum quark theory restricted to its pion
operators would supply correlation functions by a different
construction.

The physical vacuum here has zero density. Maximizing nuclear
binding per nucleon concerns sectors of nonzero baryon number.
No minimum over nuclei at fixed matter content enters an
excitation gap above this vacuum. For the zero-temperature spin
system see the separate proof [*The full transfer gap from one
pion correlator*](https://github.com/arivero/piongap/blob/6272365fbc7ac21863ac747589bd30936a9c9f38/lattice/pion-spin/gap.md). The present finite tori have a finite **time**
period. We do not fit energies to their spatial-size dependence.

### A finite-volume scheme

Let $S=\sum_x n_x$, $M=\langle S_\sigma\rangle/V$ and define
$$
 \begin{split}
 \chi_T&=V^{-1}\langle S_1^2\rangle,\qquad
 \chi_L=V^{-1}\operatorname{Var}S_\sigma,\qquad
 R=\chi_L/\chi_T,\\
 \chi_{4,T}&=V^{-1}
       \big(\langle S_1^4\rangle-3\langle S_1^2\rangle^2\big).
 \end{split}
$$
$L$ as a subscript on $\chi$ denotes longitudinal. Use the
mean of the transverse Fourier susceptibilities at the
$D$ lowest positive axis momenta, denoted $G_1$. For example
the contribution on axis one is
$V^{-1}\langle|\sum_x e^{2\pi i x_1/L}p^1_x|^2\rangle$.
Define the second-moment length in lattice units and the
two matching variables by
$$
       \xi_T^2=\frac{\chi_T/G_1-1}{4\sin^2(\pi/L)},
       \qquad z=\frac{L}{\xi_T},\qquad Y=h M V .
 \tag{2}
$$
Use $z=2$ and $Y=4$ for the measurements. The proofs of
compactness and the criterion below work for any fixed
$0<z,Y<\infty$.

The symmetry of the integral with a uniform four-component
source gives
$$
 \chi_T=\frac{M}{h},\qquad
 \chi_{4,T}=\frac{3}{h^2}(\chi_L-\chi_T).
 \tag{3}
$$
Indeed adding a transverse source $t$ replaces $h$ by
$\sqrt{h^2+t^2}$. Differentiate the log partition function
twice and four times at $t=0$. Hence
$$
 \boxed{\quad g_4=-\frac{\chi_{4,T}}{\chi_T^2\xi_T^D}
                    =\frac{3z^D}{Y}(1-R).\quad}
 \tag{4}
$$
This measures the zero-momentum connected four-pion function
in a dimensionless normalization. For comparison with the
usual residue and stiffness language put
$Z_T=\chi_T/\xi_T^2$ and $F_2^2=a^{2-D}M^2/Z_T$.
At physical side $\ell=aL$,
$$
               m_2\ell=z,\qquad F_2^2\ell^{D-2}=Y/z^2 .
$$
Here $m_2=1/(a\xi_T)$. These are two-point normalization
conditions. They do not presume a single particle saturates
the axial current or identify $F_2$ with a measured pole decay
constant. The explicit breaking stays in the problem. A
spontaneously broken chiral limit with massless Goldstone
modes would be a different gap test.

The tuning exists on each fixed torus. For given $\beta$ the
map $h\mapsto h\langle S_\sigma\rangle$ increases strictly
from zero to infinity. Its derivative is
$\langle S_\sigma\rangle+h\operatorname{Var} S_\sigma$.
The positive root for $Y$ varies continuously in $\beta$.
At $\beta=0$ the ratio $G_1/\chi_T$ is one. At fixed $L$,
as $\beta\to\infty$ all spins align, the ratio goes to zero
and the tuned $h$ tends to the corresponding single-rotor
value divided by $V$. This follows by concentration on the
maximizers of the continuous bond sum and rotational symmetry
at zero field, then bracketing the field root by fixed positive
values. Continuity supplies every intermediate ratio. The
argument needs no assumption of uniqueness in $\beta$.

## 2. A direct continuum construction with divergent stiffness

First remove the finite stiffness condition. We give an
explicit ultraviolet trajectory of (1). Its weakness as a
model of interacting pions is a useful diagnostic.

Fix the physical box, use a reference length as unit and let
the dimensionless spacing be $a\downarrow0$. Fix $m>0$ and take
$$
       \mu=am,\qquad \beta=a^{-(3D+6)},\qquad h=\beta\mu^2,
       \qquad \phi_x=\sqrt\beta\,p_x .
 \tag{5}
$$
The large exponent is for a simple error estimate. It is not
a threshold. The continuum field is obtained by smearing
$a^{-(D-2)/2}\phi_x$ with volume element $a^D$.

**Proposition 1.** At fixed physical torus all smeared moments
in (5) converge to those of the free massive triplet. On an
infinite time cylinder at fixed physical spatial size the
transfer gap converges to $m$. The subsequent infinite-space
limit is the ordinary free relativistic theory.

*Proof for the measure.* Subtract the constant action at
alignment. In a northern coordinate chart the action is the
Gaussian action
$$
       S_0=\tfrac12\sum_{\langle xy\rangle}|\phi_x-\phi_y|^2
                         +\tfrac12\mu^2\sum_x|\phi_x|^2
$$
plus the nonnegative terms
$$
        \tfrac{\beta}{2}\sum_{\langle xy\rangle}(\sigma_x-\sigma_y)^2
                  +\tfrac{\beta\mu^2}{2}\sum_x(1-\sigma_x)^2 .
$$
This identity follows from $2(1-\sigma)=|p|^2+(1-\sigma)^2$.
After discarding a common constant in the volume element, the
Jacobian per site is $(1-|\phi|^2/\beta)^{-1/2}$. Both signs
of $\sigma$ are allowed initially.

Take $N$ the number of sites, and put
$B^2=C N\log\beta/\mu^2$ for a sufficiently large constant $C$.
The core has every sign positive and $|\phi_x|\le B$.
On it $B^2/\beta\to0$. The logarithm of the density ratio
to the Gaussian is bounded in absolute value by
$$
       O_D\big(N(B^2+B^4)(1+\mu^2)/\beta\big)
                       =O(a^2\log^2(1/a)) .
 \tag{6}
$$
Outside the core at least one field term costs
$\mu^2 B^2/2$ or more, since a southern sign costs $h$.
The total chart volume with the two signs is at most
$(C_0\beta^{3/2})^N$ by integrating the Jacobian. The
Gaussian integral is at least $e^{-C_1 N}$ by integration
on a fixed unit cube per site. For the Gaussian tail itself
keep half the mass term to integrate and use the other half
for suppression. Its bound is
$e^{-\mu^2 B^2/4}(C_2/\mu)^{3N}$ before division by the
partition function. These estimates give errors smaller than
every fixed power of $a$ for large enough $C$. The same
bounds allow polynomial insertions of any fixed degree,
by the compact spin bound and Gaussian moment estimates.

The Gaussian covariance of a smooth smear stays bounded
by the inverse physical mass squared times its discrete
$L^2$ norm. Cauchy–Schwarz therefore permits the error
(6) inside every fixed smeared moment. Fourier convergence of
the discrete Laplacian gives the massive Gaussian torus
covariance and Wick's rule gives the higher limits.

*Proof for the gap.* Use the symmetric transfer with half
the spatial and field cost on each end. Conjugate the slice
measure to Lebesgue measure in $\phi$ on each sign chart,
putting a square root of the Jacobian on each side. Embed
by zero outside the chart domain. Suppress one common scalar
normalization. Put the free Gaussian transfer $T_0$ in the
all-northern branch and zero on every other branch.
Use $N$ now equal to the spatial number of sites, retaining
the same definition of $B$. In the core the absolute
pointwise difference of the kernels is at most
$O(a^2\log^2(1/a))$ times the positive Gaussian kernel
by the preceding estimates. Testing against absolute values
gives the same bound times $\|T_0\|$ in operator norm.

For the excluded kernels use Hilbert–Schmidt norm. Squaring
restores a full chart Jacobian at each end, and the half
field costs now give a full field penalty. The same volume
and tail bounds apply with two slices, increasing $C$ if
needed. The Gaussian transfer norm is at least $e^{-C_3N}$
by testing a unit cube. In total the relative transfer
error is $o(a)$. The first two eigenvalues in units of
$\|T_0\|$ therefore change by $o(a)$.

The free transfer factors over the spatial normal modes.
A mode with lattice spatial eigenvalue $\lambda$ has adjacent
level ratio $e^{-E}$ with
$2\cosh E=2+\mu^2+\lambda$ by the Gaussian oscillator kernel.
The smallest $E$ is $2\operatorname{arsinh}(\mu/2)$.
Dividing by $a$ and taking the limit proves the assertion.
All constants may depend on the fixed physical box.
Taking spatial volume to infinity afterwards leaves the
standard massive free gap. $\square$

The stiffness in (5) diverges and all connected correlations
above order two vanish in the limit. In $D>2$ taking $m$ to
zero *after* infinite volume also gives a massless free triplet.
In $D=2$ use massless derivatives or neutral vertices with an
infrared prescription. Thus a standalone continuum construction
can be made without quarks. Keeping a physical pion interaction
is the additional problem.

## 3. Finite stiffness and a uniform bound at every order

Return to (2) with fixed $z,Y>0$ on tori rescaled to side
one. It is convenient to include the longitudinal coordinate
when discussing subsequential limits. Set
$$
          X^j_L(f)=\frac{h}{\sqrt Y}
                       \sum_x f(x/L)n_x^j,\qquad
           n^0=\sigma,\quad n^i=p^i\ (1\le i\le3).
 \tag{7}
$$
In particular $\langle X^1_L(1)^2\rangle=1$. The subscript
zero on an expectation in this section denotes removal of
the source, **keeping** the normalization (7) of the matched
ensemble.

The [rotator inequalities of Dunlop](https://doi.org/10.1007/BF01608730)
are particularly useful in four **internal** components,
independently of the spatial dimension. We use the two-plane
argument in Section 2 of *The full transfer gap from one pion
correlator*. Split the spin into planes
$(\sigma,p^3)=\sqrt u\,(\cos\alpha,\sin\alpha)$ and
$(p^1,p^2)=\sqrt{1-u}\,(\cos\theta,\sin\theta)$.
The $u$ variables have an associated measure. Conditional
on them, the angle systems are independent ferromagnetic
plane rotators. The expectation of a Fourier cosine
of any integer linear combination of the angles is
nonnegative and increasing in the nonnegative couplings
and in the aligned cosine fields.

Two consequences will be used. First the transverse
two-point function $G_{xy}$ decreases in each nonnegative
longitudinal field $h_j$. More generally a product of an
even number of $p^1$ coordinates has conditional expectation
decreasing in the $u$ variables. Expand each cosine into its
two characters. The conditional mean of $\sigma_j$ increases
in $u$. Consequently
$$
     \partial_{h_j}\left\langle \prod_{l=1}^{2n}p^1_{x_l}
                          \right\rangle\le0,\qquad n\ge1 .
 \tag{8}
$$
The indices may repeat. The same argument for one site on
either side within the longitudinal plane gives nonnegative
longitudinal covariance. The rotational identity
$M_x=\sum_y h_y G_{xy}$ then gives $0\le\chi_L\le\chi_T$.
In particular $0\le g_4\le 3 z^D/Y$.

Second, at **zero** field put $A_x=\sigma_x+i p^3_x$,
$B_x=p_x^1+i p_x^2$. For arbitrary monomials $U$ in the $A$
variables and their conjugates, and $W$ in the $B$ variables
and their conjugates,
$$
            \langle U W\rangle_0-\langle U\rangle_0
                                      \langle W\rangle_0\le0 .
 \tag{9}
$$
The expectation of a complex character equals that of its
cosine. The conditional expectations are real, nonnegative
and respectively increasing and decreasing in the amplitudes
$u$. Their covariance has the stated sign by association.
Here “monomial” means a product with coefficient one. We
will use (9) term by term, before weighting the sites with
arbitrary test functions.

### Controlling the source functional

For arbitrary transverse real vectors $t_x$ one has
$$
 \log\left\langle\exp\left(\sum_x t_x\cdot p_x\right)
                                      \right\rangle_h
                 \le \frac{\chi_T}{2}\sum_x |t_x|^2 .
 \tag{10}
$$
Here the initial longitudinal field is uniform.
To prove this, first align the sources $(h,t_x)$ to the
longitudinal direction, keeping each length. This can only
increase $Z$. Indeed expand all bonds and sources. The
integrals of an even number of coordinates of the uniform
sphere are sums over pairings of Kronecker symbols with
positive coefficients, by rotational invariance or the radial
Gaussian integral. Odd degrees vanish. Each surviving
term is a positive coefficient times a product of source
dot products, with a possible positive closed-index factor.
Alignment bounds each such product from above by the
product of lengths.

Call the final lengths $H_x=\sqrt{h^2+|t_x|^2}$. Along any
increasing interpolation of the fields from $h$ to $H_x$,
use $M_x=\sum_y h_y G_{xy}$ at the current fields and the
monotonicity (8). Integration of $d\log Z=\sum M_x\,dh_x$
bounds the log change by
$\tfrac12\sum_{xy}G_{xy}(h)(H_xH_y-h^2)$.
Now $H_xH_y-h^2\le(|t_x|^2+|t_y|^2)/2$. Translation
invariance proves (10).

For (7) this gives the dimension-independent bound
$$
 \log\langle e^{X_L(\boldsymbol f)}\rangle_h
        \le \frac1{2V}\sum_x |\boldsymbol f(x/L)|^2
             \quad\text{for transverse tests}.
 \tag{11}
$$
There is also a simple uniform bound under the untilted law.
If $Z(t)$ denotes a uniform longitudinal source, convexity
gives $\log Z(h)-\log Z(0)\le hVM=Y$.
For $t\ge h$, monotonicity of $M(t)/t=\chi_T(t)$ gives
$$
     \log Z(t)-\log Z(h)\le
                      \tfrac12 V\chi_T(h)(t^2-h^2).
$$
Hence the zero-field exponential moment for a uniform
source $\lambda X_L^j(1)$ is at most
$\exp(Y+\lambda^2/2)$ for every component $j$ and real
$\lambda$. For any bounded test $f$, nonnegativity of
the raw coordinate correlations gives
$$
     \langle X_L^j(f)^{2n}\rangle_0
          \le\|f\|_\infty^{2n}
                         \langle X_L^j(1)^{2n}\rangle_0 .
 \tag{12}
$$
The latter sign property follows by expanding the original
weight with nonnegative bond coefficients. Hölder gives
uniform exponential integrability for any fixed list of
smeared components. Returning to the original law uses the
bounded-moment tilt $e^{\sqrt Y X_L^0(1)}$ divided by its
expectation. In fact the log cost of increasing $h$ by a
factor $c\ge1$ has the bounds
$$
  (c-1)Y\ \le\ \log[Z(ch)/Z(h)]\ \le\ (c^2-1)Y/2 .
 \tag{13}
$$

### Compactness on the physical torus

**Theorem 1.** Every matched sequence has a subsequence
converging in law as distributions on the unit torus, with
convergence of all smeared moments. Every such limit is
translation invariant, invariant under the hypercubic group,
and reflection positive in the time direction. Its transverse
two-point distribution is nonzero at separated times in the
sense of positive smearing.

For proof, (12) bounds the second moment of every Fourier
coefficient uniformly. Thus the mean squared Sobolev norm of
order $-s$ is bounded for any $s>D/2$. Compact inclusion
into order $-s'$ for $s'>s$ gives tightness. The exponential
bounds pass all polynomial moments and the source tilt through
a weakly convergent subsequence. Equivalently one can take
the subsequence at zero field and then tilt. Discrete
translations give all torus translations in the limit.
Reflection positivity follows by passing expectations of
polynomials on one half of the torus and their reflections.
At the cutoff it follows from the positive bond kernel
$e^{\beta n\cdot n'}$ by its exponential series. Use even sides.

The transverse covariance is a nonnegative measure of total
mass one as a function of displacement. Along every axis
its first Fourier coefficient tends by (2) to
$$
                \frac{z^2}{z^2+4\pi^2} .
$$
This is strictly below one, so the measure cannot be supported
only at zero time difference. It is also strictly above zero,
excluding a spatially constant field. This argument alone
allows a mixture of a constant mode with contact noise.
A stronger condition is given below.

This compactness result holds in any spacetime dimension.
The topology here is a **finite physical torus**. We have
not asserted uniqueness of subsequences, full rotation
restoration, infinite-volume clustering or scattering.

## 4. A single susceptibility ratio detects Gaussianity

**Theorem 2.** On the matched sequence with $Y,z$ fixed and
positive, the following are equivalent.

1. $R\to1$, or equivalently $g_4\to0$.
2. Every subsequential limit of the renormalized transverse
   pion fields is Gaussian.
3. Every subsequential limit of the four renormalized spin
   fields is Gaussian, including the longitudinal mean due
   to the tilt.

The assertion includes all joint correlations at nonzero
momenta. It does not impose a free-particle dispersion on a
Gaussian covariance.

**Proof.** Gaussian transverse moments force $R\to1$ by (4),
since the fourth cumulant of $X_L^1(1)$ is $-g_4/z^D$ and
all moments pass to the limit. It remains to obtain the joint Gaussian law
from $R\to1$.

*First, the total spin.* Under the normalized zero-field law
put
$$
         F_L(y)=\langle e^{\sqrt y X_L^0(1)}\rangle_0 .
$$
The even power series is entire in $y$, with compact-uniform
bounds from Section 3. Along a convergent subsequence write
its limit as $F$. All derivatives converge locally uniformly,
and $F(y)>0$ for real $y\ge0$. At source $\sqrt y X_L^0(1)$
the transverse moment is
$$
       \langle X_L^1(1)^{2n}\rangle_y
          =\frac{(2n)!}{n!}\frac{F_L^{(n)}(y)}{F_L(y)} .
 \tag{14}
$$
This follows by replacing $y$ with $y+t^2$ for the transverse
source. In this formula the normalization of $X_L$ is held
fixed when varying $y$. By (8) the functions
$G_n(y)=F^{(n)}(y)/F(y)$ satisfy $G_n'\le0$ on the whole
positive real axis. The tuning gives $G_1(Y)=1/2$.
The longitudinal variance at the tuned point tends to
$2G_1(Y)+4Y G_1'(Y)$. Thus $R\to1$ gives $G_1'(Y)=0$.

If $G_n'(Y)=0$ then $G_n''(Y)=0$, since the nonpositive
derivative has a maximum at the interior point $Y$.
Differentiate the recursion
$$
                         G_{n+1}=G_n'+G_n G_1 .
$$
It gives $G_{n+1}'(Y)=0$ and $G_{n+1}(Y)=G_n(Y)/2$.
Induction gives $F^{(n)}(Y)=2^{-n}F(Y)$ for all $n$.
Entirety and $F(0)=1$ imply $F(y)=e^{y/2}$. By $O(4)$
invariance the entire vector of **total** spins has a standard
Gaussian zero-field limit. The strict condition $Y>0$ was used
in the interior maximum argument. At zero field alone the
ratio $R$ would equal one by symmetry without implying this result.

*Second, every test function.* Apply (9) to any monomial in
the first complex plane and any monomial in the second plane,
allowing different positions and conjugates. Every term in
the difference of their joint moment and the product of their
moments has the same covariance sign when expanded as a sum
over those positions. Consequently for separately smeared
factors the absolute covariance is bounded by the product
of the suprema of the smearing functions times the absolute
covariance with every function set to one. The latter tends
to zero by the Gaussian total-spin result and independence
of its two planes. In the limit all mixed polynomial moments
across the two **processes** factor. Exponential integrability
implies independence, including of arbitrarily many different
smearings. This is stronger than independence of pairs of
components.

The two real two-component processes $A,B$ are therefore
independent, identically distributed, centred and of finite
variance under the limiting zero-field law. Rotation of the
planes gives $A\overset{\rm law}=(A+B)/\sqrt2$. Apply this
identity repeatedly to any finite list of linear measurements.
The ordinary central limit theorem forces a joint Gaussian
law. The tilt by $e^{\sqrt Y X^0(1)}$ changes only its mean.
This proves the assertion. $\square$

As a consequence, a strictly positive $\limsup g_4$ is
**equivalent** to existence of a non-Gaussian subsequential
pion limit in this scheme. A strictly positive $\liminf g_4$
forces every limit to be non-Gaussian. This equivalence uses
both the two-plane inequalities and the tunable positive
source. A fourth cumulant at one momentum has no such
general power in arbitrary quantum field theories.

### An interaction must be visible at separated points

**Proposition 2.** In any of these limits the connected
four-point measure of a single transverse component assigns
zero total variation to every pair diagonal. In particular
a nonzero limiting $g_4$ detects correlations of four fields
on mutually disjoint supports. No lower bound on field
strength renormalization is needed.

Write $X=X_L^1$ and denote by $C_0(B,C)$ the zero-field
covariance of $X(\mathbf1_B),X(\mathbf1_C)$, abbreviating
these variables to $X(B),X(C)$. Take a partition into small
cubes, with $v$ the largest fraction of lattice sites in
one cube. Put $Q=\sum_B X(B)^2$. We claim
$$
       \operatorname{Var}_0 Q
                     \le 2\sum_{B,C} C_0(B,C)^2
                     \le 2 v\, C_0(1,1)^2 .
 \tag{15}
$$
In the last expression $1$ denotes the whole torus.
For the first inequality expand the zero-field fourth
moment with explicit coordinate indices. It is the sum of
three pair tensors with nonnegative coefficients, by the
sphere expansion following (10). The coefficient for a
specific pairing is obtained by assigning a different
coordinate to each of the two pairs. Inequality (9), or the
same argument with one cosine in each plane, bounds this
coefficient by the product of those two covariances.
Summing gives the Gaussian upper bound on the fourth
moment. Subtract the pairing internal to the two squares
to obtain (15). Translation invariance and nonnegativity
give $C_0(B,C)\le v C_0(1,1)$, proving the last step.

Under the tilted law we therefore have
$$
   0\le \sum_B\operatorname{Cov}_h(X(B)^2,X(1)^2)
         =\operatorname{Cov}_h(Q,X(1)^2)\le C_Y\sqrt v .
$$
For the upper bound subtract $\langle Q\rangle_0$ from $Q$
and apply zero-field Cauchy–Schwarz with (15) to the
centred second factor times the tilt density. The latter
has bounded second moment by Section 3. For the sign, the
covariance of any two products of a single transverse cosine
coordinate with nonnegative site weights is nonnegative.
Both its conditional covariance and the covariance of the
two decreasing conditional means are nonnegative.

More explicitly, on the four position variables write the
connected measure as the covariance of the first pair with
the second pair, minus the two crossed products of
two-point measures. Each of these three measures is
nonnegative. On the set where positions one and two lie
in the same partition cube the first has mass at most
$C_Y\sqrt v$. Each crossed product has mass at most $v$
by translation invariance and the unit total variance.
The bounds pass to the limit at fixed partition since
the position marginals are multiples of uniform volume
and the boundaries have measure zero. Now shrink the
cubes and permute the positions. This proves the claim.
Separated products of smooth tests detect any remaining
nonzero measure by approximation off the diagonals.
$\square$

One can also test the **two-point** measure independently.

If $\liminf\beta Z_T>0$ on the trajectory, the limiting
transverse covariance has no atom at zero separation.
To see this, apply the Gaussian bond shift of the transfer
proof to one axis at a time. With a fixed nonzero integer
Fourier label $k$ choose an axis $i$ with largest $|k_i|$.
The shift along that axis for a pure axis mode gives the
usual infrared bound. For a general Fourier mode one can use
the same temporal shift with site-dependent coefficients
in the transverse plane and temporal frequency $2\pi k_i/L$.
Shifting only the bonds in direction $i$ is enough. Thus
$$
   \left\langle |X^1_L(e^{2\pi i k\cdot x})|^2\right\rangle
       \le \frac{1}{4\beta\chi_T\sin^2(\pi k_i/L)} .
 \tag{16}
$$
In this notation the argument $x$ of the exponential is a
point on the unit torus. For the shift proof, the spatial
potential is unchanged, and the arbitrary slice vector in
the trace Hölder argument may vary with the sites. Expanding
to second order for the real and imaginary tests gives (16).
The limiting Fourier coefficients are therefore $O(|k|^{-2})$.
Averaging them over growing frequency boxes removes every
nonzero displacement and leaves the mass at the origin,
which must vanish.

## 5. Removing the volume cutoff as well

The previous limit kept the physical torus fixed. Now let
$a\to0$ and $\ell=aL\to\infty$ in any relation. Fix $m,F>0$
in physical units. At each step impose
$$
      z=m\ell,\qquad Y=F^2m^2\ell^D,\qquad
      Z_T=\chi_T (am)^2 .
$$
Thus the second-moment mass parameter is $m$ and the
two-point definition of the stiffness is $F^2$. The
existence argument in Section 1 still applies. These are
**different ensembles** from the numerical tori with fixed
$z,Y$ below. In physical coordinates write
$$
  w=\frac{a^{(D+2)/2}}{\sqrt{Z_T}},\quad
  X^j(f)=w\sum_x f(ax)n^j_x,\quad H=m^2F,\qquad h=wH .
 \tag{B1}
$$
In this section $S(f)=X^0(f)$ and $P_i(f)=X^i(f)$ for
$i=1,2,3$. Set $P=P_1$. For a compactly supported test,
$\langle S(f)\rangle=F\sum_x a^D f(ax)$.

**Theorem 3.** There are subsequential limiting probability
laws of these fields on all of Euclidean space, with local
smeared moment convergence. They are translation invariant,
hypercubic invariant and reflection positive. On every
convergent subsequence, $R$ has a limit $R_*$, and
$$
 \boxed{\quad
   \lim g_4=\frac{3m^{D-2}}{F^2}(1-R_*) .
        \quad}
 \tag{B2}
$$
The following statements on that subsequence are equivalent.

1. $R_*=1$.
2. All joint pion fields are Gaussian.
3. All four fields are Gaussian with a common centred
   covariance and independent components.

If $R_*<1$, the pion fields create nonzero states and there
are four smooth nonnegative tests with disjoint supports
giving a **negative** connected four-pion correlation.
The resulting time-translation theory has a unique vacuum.
Its gap is given by (B9) below, possibly zero. We do not
assume or prove full Euclidean rotation invariance.

### Compactness and the part of the susceptibility which survives

Define the positive displacement measures in the centred
fundamental cube
$$
 \rho_a=\frac1{\chi_T}\sum_x\langle p^1_0 p^1_x\rangle\,\delta_{ax},
 \qquad
 \eta_a=\frac1{\chi_T}\sum_x
                  \operatorname{Cov}(\sigma_0,\sigma_x)\,\delta_{ax}.
$$
By the inequalities in Section 3 and the differentiated
Ward identity, $0\le\eta_a\le\rho_a$ as measures.
Their masses are one for $\rho_a$ and $R$ for $\eta_a$.
In particular the smeared transverse
covariance is
$$
       C_a(f,g)=\frac{1}{m^2}\sum_x a^D f(ax)
                               \int g(ax+r)\,d\rho_a(r)
$$
using periodic tests in the box. The centred longitudinal
covariance $L_a$ has the identical expression with $\eta_a$.
Both have quadratic forms bounded by $m^{-2}$ times the
discrete squared $L^2$ norm. For signed longitudinal tests
one may take absolute values first. Equation (10) gives
an exponential bound for transverse fields. For $f\ge0$
interpolating the added positive local source gives
$$
     \log\langle e^{tS(f)}\rangle
       \le t F\sum_x a^D f(ax)
           +\frac{t^2}{2m^2}\sum_x a^D f(ax)^2,\quad t\ge0 .
$$
Here we used $0\le L_{xy}\le G_{xy}$ and monotonicity of
$G$ as the field increases. The calculation of (10) bounds
the opposite sign by the same expression. Smooth envelopes
and Hölder give uniform exponential moments for fixed
compact smearings of either sign. The compactness argument
of Theorem 1 on a sequence of nested cubes, using smooth
cutoffs in the interiors, gives a subsequential distribution
on all space. The second moment bounds also give continuity
on rapidly decreasing tests after the limit. The symmetry
and reflection properties pass as before.

There is a useful tightness estimate **in displacement**.
Put $\widehat k_1=2\sin(\pi/L)/a$. For each axis $i$,
$$
  \int[1-\cos(2\pi r_i/\ell)]\,d\rho_a(r)
        =\frac{\widehat k_1^2}{m^2+\widehat k_1^2},
   \qquad
  \int r_i^2\,d\rho_a(r)\le\frac{\pi^2}{2m^2}.
 \tag{B3}
$$
The second bound uses $1-\cos(2\pi s)\ge8s^2$ for
$|s|\le1/2$. Consequently neither susceptibility loses
mass at infinity. Their local weak limits are fixed by
the limiting covariances, by testing one variable with
an approximate identity. Denote the limits by $\rho,\eta$
and the covariances by $C,L$. Then
$$
   \rho(\mathbb R^D)=1,\qquad
   \eta(\mathbb R^D)=R_*,\qquad
   \int r_i^2\,d\rho(r)\le 2/m^2 .
$$
For the last inequality truncate to a fixed bounded
region in (B3), divide by $2\pi^2/\ell^2$, take the limit
and then remove the truncation. Equality would require
control of the second-moment tail. Finiteness of $\rho$
alone does not exclude a contact measure. Equation (B2)
follows from (4).

### A positive measure of the departure from Gaussianity

For nonnegative compact tests define
$$
       B(f,g;v)=-\operatorname{Cov}\big(P(f)P(g),S(v)\big).
$$
It is nonnegative by (8). Positivity of the raw three-point
measure bounds it by
$$
          0\le B(f,g;v)\le F\int v\, C(f,g),
 \tag{B4}
$$
where $\int v$ multiplies the covariance. Both statements
hold already on the lattice with the corresponding volume
sum. Rotating all fields in the $0,1$ plane and differentiating
once in a local longitudinal source gives
$$
             C(f,v)-L(f,v)= H B(f,1;v).
 \tag{B5}
$$
Here $1$ in a noncompact slot means increasing positive
cutoffs tending to one. The lattice equality is exact
with the full constant test. It passes to this limit by
(B4) and tightness in (B3), first fixing the compact tests
$f,v$ and then exhausting the remaining argument. Thus
there is no undetected boundary term in (B5).
In particular
$$
     0\le d(\rho-\eta)(r)\le m^2 F^2\,d^D r,\qquad
     \rho(\{|r|\ge b\})\ge 1-R_*-m^2F^2\omega_D b^D ,
 \tag{B6}
$$
where $\omega_D$ is the volume of the Euclidean unit ball.
For the first bound use $C(f,1)=m^{-2}\int f$ in (B4),
then localize $f$. A positive deficit therefore forces
a part of the transverse covariance at separated points,
even if the covariance also has a contact term. Axis
symmetry gives a nonzero part at separated **times**.

Since $0\le\eta\le\rho$, equality $R_*=1$ is equivalent to
$C=L$. By (B4)–(B5) it is equivalent to vanishing of
$B(f,g;v)$ for all nonnegative compact tests. Conversely
if the deficit is positive, then $B(f,f;f)>0$ for some
nonnegative smooth compact $f$, by taking a common envelope.

### Detecting the deficit with four separated pion fields

An infinitesimal global rotation applied to $P(f)^3$ gives
the finite-volume equality
$$
             H\langle P(f)^3 P(1)\rangle
                    =3\langle S(f)P(f)^2\rangle .
$$
On the left, replace $1$ by a compact $0\le g\le1$.
The expectation can only decrease by positivity of the
raw four-point measure. Pass to the limit at fixed $g$
and exhaust space. Since $H C(f,1)=F\int f$, this yields
$$
       H\lim_{g\uparrow1}
            \langle P(f)P(f)P(f)P(g)\rangle_{\rm conn}
                                      = -3 B(f,f;f) .
 \tag{B7}
$$
Positivity alone gives the upper inequality. For nonnegative smooth
compact smears, the [fourth-leg estimate](bubble/local-four.md)
bounds even the raw tail uniformly on the locally convergent matched
sequence. It gives the reverse inequality by exhaustion.
No uniform integrability of an integrated connected
four-point function was assumed. The raw term has a
monotone bounded limit and the subtractions converge by
(B3). In particular $B(f,f;f)>0$ contradicts Gaussianity
already for compact pion tests.

To see that a negative contribution is present off all
diagonals, group any two positions as the first pair and
write the connected measure as a nonnegative pair covariance
minus the two crossed products, as in Proposition 2.
On each compact set the crossed products give zero mass
to coincidence of the first pair because their separate
position marginals are absolutely continuous. Hence the
negative part gives zero mass to that diagonal. Apply this
argument to every pair. A strictly negative integral in
(B7) therefore implies a negative integral against some
product of four nonnegative smooth tests on disjoint
supports. For example restrict off a small neighbourhood
of the diagonals and approximate there by a fine partition
of unity into disjointly supported tuples. This proves
the separated test and the implication from 2 to 1.

### Why equality gives Gaussian fields

We prove the converse without tilting an infinite region.
This is important because the finite-volume cost $Y$
diverges here. Tilt locally by $\exp S(s)$, with $s$
smooth, compact and $\|s\|_\infty<H$. Denote the normalized
expectation by subscript $s$. All moment derivatives in
these local parameters pass to the limit by the exponential
bounds. At the cutoff the new field is $w(H+s(x))\ge0$.
Every inequality below therefore holds on an **open**
neighbourhood of the origin.

For nonnegative compact tests and $n\ge1$ put
$V=P(f)^{2n}$. The two-plane argument gives
$$
     \operatorname{Cov}_s
       \big(S(f_1)\cdots S(f_r),V\big)\le0
                              \qquad (r\ge1).
 \tag{B8}
$$
In the first plane each product of cosines has a conditional
mean increasing in all the amplitudes $u$, since its Fourier
cosines have nonnegative coefficients. In the other plane
the conditional mean decreases. Moreover the absolute
covariance of a monomial in $S,P_3$ with a monomial in
$P_1,P_2$ is bounded by the negative of the covariance
obtained by replacing $P_3$ by $S$ and $P_2$ by $P_1$.
To verify this, an odd count of sines in one plane
annuls its conditional mean. For an even count the cosine
replacement dominates every Fourier coefficient in
absolute value. The sum and difference of the replaced
and original conditional means are increasing in the
first plane and decreasing in the second. Apply association
to both choices of sign in each plane and add matching
or opposite inequalities. This proves the claimed bound
for any of the local tilts.

Assume $R_*=1$. For $n=1$, (B5) gives equality in (B8)
at $s=0$ and $r=1$. Fix $n$ and suppose equality holds for
$r=1$ with every test. Then equality holds for every $r$.
Indeed a saturated nonpositive covariance has zero derivative
in each direction $v$ at the origin. For $A$ the product
of the first $r$ longitudinal factors the derivative is
$$
   \operatorname{Cov}(A S(v),V)
   -\langle A\rangle\operatorname{Cov}(S(v),V)
   -\langle S(v)\rangle\operatorname{Cov}(A,V).
$$
Induction on $r$ gives the assertion.

To pass from $n$ to $n+1$ take $A=P_3(f)^2$.
The Fourier comparison bounds
$|\operatorname{Cov}_s(A,V)|$ by
$-\operatorname{Cov}_s(S(f)^2,V)$. This upper bound and
its first derivative vanish at zero by the preceding step.
Thus the covariance on the left has zero value and zero
first derivative there. The derivative formula gives
$\operatorname{Cov}(S(v), A V)=0$. Rotation symmetry of
the three pions replaces $A V$ in this equation by
$P(f)^{2n+2}/(2n+1)$. This factor follows by integrating
one angle in the $1,3$ plane. Hence equality holds at
$r=1$ for $n+1$, completing the induction.

Polarizing in the tests gives equality for arbitrary
products of longitudinal fields and of $P_1$. Odd powers
of $P_1$ are automatic. The Fourier comparison now factors
all mixed moments of the two planes. Bounded exponential
moments show that $(S,P_3)$ and $(P_1,P_2)$ are independent
processes. By rotations the three pion processes are mutually
independent and independent of $S$. The rotation by
$\pi/4$ of two pion components gives joint Gaussianity of
the pions as in Theorem 2.

Finally for $s\ge0$ compact and small the exact rotation
identity gives
$$
         \langle S(f)\rangle_s=H C_s(f,1)+C_s(f,s).
$$
It passes to the limit since $0\le C_{a,s}\le C_a$
entrywise by (8), using the same tightness as before.
By independence $C_s=C$. Thus the longitudinal mean
changes by $C(f,s)$, a linear function of the source.
Integrating along the ray through $s$ gives the Gaussian
log moment generating function with covariance $C$.
The joint moment generating functions of any list of
nonnegative tests are determined by their values on
a small positive orthant, by analyticity. Differences of
nonnegative tests give the signed case. This proves 3
and completes the equivalence. $\square$

### The remaining spectral question

Reflection positivity and translation invariance give a
strongly continuous self-adjoint contraction semigroup
on the reflected positive-time space. For
a polynomial $A$ the reflected autocorrelation $c_A(t)$
is nonnegative and log convex by reflection at the midpoint.
It is bounded on $t\ge0$ by ordinary Cauchy–Schwarz and
the single-slab moments, hence nonincreasing. This gives
contraction on the reflection quotient. Continuity under
translation follows from the second-moment estimates and
uniform higher moments for smooth tests. The spectral
theorem then gives a nonnegative Hamiltonian.

The limit of the transverse autocorrelation of a fixed
positive-time smear at large separation is zero, by
finiteness of $\rho$. The smeared covariance bound (20)
of [*The full transfer gap from one pion correlator*,
Section 8](https://github.com/arivero/piongap/blob/6272365fbc7ac21863ac747589bd30936a9c9f38/lattice/pion-spin/gap.md)
then gives decay for every centred polynomial prepared
vector. Thus the reconstructed vacuum is unique by density.
If the pion creates a nonzero vector, as is guaranteed by
$R_*<1$, the gap is exactly
$$
     \boxed{\quad \Delta=
       \sup\left(\{0\}\cup
        \left\{\lambda>0:
          \int e^{\lambda |r_0|}\,d\rho(r)<\infty\right\}\right) .\quad}
 \tag{B9}
$$
Here $r_0$ is Euclidean time. To check this version of the
test, a finite exponential displacement moment bounds the
tilted integral of the reflected correlation of each compact
smear, by convolution. Conversely if $\Delta>0$ the spectral
inequality for every such smear gives the required bound
also after spatial integration. Take a nonnegative time
test supported in $(0,1)$, and spatial cutoffs
$R_s^{-(D-1)/2}\varphi(x/R_s)$ with nonnegative smooth
compact $\varphi$ of $L^2$ norm one. The reflected norms
are uniformly bounded by the covariance bound and the
spatial overlaps tend to one at each fixed displacement.
Dominated convergence gives the time marginal convolved
with the two time tests. Its integral against $e^{\lambda t}$
for $t\ge0$ is finite for $\lambda<\Delta$. Integrating
in $t$ first recovers the exponential moment on $r_0>2$
up to a fixed positive factor. Time reflection handles
the other tail. In one dimension omit the spatial factors.

One can obtain a quantitative comparison without
assuming rotation restoration. Write $\delta=1-R_*$.
For $T>0$ the spectral inequality also gives
$$
       \rho(\{|r_0|>T\})\le e^{-\Delta T},\qquad
       \delta\le m^2F^2(2T)^D+D e^{-\Delta T}.
 \tag{B10}
$$
Indeed integrate $C_f(t+T)\le e^{-\Delta T} C_f(t)$
over $t\ge0$ for the reflected pion reading and spatial
cutoffs just used. Take the spatial limit and then use
time tests of integral one supported in $(0,\epsilon)$
with $\epsilon\downarrow0$. The integrated kernel with
the two time smearings tends to the indicator $r_0>T$,
and on the right to $r_0>0$, by dominated convergence.
Reflect in time and use unit mass. Next bound the mass
of $\rho-\eta$ inside the cube $[-T,T]^D$ by (B6).
Outside, sum the tail bounds in all axes. For $\delta>0$
one may choose the first term to equal $\delta/2$, giving
$$
            \frac{\Delta}{m}\le
             2\left(\frac{6}{\lim g_4}\right)^{1/D}
                                       \log\frac{2D}{\delta}.
 \tag{B11}
$$
This is an upper bound. In particular a nonzero
interaction alone does not provide the desired lower
bound. If the second moments in (B3) are uniformly
integrable, the sharper upper bound $\Delta\le m$
follows by integrating the first inequality of (B10)
against $2T\,dT$.

These are two different estimates in the **same** limiting
measure. The total deficit in (B6) detects a pion interaction.
The tail in (B9) decides the gap. A common exponential
moment of the lattice measures $\rho_a$ is sufficient to
pass a positive rate and the second moment in (B3) to the
limit. Neither (B3) alone nor a measurement of $g_4$ supplies
this tail estimate. Even at fixed two-point normalization
a contact part of a Gaussian law can survive. For a
relativistic construction one still has to control the
restoration of Euclidean rotations and the desired physical
normalization. A connected correlation of separated fields is
an observable distinction from Gaussian fields. An interacting
scattering matrix needs further particle and asymptotic-state
information.


### When do pion pairs see the longitudinal field?

In the Gaussian case the pion-generated subspace is
orthogonal to every centred one-field longitudinal
state. If the pion creates a nonzero state then so does
the scalar, because the two covariances agree. This
is a concrete loss of completeness, even though at each
finite cutoff with $h>0$ the two adjacent pion slices
in Section 6 of the gap paper are total.

In $D\ge2$ suppose in addition that the limit has full
Euclidean invariance. Then $R_*<1$ is equivalent to
**some** nonzero reflected inner product of a centred
longitudinal field with a centred pion pair. To prove
the new direction, consider the positive measure $B$
of (B4) on the locations $x,y$ of the two pion fields
and $v$ of the longitudinal field. It is nonzero and
dominated by the pion two-point measure times $F$ times
Lebesgue measure in $v$. Thus $v$ is almost surely
outside the line segment from $x$ to $y$, since a
segment has zero $D$-dimensional volume. A hyperplane
strictly separates $v$ from the segment. There is a
countable collection of such open separation conditions,
using rational approximations to the plane. One has
positive measure. Translate and rotate that plane to
time zero, choose smooth nonnegative tests on the
two sides and use reflection positivity. The resulting
inner product has magnitude $B(f,g;v)>0$, with $v$
now denoting the longitudinal test. This proves the
assertion.

In particular the squared projection fraction of this
scalar onto the pion-generated subspace is at least
$$
      \frac{ B(f,g;v)^2}
         {\|[S(\Theta v)-\langle S(\Theta v)\rangle]\|^2
                      \ \|[P(f)P(g)-C(f,g)]\|^2} .
$$
Here $v$ is on the negative side, $f,g$ on the positive
side, and brackets indicate the reflected Hilbert-space
vector. This lower bound does not imply that the fraction
is one. It locates a first observable consequence of
interactions for the equivalence question.


## 6. A spectral obstruction which starts in four dimensions

Now add a physical hypothesis. Suppose a limit in Section 5
has relativistic scalar two-point functions, with positive
Källén–Lehmann measures $\nu_T,\nu_L$ in squared mass.
Use the **centred** longitudinal field. We need the
representation only at separated points. Write $r=|x|>0$.
By (B6),
$$
                 0\le C(r)-L(r)\le F^2 .
 \tag{S1}
$$
This bound follows from the raw three-point sign and the Ward
identity. A bound on the mass gap alone would not give it.

**Theorem 4.** In $D\ge4$ a non-Gaussian limit as above
requires a change of sign of
$$
          A(s)=\nu_T([0,s])-\nu_L([0,s]) .
 \tag{S2}
$$
The cumulative transverse spectral weight must fall below
the longitudinal one somewhere, even if the first state
is a lighter pion. This uses the common field normalization
in (B1). It does not require finite total spectral weights.

**Proof.** The heat integral for the Euclidean scalar
propagator of squared mass $s$ is
$$
        K_s(r)=\int_0^\infty(4\pi t)^{-D/2}
                          e^{-r^2/(4t)-st}\,dt .
$$
It follows by integrating the Fourier heat kernel. Write
$e^{-st}=\int_s^\infty t e^{-ut}\,du$ in each positive
spectral integral and subtract. This gives
$$
     C(r)-L(r)=\int_0^\infty A(u)
            \int_0^\infty t(4\pi t)^{-D/2}
                      e^{-r^2/(4t)-ut}\,dt\,du .
 \tag{S3}
$$
The two unsubtracted integrals are finite for $r>0$.
If $A\le0$, positivity of the kernel and (S1) force equality
of the measures. If $A\ge0$ and is nonzero, right continuity
supplies a bounded interval on which it is bounded below
by a positive number. On this interval the integral for
$r^2\le t\le1$ grows at least as $\log(1/r)$ in $D=4$
and as $r^{4-D}$ in larger dimensions. This contradicts
(S1). Equality of the spectral measures at separated points
also gives equality as distributions here, because (B6)
forbids a contact difference. Theorem 3 finishes the proof.
$\square$

For two isolated poles with the same residue and masses
$0<m_T<m_L$, the difference per unit residue at the origin
in two dimensions is $\log(m_L/m_T)/(2\pi)$ and in three
dimensions $(m_L-m_T)/(4\pi)$, both finite. This follows
by integrating the heat kernel difference or differentiating
in $s$. In four dimensions the same pair produces a
logarithmic divergence. Thus the restriction is already
visible before any perturbative running calculation.
In particular, under the gap comparison of Section 5, a
single transverse pole with no further transverse spectral
weight would force Gaussianity in $D\ge4$. Indeed the
longitudinal measure cannot start below it, and if its
total weight exceeded the pole weight, the short-distance
difference would be negative by retaining just a finite
larger longitudinal weight in the heat integral.

For example, assume also the uniform integrability of
the second moments in (B3). Under the relativistic
hypotheses of this section, a non-Gaussian limit in
$D\ge4$ must then satisfy $\Delta<m$. Indeed equality
in the integrated bound (B10) forces the two-sided time
tail to equal $e^{-mT}$ at every $T>0$, by right
continuity. It leaves no atom at zero time. Integrating
the transverse scalar kernel over space gives a positive
mixture of $e^{-\sqrt s |t|}/(2\sqrt s)$ off zero.
Uniqueness of the Laplace transform forces one pole of
mass $m$, which was just excluded. Thus the distinction
between the two mass readings can persist even after
the volume and spacing limits.

### What can replace a single pole?

Here is a two-point calculation in $D=4$ which tests the
scope of this argument. In squared mass units take
$$
    \nu_T=\frac{5}{8}(\delta_1+\delta_3),\qquad
    \nu_L=\frac54\delta_2 .
 \tag{S4}
$$
The difference of Laplace transforms is
$\tfrac54 e^{-2t}(\cosh t-1)$, positive and of order $t^2$
at short heat time. Hence the position-space difference
is positive and bounded by its value at zero,
$$
         \frac{5}{64\pi^2}
                   \left(\tfrac32\log3-2\log2\right).
$$
Two integrations by parts or the integral of a difference
of exponentials divided by $t$ give the displayed value.
The susceptibilities are $5/6$ and $5/8$. The transverse
second inverse moment is $25/36$, exactly the square of
its susceptibility in this normalization. Thus $m^2=6/5$,
$R_*=3/4$, and the lowest spectral mass would be one.
The choice $F^2=1$ easily meets (S1). The extra transverse
weight above the scalar has removed the divergence.
These data illustrate the spectral constraints only.
Declaring the fields jointly Gaussian with these unequal
covariances would violate (B5). Supplying the higher
correlations of an actual compact-spin limit is essential.

If both spectral measures have finite total mass and first
moment, (S1) in $D\ge4$ requires
$$
      \int d(\nu_T-\nu_L)=0,\qquad
      \int s\,d(\nu_T-\nu_L)=0 .
 \tag{S5}
$$
In the short heat-time integral the constant term of the
Laplace-transform difference must vanish first. Otherwise
it produces a fixed-sign unbounded term of order $r^{2-D}$.
The next term is linear in $t$ with remainder $o(t)$ by
the first moment assumption. A nonzero coefficient produces
the divergence in (S3). This proves (S5) without a power
series at orders beyond those two moments.

### At what energy must the ordering fail?

In four dimensions one can turn the short-distance
obstruction into a finite-scale test. Suppose low-energy
measurements give $A(s)\ge q>0$ for $s_1\le s<s_2$.
Assume $A(s)\ge0$ up to squared mass $U\ge s_2$.
Set $B=R_*/m^2$. Then for every $r\sqrt U\ge3$,
$$
 F^2\ \ge\ q\,[K_{s_1}(r)-K_{s_2}(r)]
                       -B U K_U(r) .
 \tag{S8}
$$
In fact the integral (S3) up through $U$ is at least the
first term on the right. After $U$, only *new* longitudinal
weight is needed to bound a possible negative contribution,
since $A(U)\ge0$. Its negative part in the integral is at most
$$
          \int_{(U,\infty)} K_s(r)\,d\nu_L(s)
                    \le B\sup_{s>U} s K_s(r) .
$$
Here $\int d\nu_L(s)/s\le B$ by integrating the nonnegative
longitudinal covariance away from contact. In four dimensions
$K_s(r)=\sqrt{s}\,\mathrm{K}_1(r\sqrt{s})/(4\pi^2 r)$, with
$\mathrm{K}_j$ the modified Bessel function of the second kind.
The function $x^3\mathrm{K}_1(x)$ decreases for $x\ge3$.
Indeed its derivative is
$x^2(2\mathrm{K}_1(x)-x\mathrm{K}_0(x))$. In the hyperbolic integral
for $\mathrm{K}_1-\mathrm{K}_0$ bound $\cosh v-1$ by
$\sinh^2 v/2$ and integrate by parts. This gives
$\mathrm{K}_1-\mathrm{K}_0\le\mathrm{K}_1/(2x)$, proving the sign.
This proves (S8).

For a numerical example retain just the information
$q=B=5/8$, $s_1=1$, $s_2=2$ from (S4) and take
$F^2=0.0021$, above the maximum difference $0.002071$
of that example. With $r=1,U=100$ the right side of
(S8) is greater than $0.00219$. Thus this information
would force the cumulative weights to reverse somewhere
by mass ten, without a model for the heavier tail.
The script `spectral.py` encloses that right side by
monotone rectangle sums for
$\int_0^\infty \cosh v\,e^{-x\cosh v}dv$ at $x\ge1$.
Beyond $v=4$ the tail is at most
$\coth(4)e^{-x\cosh(4)}/x$. The actual crossing in (S4)
is already at squared mass two. This loose example
illustrates a finite test, with no identification of these
inputs with experimental pion data.


### A conditional restriction on a short-distance fixed point

There is a second test with no spectral moment assumption.
Suppose the scaling limit at short distance is a unitary
conformal field theory in $D\ge3$, with the pion coordinates
scaling to scalar primaries of dimension $\Delta_p$ in a
vector multiplet. Assume a local conserved rotation current
with nonzero Ward coupling, a convergent operator product
expansion in reflected matrix elements and a discrete spectrum
of dimensions with finite multiplicities below each cutoff.
The common multiplicative normalization must preserve the
coordinate signs at separated points. We use the usual
current Ward identity and spin unitarity bounds, as in
[Simmons-Duffin](https://arxiv.org/abs/1602.07982) and
[Kos, Poland and Simmons-Duffin](https://arxiv.org/abs/1307.6856),
and the [operator product convergence framework](https://arxiv.org/abs/1208.6449).

In the symmetric ultraviolet theory write the common two-point
kernel as $G$. On four distinct points we have
$$
  0\le \langle p^1(a)p^2(b)p^1(c)p^2(d)\rangle
                         \le G(a,c)G(b,d) .
 \tag{S6}
$$
In the original measure the first inequality is raw
coordinate positivity. For the upper bound replace the two
$p^2$ legs by $\sigma$ legs in the positive pairing expansion.
This retains every allowed pairing and may add others through
the source. Opposite-plane association bounds the result by
$\langle p^1(a)p^1(c)\rangle\langle \sigma(b)\sigma(d)\rangle$.
The two raw kernels have the same leading scaling limit,
by (S1) and the finite mean. Equivalently one can assume
a symmetric zero-source scaling law to start with.

Choose $a,b$ at the same positive time with a small spatial
separation $s$ and reflect them across time zero. Let $U$
be the two-pion product on the positive side and $V$ the
product with the colours exchanged. The norms of $U,V$
stay bounded as $s\to0$ by (S6), since the paired distances
to their reflections stay fixed. Also
$\langle U,V\rangle\ge0$, so
$\|U-V\|\le\|U+V\|$. The antisymmetric product has a
nonzero current contribution of order $s^{D-1-2\Delta_p}$
in amplitude. One can project on a smooth reflected current
test with nonzero contraction along the separation.
The bounded norm implies $2\Delta_p\le D-1$.

The symmetric product in the two different coordinates is
traceless in the internal indices. It must have a contribution
of dimension at most $D-1$, by the same norm comparison.
Only even spins occur in this channel, and a primary of spin
$l\ge2$ would have dimension at least $D-2+l\ge D$.
The leading primary is therefore a scalar. Its dimension
$\Delta_{\rm tens}$ is at least $2\Delta_p$, again by
the bounded norm and projection on that primary. Thus
$$
             D-2\ \le\ 2\Delta_p\
                   \le\ \Delta_{\rm tens}\ \le\ D-1 .
 \tag{S7}
$$
In four dimensions this requires $1\le\Delta_p\le3/2$
and a symmetric traceless scalar of dimension at most three.
The hypotheses include a current in the ultraviolet operator
algebra. Scale-dependent field mixtures, descendants and
actions without the signs of (1) require separate analysis.
This is a restriction on a proposed construction. It neither
produces a conformal fixed point nor forces the pion to sit
at the free lower bound.


### A separated test at every finite number of colours

There is a direct ultraviolet comparison which only needs
the **first** sign of (S6). It works for $D\ge2$ without
assuming a conformal operator expansion. The test allows
the colour multiplicity to be arbitrarily large but finite.
Assume the renormalized ultraviolet moments of two real
pion sources agree at fixed separated shapes with the
massless free Dirac loop rule. This is a hypothesis on
the target microscopic theory, as in
[the explicit six-flavour comparison](https://github.com/arivero/piongap/blob/d81c074c554cc922e1f964c7a0314513593062aa/papers/pion-uv/paper.md).
We do not infer that rule from a gap or from power counting.

Put $n=D-1$, let $s_D$ be the spin dimension and let
$N_c>0$ denote the common loop weight. Use flavour
matrices $T_1=\tau_1/\sqrt2$, $T_2=\tau_2/\sqrt2$
on a pair of flavours, extended by zeros if needed.
Use a pseudoscalar matrix $K$ with $K^2=1$ in the
Hamiltonian convention of
[the Dirac cycle analysis](https://github.com/arivero/piongap/blob/d81c074c554cc922e1f964c7a0314513593062aa/papers/pion-loops/paper.md).
On a time line the free massless propagator in that
convention is the identity times a common constant
times $\operatorname{sign}(t)/|t|^n$. Put the four
sources $1,2,1,2$ at times $0,r,T,T+r$ with $u=r/T$
strictly between zero and one. Divide their raw moment
by the square of the colour-summed like-source two-point
function at distance $r$. The result is
$$
     \mathcal R(u)
       =u^{4n}
       -\frac{u^{2n}}{s_D N_c}
                    \left[1+\frac{1+u^{2n}}{(1-u^2)^n}\right] .
 \tag{S9}
$$
In detail the disconnected contribution pairs sources at
distance $T$. Of the six directed four-cycles, the two
with alternating flavours have trace $-1/2$ in flavour
and a negative product of time signs. The other four
have flavour trace $1/2$ and a positive product of time
signs. Including the closed-fermion-loop sign, all six
contributions are negative. The three inverse length
products before normalization are
$[r^2(T^2-r^2)]^{-n}$, $(rT)^{-2n}$ and
$[T^2(T^2-r^2)]^{-n}$, each occurring twice.
The common propagator constant cancels.

At $D=4$, $s_D=4$, $N_c=3$, $u=1/2$ this gives
$-1391/331776$. More generally any fixed shape with
$s_D N_c u^{2n}<2$ gives a strictly negative result.
Choose the shape first and then take the common ultraviolet
scale to zero. This order requires no uniform approximation
as points collide. The sign persists for sufficiently
small disjoint positive smearings if the limit is specified
in distributional form. Positive ferromagnetic coordinate
weights in (1) forbid it. The comparison also applies to
the positive longer bonds of the companion construction.
It excludes a direct identification of these two coordinates
with these two microscopic sources. Nonlinear operator
dictionaries, actions with other signs, and fields that
are matched only at long distance remain distinct possibilities.


## 7. A non-Gaussian continuum trajectory in one dimension

There is a positive construction with **both** conditions
(2) at finite stiffness when Euclidean time is the only
dimension. It also distinguishes a measured second moment
from an actual energy. Put the circumference equal to one,
$a=1/L$, and set
$$
          \beta=\mathcal I/a,\qquad h=a u .
$$
For fixed $\mathcal I>0$ and $u\ge0$ the limiting Hamiltonian is
$$
       H=-\frac{\Delta_{S^3}}{2\mathcal I}-u\sigma
                 \quad\text{on }L^2(S^3,d\Omega_3).
$$
The three pion coordinates act by multiplication. The heat
kernel is strictly positive and the resolvent compact. There
is a unique ground state and a strictly positive gap.
At $u=0$ the gap is $3/(2\mathcal I)$.

### Convergence and tuning

Here are details controlling both the infinite-time spectrum
and the trace on the unit circle. Normalize the zero-field step
$K$ to have norm one. The eigenvalues on harmonics of degree
$l$ are $q_l=I_{l+1}(\beta)/I_1(\beta)$, with multiplicity
$(l+1)^2$, by the sphere integral against the Gegenbauer
polynomials. Here $I_l$ denotes the modified Bessel function.
For fixed $l$,
$q_l=1-l(l+2)a/(2\mathcal I)+O_l(a^2)$
by Laplace expansion at alignment. Also $q_l\le q_1^l$.
Indeed $r_j(x)=I_{j+1}(x)/I_j(x)$ starts as
$x/(2j+2)$ and solves
$r_j'=1-(2j+1)r_j/x-r_j^2$. Two successive ratios cannot
cross in the increasing direction as $x$ grows.

The field step $T=e^{a u\sigma/2}K e^{a u\sigma/2}$ satisfies
$\|T-K\|=O(a)$ and $(T-K)/a$ converges strongly to multiplication
by $u\sigma$. Thus $T^{\lfloor t/a\rfloor}$ converges strongly
to $e^{-tH}$. For a direct proof expand the power in insertions
of $T-K$ between powers of $K$. With $j$ insertions the
norm bound is $(Ct)^j/j!$ and each fixed term tends by
Riemann sums to the corresponding time-ordered integral
for the bounded potential. The zero-field convergence follows
first on harmonics and then by density.

For $t>0$ this convergence holds in norm. If $P_{\ge l}$
projects onto degrees at least $l$, telescoping gives,
for $n=\lfloor t/a\rfloor$,
$$
        \|P_{\ge l} T^n\|
               \le q_1^{ln}+C_t a\sum_{j=0}^{n-1} q_1^{lj}.
$$
The limiting upper bound tends to zero as $l\to\infty$.
Self-adjointness handles the other end. Eigenvalue
comparison for $T$ by the min–max principle bounds every
ordered eigenvalue by $e^{au}$ times that of $K$. Equivalently
use the squared singular values of $K^{1/2}e^{a u\sigma/2}$.
The summable majorant from $(l+1)^2q_1^{ln}$ now yields
trace convergence. Positivity, norm convergence and the
trace limit imply trace-norm convergence by finite-rank
compression and Cauchy–Schwarz on the off-diagonal blocks.
This proves convergence of separated thermal moments.
Coordinate insertions are bounded by one, so integration
also gives the smeared moments and both frequencies in
(2). The arguments persist if $\mathcal I,u$ converge in
compact parameter sets with $\mathcal I>0$.

For each $\mathcal I$ the equation $uM=Y$ has a unique
positive solution, continuous in $\mathcal I$, by the
strict convexity of the thermal log partition function.
Equivalently use the trace of the rotor heat kernel tilted
by $u$ times the time-integrated $\sigma$ on a Brownian loop.
The integrated variable is bounded and nonconstant and
its law at $u=0$ symmetric. Two ends of this curve give
opposite frequency ratios.

* As $\mathcal I\to\infty$, the normalized free loops
  approach uniform constant spins. For example under the
  free thermal trace the spin autocorrelation at any fixed
  $0<t<1$ tends to its value at zero. Multiplication by
  a coordinate changes $l$ by one. The contributing
  degrees have $l=O(\sqrt{\mathcal I})$ up to an arbitrarily
  small thermal tail, and the corresponding energy differences
  tend to zero. The same tail bound for a separated insertion
  follows by replacing $l$ by $l-1$ in the exponent.
  The mean integrated squared displacement from time zero
  therefore vanishes. Bounded tilts preserve this limit.
  Bracketing the field root by constant-spin tilts gives
  finite limiting $u$ and $G_1/\chi_T\to0$.
* As $\mathcal I\to0$, scale $u=c/\sqrt{\mathcal I}$.
  The ground energy of $\mathcal I H$ is
  $-(u\mathcal I)^2/6+O((u\mathcal I)^4)$ by ordinary
  perturbation of the isolated constant harmonic. Indeed
  $\sigma$ has squared norm $1/4$ and lies at scaled
  energy $3/2$. Symmetry removes odd powers. Excited
  thermal weights are exponentially small, by comparison
  with the free levels shifted by at most $|u|$.
  Thus $u M\to c^2/3$, giving
  $u\sqrt{\mathcal I}\to\sqrt{3Y}$ by bracketing.
  All transitions from the ground contributing to
  the transverse covariance then have energy at least
  $c_0/\mathcal I$ for a fixed $c_0>0$. Their first
  frequency to zero frequency ratios are
  $E^2/(E^2+4\pi^2)$ for energy difference $E$.
  The excited-to-excited contribution is exponentially
  small by the same trace bound, while
  $\chi_T=M/u\sim\mathcal I/3$. Consequently
  $G_1/\chi_T\to1$.

Choose two fixed inertias giving strict brackets for the
desired ratio. The lattice at all sufficiently small $a$
keeps these brackets after tuning $Y$ by continuity and
trace convergence. Tune the second equation between the
brackets and take a converging subsequence of inertias.
The fields $u$ stay in a compact interval by the same
bracketing and continuity. This constructs a matched
continuum rotor for every $z,Y>0$. Its integrated pion
has nonzero variance and bounded support. Thus it cannot
be Gaussian, and Theorem 2 forces a strictly positive
limiting $g_4$ on this trajectory.

### An independent spectral calculation

The script `rotor.py` solves the continuum matching equations
using sphere harmonics. In the transverse angular momentum
$j$ sector the radial functions are proportional to
$(1-\sigma^2)^{j/2} C_{l-j}^{j+1}(\sigma)$, $l\ge j$.
They diagonalize the kinetic term. The radial matrix
elements use Chebyshev quadrature of the second kind.
For one transverse coordinate, summing the angular
intensities from $j-1$ to $j$ over magnetic numbers gives
$j/3$ by the spherical harmonic recurrence for the polar
cosine. Each transition from energy $E_i$ to $E_k$ contributes
its squared matrix element times
$$
  \frac{(e^{-E_i}-e^{-E_k})(E_k-E_i)}
          {(E_k-E_i)^2+(2\pi n)^2}
$$
to the real thermal frequency $n$ before division by the
partition function. Use the continuous value at equality
and subtract the disconnected piece at zero frequency.

At $z=2,Y=4$ the calculation gives
$\mathcal I=1.75306560$, $u=5.80848584$,
$R=0.32972005$, $g_4=1.00541993$.
The zero-temperature gap is $1.92399841$ and the first
excited scalar lies at $3.24776017$ above the ground.
Harmonic cutoffs 18 and 26 agree to the displayed precision
and the independent transverse sum gives $M/u$.
The numerical precision is a truncation comparison.
The construction and the sign of the interaction above
use no harmonic truncation. This example concerns quantum
mechanics, with no spatial scattering.

## 8. The same compact action at large component number

To separate a dependence on dimension from the difficulties
of simulating large lattices, replace four components by $N$,
keeping the spins at unit length. Take $\beta=N b$, $h=N H$,
$Y=N y$. First let $N\to\infty$ at each fixed $L$.
There is an exact limit for $N g_4$ at this order of limits.

Let $m_x$ be the longitudinal coordinate, and let $Q_{xy}$
be the spin Gram matrix with $Q_{xx}=1$. The transverse Gram
matrix is $C=Q-mm^T$. Integrating the transverse directions
gives a density proportional to
$(\det C)^{(N-V-2)/2}$ times the exponential of the source
and bonds, on $C>0$. This is the ordinary rectangular Gram
Jacobian for $V$ vectors in $N-1$ dimensions. To derive it,
decompose the next vector into its components in the span
of its predecessors and its orthogonal radius. Changing
the in-span coordinates to inner products costs the inverse
square root of the preceding Gram determinant. Changing the
radius to its square supplies the remaining power of that
radius. The Schur determinant formula telescopes the powers.
Fixing the diagonal of $Q$ is the sphere constraint.

The exponent per component tends to
$$
     b\sum_{\langle xy\rangle}Q_{xy}
     +H\sum_x m_x+\tfrac12\log\det
                           \begin{pmatrix}1&m^T\\m&Q\end{pmatrix}.
$$
It is strictly concave in the free entries, has negative
definite Hessian and tends to minus infinity at singular
boundary. The maximizer is unique and translation invariant.
Finite-dimensional Laplace asymptotics apply also to the
first two pressure derivatives. In particular for the
second derivative one may centre at the maximizer and
scale deviations by $\sqrt N$. The limiting covariance
is the inverse negative Hessian by Gaussian integration.
Contributions away from any fixed neighbourhood are
exponentially suppressed, including the boundary since the
exact coefficient of $\log\det C$ stays positive.

Stationarity in $Q$ and $m$ gives a constant $M$ and
$$
  C=(r+b\mathcal L)^{-1},\qquad r M=H,\qquad
  1=M^2+V^{-1}\sum_k\frac1{r+b\ell(k)},\qquad
  \ell(k)=4\sum_i\sin^2(k_i/2),
$$
where $\mathcal L$ is the positive nearest-neighbour
Laplacian and $k_i=2\pi j_i/L$. Each transverse component
has covariance $C/(N-1)$ to leading order. Thus
$r/b=(z/L)^2=:\mu^2$ on the matched limit,
$y=V r M^2$, and the tuning is explicit,
$$
     b=\frac1V\sum_k\frac1{\ell(k)+\mu^2}
                               +\frac{y}{V\mu^2}.
$$
These choices of $b,H$ give the desired limiting $z,y$.
For the response differentiate at fixed $b$, without retuning
$H$. This gives
$$
 \boxed{\quad
   \lim_{N\to\infty}R=\frac{S_D(L,z)}{S_D(L,z)+2y},
   \quad \lim_{N\to\infty}N g_4=\frac{6z^D}{S_D(L,z)+2y},
   \quad S_D(L,z)=\sum_k\frac{z^4}{(L^2\ell(k)+z^2)^2}.
       \quad}                                                     \tag{17}
$$
Indeed $R\to r\,dM/dH$ and
$2M\,dM/dr=V^{-1}\sum_k(r+b\ell(k))^{-2}$.
The Ward identity (4) holds for a single transverse
component at any $N$.

For $D<4$ dominated convergence on the centred integer
momenta gives a finite sum in the limit,
$\sum_{j\in\mathbb Z^D}z^4/(4\pi^2|j|^2+z^2)^2$.
For $D>4$ the growth is of order $L^{D-4}$.
At the boundary dimension,
$$
       S_4(L,z)=\frac{z^4}{8\pi^2}\log L+O_z(1).
 \tag{18}
$$
For small $k$ replace $\ell(k)$ by $|k|^2$ using its quartic
error. The error in the integrand is bounded by a constant
times $1/|k|^2$ after extracting the normalized Riemann sum.
The remaining radial integral from order $1/L$ to order
one is logarithmic, with coefficient $|S^3|/(2\pi)^4$.
Comparing cells to the integral costs $O(1)$ by the
gradient bound and separate treatment of the central cells.
Thus the **leading rescaled** interaction vanishes in
$D\ge4$ even with $z$ fixed. The $N$ limit has been taken
first. This calculation does not bound the remainder uniformly
in $L$ at $N=4$.

## 9. Which four-dimensional behaviour should we test?

Consider the hypothesis that the four-dimensional scaling
approach is governed by a weakly coupled Gaussian fixed point
of a four-component **scalar** theory. In the convention
$g(\phi^2)^2/4!$ the leading coefficient is
$(N+8)/(48\pi^2)$ in $d g/d\log\nu$ at order $g^2$,
with $\nu$ a momentum scale. The three bubble channels
contract the vertex
$g(\delta_{ab}\delta_{cd}+\delta_{ac}\delta_{bd}
+\delta_{ad}\delta_{bc})/3$. For four identical external
indices the contraction in each channel gives $N+8$ before
the two factors $1/3$. Multiplication by $3/2$ for the
channels and symmetry factor and by the shell coefficient
$1/(8\pi^2)$ gives the stated result. See also
[Kleinert and Schulte-Frohlinde](https://hagenkleinert.de/documents/phi4/phi4.pdf).
The sign yields weakening when the cutoff is raised at fixed
renormalized length along the approach from a fixed microscopic
action. This last assertion assumes the flow from that action
enters the indicated basin.

The normalization (4) agrees with $g$ to leading order in
$D=4$ at fixed finite $z,Y$. For a Gaussian shifted by a
uniform source the first connected transverse fourth derivative
comes from one quartic vertex and is $-g\chi_T^4$ in
canonically normalized variables. Field factors cancel in
(4). Exchange via two cubic vertices induced by the shift
starts at $g^2$ when the normalized background remains
fixed. Thus the predicted slope, subject to this hypothesis,
is
$$
     \frac{1/g_4(2L)-1/g_4(L)}{\log2}
                 \longrightarrow \frac1{4\pi^2}=0.0253303\ldots .
 \tag{19}
$$
It is also the leading large-$N$ coefficient from (17)–(18)
with $N$ replaced by $N+8$. This replacement uses the
finite-component one-loop calculation. Proving (19) for
the compact $N=4$ model would be much stronger than counting
the one-loop graphs.

The [Gaussian theorem for critical four-dimensional Ising
and scalar quartic models](https://annals.math.princeton.edu/2021/194-1/p03)
does not by itself give (19) for this hard-spin vector
theory. The [four-dimensional linear sigma study](https://arxiv.org/abs/1907.07985)
tests a different trajectory with an additional scalar mass
condition. In three dimensions
[Engels and collaborators](https://arxiv.org/abs/hep-lat/0307032)
study longitudinal and transverse correlation lengths at
nonzero field. Here the same finite-size scheme and compact
target are used across dimensions.

## 10. Measuring the four-component theory

### Sampling and changing the field

The simulation uses (1) at zero external field, with four
independent chains per simulation coupling, two ordered
and two disordered starts. We use 40 local heat-bath sweeps,
each followed by a microcanonical overrelaxation sweep, for
initialization. A measurement interval consists of a **fixed
number** of [Wolff single-cluster updates](https://doi.org/10.1103/PhysRevLett.62.361)
and one sequential overrelaxation sweep. We discard the first
512 such intervals in each chain. This avoids stopping a
measurement interval according to its realized cluster sizes.
A trial with only cluster initialization showed a slow start
on large disordered lattices. Pilot records were excluded.

For a uniformly random unit direction $v$ the cluster grows
from a uniformly random site with bond probability
$1-\exp[-2\beta(v\cdot n_x)(v\cdot n_y)]$ when the product
is positive, zero otherwise. The reflection flips the signs
on the selected component of this embedded Ising model.
The local heat bath draws a direction with density
proportional to $\exp(\beta n_x\cdot\sum_{y\sim x}n_y)$.
Overrelaxation reflects the spin about its local neighbour
sum. Each step preserves the target probability.

Write $E$ for the sum of spin dot products on bonds and
$s=|S|$ for the magnitude of the total spin in Section 1.
For the first Fourier modes record $V_1$, the mean of
$|\widetilde n(k)|^2$ over axes, and $Q_1$, the corresponding
mean of $|S\cdot\widetilde n(k)/s|^2$. No field direction
is selected during the run. At the analysis stage the integral
over global orientations supplies the factor
$$
     W(x)=2I_1(x)/x,\qquad A(x)=I_2(x)/(x I_1(x)),
                        \qquad x=hs .
$$
Here $I_j$ are the modified Bessel functions. Integrating a
unit vector in four dimensions against the field gives
$W$ by the measure $\sin^2\theta\,d\theta$. Its mean
longitudinal projection is $x A$ and its second moments
are $1-3A$ longitudinally and $A$ in each transverse
direction. This gives
$$
 \begin{split}
      Y&=\overline{x^2 A},\qquad
      V\chi_T=\overline{s^2 A},\\
      V G_1&=\tfrac13\overline{(1-A)V_1-(1-4A)Q_1},\\
      R&=\overline{x^2}/Y-3-Y .
 \end{split}
 \tag{20}
$$
The bar denotes a normalized importance average including
$W(x)$. The Fourier formula subtracts the projected
longitudinal intensity $Q_1+A(V_1-4Q_1)$ from the total
and divides by three. We also use this projection to
measure the analogous longitudinal second-moment mass.
Its ratio to the transverse mass is denoted $m_{2,L}/m_{2,T}$.
The lowest longitudinal Fourier mode needs no subtraction
of a constant.

For one simulation coupling $\beta_0$, the additional
importance factor for the bond sum is
$\exp[(\beta-\beta_0)E]$. The two largest planar sizes use
three simulation couplings each. A single coupling did not
give stable interpolation on the largest plane. We added
independent samples on both sides, at both sizes, and
included all three equal-count groups at each size.
For $k$ groups the factor including the common denominator
is
$$
     \frac{\exp[(\beta-\beta_0)E]}
          {D(E)},\qquad
     D(E)=k^{-1}\sum_{i=0}^{k-1} d_i(E),\qquad
     d_i(E)=e^{(\beta_i-\beta_0)E-l_i} .
$$
Use the centred bond sum here and set $l_0=0$.
The relative log normalizations solve
$\operatorname{mean}(d_i/D)=1$ in the pooled sample.
These are the equal-count multistate equations of
[Shirts and Chodera](https://arxiv.org/abs/0801.1426).
The two remaining roots set $Y=4$ and
$G_1/\chi_T=4/(4+4L^2\sin^2(\pi/L))$.
The observable (4) is evaluated at these roots.
The interpolation finds a local matched solution. The
existence argument of Section 1 does not require the
estimated branch to be globally unique.

### Errors and independent checks

We linearize the complete fit in the empirical frequencies.
In detail, for estimating equations
$\bar U(\theta)=0$ the parameter part of the influence
is $-(\partial_\theta\bar U)^{-1}U_i$ for record $i$,
using centred terms for normalized averages. Add the
derivative of each reported quantity along this parameter
change to its direct sampling contribution. The histogram
offsets enter this calculation as well. Split the resulting
time series into nonoverlapping blocks within each chain.
In each simulation-coupling group estimate the variance
of the block means and divide by their number. Sum the
group variances with the squares of the fixed group fractions.

The primary errors use 128 records per block. The archive
includes sizes 32, 64, 256 and 512, separate fits from
ordered and disordered starts, and full retuning after
omitting each chain index in all groups of the same size.
It reports the weight-only effective count
$(\sum_i w_i)^2/\sum_i w_i^2$ and autocorrelation variance
factors from initial monotonized positive pair sums.
The weight count ignores serial dependence. Blocking
addresses serial fluctuations. These are estimated statistical
errors, with no bound on unobserved slow modes, interpolation
bias, cutoff effects or omitted terms of (19).

The independent checks include the following.

* Angular quadrature agrees through degree four. In
  particular the conditional transverse fourth moment
  is $3s^4 I_3(x)/(x^2 I_1(x))$. The code `audit.py`
  uses it to form the subtracted fourth moment directly,
  solves all parameter equations simultaneously, then
  compares finite perturbations of the record weights with
  the linearized influence. It varies the energy, total
  spin and Fourier distributions, keeping every group
  count fixed.
* On a ring of twelve spins at $\beta=4$ the independent
  harmonic trace gives a nearest-neighbour dot product
  $0.660921$ at zero field and $R=0.907782$ at $h=0.18$.
  The same simulation and orientation integral on 131072
  records give $0.661750(600)$ and $0.907235(342)$.
  The two Fourier readings and magnetization were also
  tested. The largest discrepancy of the five is about
  two estimated standard errors.
* For $c=1.15$ the exact bound (13) on
  $\log[Z(ch)/Z(h)]$ is $[0.600,0.645]$. This finite
  change of source uses the ratio of angular weights
  $W(cx)/W(x)$ on the matched sample. It is an additional
  response at the same coupling.

## 11. The fixed-size data and the doubling prediction

Here and below the numbers following $\pm$ are one
estimated standard error. All tori are periodic. Their
entire physical side in units of the transverse
second-moment length is $z=2$ in this section.

|$D$|$L$|Fitted $\beta$|$R$|$g_4$|$m_{2,L}/m_{2,T}$|
|---:|---:|---:|---:|---:|---:|
|2|8|2.7009430|0.34215|$1.97354\pm 0.00087$|$1.3025\pm 0.0007$|
|2|12|2.8221687|0.34091|$1.97728\pm 0.00074$|$1.2977\pm 0.0006$|
|2|16|2.9207762|0.34009|$1.97974\pm 0.00067$|$1.2954\pm 0.0007$|
|2|24|3.0507065|0.33947|$1.98159\pm 0.00066$|$1.2930\pm 0.0007$|
|2|32|3.1460980|0.33934|$1.98199\pm 0.00063$|$1.2929\pm 0.0008$|
|2|48|3.2959971|0.33906|$1.98281\pm 0.00042$|$1.2909\pm 0.0004$|
|2|64|3.3822141|0.33905|$1.98284\pm 0.00043$|$1.2903\pm 0.0005$|
|3|6|0.9984725|0.38445|$3.69331\pm 0.00537$|$1.3864\pm 0.0019$|
|3|8|0.9793322|0.38544|$3.68734\pm 0.00540$|$1.3910\pm 0.0019$|
|3|12|0.9609918|0.38673|$3.67960\pm 0.00596$|$1.3961\pm 0.0024$|
|3|16|0.9529163|0.38830|$3.67021\pm 0.00553$|$1.3945\pm 0.0021$|
|3|24|0.9454685|0.38843|$3.66944\pm 0.00525$|$1.3993\pm 0.0019$|
|3|32|0.9424802|0.38797|$3.67217\pm 0.00591$|$1.3998\pm 0.0021$|
|4|4|0.6313321|0.46246|$6.45045\pm 0.01881$|$1.3654\pm 0.0028$|
|4|6|0.6142620|0.49557|$6.05312\pm 0.02116$|$1.3525\pm 0.0030$|
|4|8|0.6101680|0.52230|$5.73244\pm 0.02382$|$1.3316\pm 0.0031$|
|4|12|0.6085325|0.55118|$5.38578\pm 0.02892$|$1.3072\pm 0.0035$|
|4|16|0.6082527|0.56996|$5.16052\pm 0.03425$|$1.2908\pm 0.0037$|
|4|24|0.6082184|0.59612|$4.84660\pm 0.05179$|$1.2726\pm 0.0054$|
|4|32|0.6082716|0.60242|$4.77099\pm 0.08038$|$1.2666\pm 0.0085$|
|4|48|0.6083484|0.62857|$4.45713\pm 0.12745$|$1.2395\pm 0.0120$|

![Each panel uses its own vertical scale. The open diamonds are the held-out four-dimensional measurement. The logarithmic line in the last panel uses the measured side 24 as its only normalization. Its band propagates only the statistical error of that input.](flow.png)

In the three-dimensional data the last two doublings
change $g_4$ little compared with its observed magnitude.
The two-dimensional data show a small increase and
a nearly flat last step. In four dimensions the change
between sides eight and 32 gives
$$
          \frac{1/g_4(32)-1/g_4(8)}{\log 4}
                          =0.02536\pm0.00260 .
$$
This interval was examined **after** seeing these data.
It motivated a comparison with a separate run. The close
value to (19) is not an independent forecast.

For a separate two-dimensional scale comparison,
[OpenAI, *Exact mass asymptotics for the two-dimensional
O(4) lattice model*, Theorem 1.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/exact-mass-o4.pdf)
reports a leading zero-field infinite-lattice gap
$32e^{\pi/4-1/2}\sqrt\beta\,e^{-\pi\beta}$ at large
$\beta$ for the same bond convention. Multiplying this
expression by $L$ and inserting the fitted $\beta$
gives $0.1232\pm0.0042$ at side 32 and
$0.1217\pm0.0026$ at side 64. These numbers include
only the simulation error propagated through the leading
expression. No estimate of its finite-$\beta$ remainder
is included. They are **not** predictions of the value
of $z$ in a nonzero field. The different conditions
illustrate the size of the distinction between the
zero-field dynamical mass and our volume and source
prescription.

### What the separate four-dimensional run tests

The [prediction file in commit b4177f0](https://github.com/arivero/piongap/blob/b4177f05d0dd645240fb02804975aa532c4afb13/lattice/pion-spin/prediction.json)
was recorded after the $48^4$ run started and before
inspecting any of its measurements. At side 24 the
reference was $g_4=4.846605\pm0.051794$. Two specified
extrapolations give
$$
 \begin{split}
       g_{\log}(48)
          &=\left[1/g_4(24)+\log 2/(4\pi^2)\right]^{-1}
                  =4.466526\pm0.043989,\\
       g_{\rm const}(48)&=g_4(24)=4.846605\pm0.051794 .
 \end{split}
$$
Neither uncertainty includes theoretical truncation.
The first attempt was interrupted by termination of the
processes before all records had been written. We
replayed the identical executable and seeds from the
beginning. All four saved prefixes agreed byte for byte
with the complete streams. Only the complete streams
were analysed, once each.

The measured result is
$$
      \boxed{\quad g_4(48)=4.45713\pm0.12745,\qquad
                   R(48)=0.62857\pm0.01062 .\quad}
$$
This is at $\beta=0.6083484$ and $h=2.87426\cdot10^{-5}$.
Combining the independent reference and measurement errors
in quadrature gives
$$
 \begin{split}
     g_4(48)-g_{\log}(48)
               &=-0.00939\pm0.13483,\\
     g_4(48)-g_{\rm const}(48)
               &=-0.38947\pm0.13758 .
 \end{split}
$$
The differences are $-0.07$ and $-2.83$ combined standard
errors respectively. They use the **same** new measurement
and are not independent tests. The inverse-coupling slope
from this doubling is $0.02601\pm0.00979$. For comparison
the last measured doubling at $z=2$ changes $g_4$ by
$+0.00085\pm0.00077$ in two dimensions and
$+0.00197\pm0.00809$ in three.

The 933888 records in this comparison cover 21 geometries
and 100 chains including the additional planar couplings.
At $48^4$ the 16384 records have a weight-only effective
count of 5845, with a largest normalized weight of
0.00215. The fitted coupling moves by 0.228 times the
inverse sample standard deviation of the bond sum.
The ordered and disordered starts give 4.4969 and 4.4197.
Omitting one chain gives central values from 4.3611 to
4.5324. Across the five block sizes the error on $g_4(48)$
ranges from 0.1213 to 0.1275. The standardized difference
from the constant extrapolation ranges in magnitude from
2.83 to 2.96. Across all geometries the largest estimated
autocorrelation variance factor for $R$ is 5.36 or less.
The largest start-type difference of $g_4$ is about
2.27 estimated errors of the difference. At the last
size the measured source cost in (13) is
$0.62710\pm0.00051$, within its exact bounds.

These results favour a weakening coupling over a constant
on the specified doubling. One successful doubling cannot
decide the limiting coupling. The scalar-flow prediction
requires the microscopic action to approach the postulated
fixed point, and the competing constant refers to a finite
step with no corrections. A nonzero limit with substantial
finite corrections is a different hypothesis.

## 12. Increasing the physical size and changing the sampler

The readings at $z=2$ leave a box only two transverse
correlation lengths wide. To check the dependence on this
choice, keep
$$
          \frac{F_2^2}{m_2^{D-2}}=\frac{4}{2^D},\qquad
            Y=4(z/2)^D ,
 \tag{21}
$$
and take $z=4,6$. This gives $Y=64,324$ in four dimensions.
In units of $m_2$ a horizontal comparison at fixed
$\xi_T=L/z$ changes physical volume while keeping spacing
fixed. At fixed $z$ an increase of $\xi_T$ refines the
lattice at fixed physical measurements. These two changes
have appreciably different effects. Neither is by itself
the joint limit of Section 5.

Use the independent `source.cpp` simulation at **nonzero
field**. It stores one unit spin per site. One record follows
a red-black sweep of local heat baths, then a state-independent
uniformly random number of red-black overrelaxation sweeps
from one to $\max(3,\xi_T)$, inclusive. Use the local vector
$\beta\sum_{y\sim x} n_y+h e_0$ in both updates. The heat
bath samples a cosine $u$ with density proportional to
$\sqrt{1-u^2}\exp(a_0u)$ where $a_0$ is the length of this
vector. In the large-$a_0$ branch draw $1-u$ from a gamma
law with shape $3/2$, rate $a_0$, and accept with the
remaining factor $\sqrt{(1+u)/2}$ within the interval.
At small $a_0$ use direct rejection against Haar.
The production chains use two ordered and two disordered
starts and discard 512 full record intervals each.
Calibration runs are excluded.

The shape data now include the second and third frequencies
as well as the first, the actual unrotated longitudinal
sum, and the same orientation invariants as before.
At simulation field $h_0$, taking moments conditioned
on the orientation invariants is still exact. Replace
$W(hs)$ by $W(hs)/W(h_0s)$ in the importance weights.
The same input field is used for both ensembles on the
$36^4$ torus. A single histogram at $\beta=0.60635$ on
that torus did not bracket both target readings. We
added an independent equal-count group at $0.60695$
and kept both in the multistate fit. Three measurements
at $z=2$ use the new sampler as a replication check
and do not enter the forecast in Section 11.

### Results

|$D$|$z$|$\xi_T$|$L$|$g_4$|$m_{2,L}/m_{2,T}$|
|---:|---:|---:|---:|---:|---:|
|2|4|4|16|$2.54929\pm 0.00188$|$1.751\pm 0.008$|
|2|4|6|24|$2.55977\pm 0.00173$|$1.748\pm 0.007$|
|2|4|8|32|$2.56151\pm 0.00194$|$1.734\pm 0.008$|
|2|4|12|48|$2.56524\pm 0.00181$|$1.743\pm 0.008$|
|2|6|4|24|$2.62160\pm 0.00265$|$1.978\pm 0.033$|
|2|6|6|36|$2.62538\pm 0.00292$|$1.923\pm 0.030$|
|2|6|8|48|$2.62800\pm 0.00326$|$1.950\pm 0.032$|
|2|6|12|72|$2.63475\pm 0.00302$|$1.963\pm 0.034$|
|3|4|3|12|$4.90093\pm 0.00936$|$1.984\pm 0.022$|
|3|4|4|16|$4.90093\pm 0.01136$|$1.994\pm 0.025$|
|3|4|6|24|$4.90047\pm 0.01041$|$2.051\pm 0.026$|
|3|4|8|32|$4.87446\pm 0.01212$|$1.999\pm 0.027$|
|3|6|3|18|$5.00674\pm 0.01288$|$2.205\pm 0.064$|
|3|6|4|24|$4.97809\pm 0.01173$|$2.146\pm 0.064$|
|3|6|6|36|$4.96354\pm 0.01638$|$2.140\pm 0.069$|
|3|6|8|48|$4.96764\pm 0.01633$|$2.152\pm 0.075$|
|4|4|2|8|$8.81837\pm 0.04017$|$1.911\pm 0.030$|
|4|4|3|12|$8.00861\pm 0.05604$|$1.702\pm 0.027$|
|4|4|4|16|$7.64259\pm 0.06685$|$1.644\pm 0.027$|
|4|4|6|24|$7.11442\pm 0.09855$|$1.537\pm 0.030$|
|4|4|8|32|$6.61103\pm 0.17512$|$1.458\pm 0.044$|
|4|6|2|12|$8.78823\pm 0.04725$|$1.834\pm 0.056$|
|4|6|3|18|$8.07187\pm 0.06225$|$1.703\pm 0.049$|
|4|6|4|24|$7.70666\pm 0.07446$|$1.681\pm 0.049$|
|4|6|6|36|$7.32049\pm 0.09333$|$1.644\pm 0.055$|

![Refinement at fixed physical sides of four and six correlation lengths. Horizontal offsets separate overlapping points. The last panel tests the longitudinal second Fourier reading against a single transition at the frequency fitted from the first reading.](volumes.png)

In four dimensions at $z=4$ the full change from $\xi_T=2$
to eight is $-2.2073\pm0.1797$, with inverse coupling slope
$0.02731\pm0.00291$ per unit log refinement. At $z=6$ the
change from two to six is $-1.4677\pm0.1046$ with slope
$0.02077\pm0.00168$. The latter slope lies below the leading
coefficient (19) by about 2.7 estimated statistical errors.
The finer doubling from three to six gives $0.01835\pm0.00287$.
A decrease of the interaction is visible in both comparisons.
The different slopes warn against assigning a universal
coefficient from these sizes. Neither a fixed nonzero
limit at yet finer spacing nor eventual Gaussianity is
decided by the data.

The $z=6$ changes from the coarsest to finest spacings
are $+0.01315\pm0.00402$ in two dimensions and
$-0.03910\pm0.02079$ in three. The relative changes
are much smaller there. At a fixed spacing increasing
$z$ from four to six changes $g_4$ by $+0.0665\pm0.0038$
for $(D,\xi_T)=(2,8)$, by $+0.0772\pm0.0163$ for
$(3,4)$ and by $+0.206\pm0.136$ for $(4,6)$.
A difference between the finite-volume schemes cannot
be assigned to ultraviolet running alone.

### A one-transition test at finite time period

There is an exact inequality available for every row of
the data. For either channel $A$ let
$r_j=\widehat G_A(k_j)/\widehat G_A(0)$,
$k_j=2\pi j/L$, using a single axis as time and summing
the other coordinates. Subtract the expectation of the
longitudinal operator before forming the covariance.
By inserting transfer eigenstates in the periodic trace,
a pair of levels with energy difference $E>0$ in lattice
units has frequency ratio
$$
           x_j(E)=
         \frac{4\sinh^2(E/2)}
                    {4\sinh^2(E/2)+4\sin^2(\pi j/L)} .
 \tag{22}
$$
Indeed writing $q=e^{-E}$ the sum of the two orderings is
proportional to $q^t+q^{L-t}$. Summing the finite geometric
series and dividing by its zero-frequency value gives
(22). Equal energies contribute only to the zero mode
and are assigned $x_j=0$ at the nonzero frequencies.
All the zero-frequency weights are nonnegative, including
the centred diagonal contribution. Normalize them to unit
total mass and let $X=x_1(E)$ under this probability.
Then $r_1=\mathbb E X$ and for
$c=\sin^2(\pi j/L)/\sin^2(\pi/L)>1$,
$$
 \begin{split}
       r_j&=\mathbb E f_c(X),\qquad
               f_c(x)=\frac{x}{c-(c-1)x},\\
       r_j-f_c(r_1)&=
          \frac{c(c-1)}{[c-(c-1)r_1]^2}
              \mathbb E\frac{(X-r_1)^2}{c-(c-1)X}\ge0 .
 \end{split}
 \tag{23}
$$
This is the exact remainder after subtracting the tangent
at $r_1$. Equality requires the contributing frequency
ratios to agree. The measurement probes a distribution
of **thermal energy differences**. Static diagonal variance
or several transitions can yield an excess. It need not
be a second particle pole.

For example with the independent sampler at $D=4,z=2$,
$\xi_T=4$, the transverse excess at the second frequency
is $0.000466\pm0.000075$. Inserting the central value
in (23) puts the variance of $X$ between $0.000572$
and $0.001953$. These two numerical endpoints inherit
the statistical uncertainty. At $D=4,z=6,\xi_T=6$
the transverse excess is $-0.00006\pm0.00113$, compatible
with zero. The longitudinal excess at $z=4$ is clear in
the two- and three-dimensional comparisons. For example
at $\xi_T=4$ it is $0.0353\pm0.0013$ in two dimensions,
$0.0256\pm0.0028$ in three and $-0.0016\pm0.0027$ in
four. Negative empirical estimates are fluctuations
about a nonnegative population quantity. This comparison
is independent of the relativistic spectral ordering test
of Section 6, which applies after the physical limits.

There is a useful consistency check before inverting
the three frequency readings. Let
$D_j=r_j-f_{c_j}(r_1)$,
$c_j=\sin^2(\pi j/L)/\sin^2(\pi/L)$ and
$A_j=c_j(c_j-1)/[c_j-(c_j-1)r_1]^2$. Then
$$
          \frac{c_2}{c_3}\frac{A_3}{A_2}D_2
                     \le D_3\le\frac{A_3}{A_2}D_2 .
 \tag{24}
$$
This follows by comparing the denominators inside the
expectations in (23) for each $X\in[0,1]$.
For the transverse $D=4,z=2,\xi_T=4$ case above,
the margin on the left is
$-0.0000497\pm0.0000447$ with the correlated error.
Thus the central values taken as exact data would
be inconsistent even though their individual excesses
are positive. Across both channels and all 28
finite-field geometries the worst signed margin is
$-1.48$ estimated standard errors. We do not assign
a mass spectrum by an exact fit to those central values.

### Precision checks

The finite-field archive contains 901120 records.
The smallest weight-only effective fraction is 0.8159
and no single normalized weight exceeds 0.000272.
The largest estimated autocorrelation variance factor
of the $R$ influence series is 7.4. The largest
difference in $g_4$ between the two start types is 1.92
times the estimated standard error of their difference.
The first two conditional orientation moments differ
from the actual longitudinal readings by at most 2.12
block errors. Changing the block size from 32 to 512
gives errors between $0.0879$ and $0.0967$ on the
$36^4$ coupling, compared to $0.0933$ at block 128.
Retuning with one chain index removed gives readings
from 7.242 to 7.391.

The three $z=2$ comparisons are as follows. The last
column is the signed difference of the finite-field
and cluster estimates divided by their combined error.

|$D$|$L$|Direct field $g_4$|Zero-field clusters $g_4$|Pull|
|---:|---:|---:|---:|---:|
|2|16|$1.97926\pm0.00048$|$1.97974\pm0.00067$|$-0.57$|
|3|8|$3.67545\pm0.00461$|$3.68734\pm0.00540$|$-1.67$|
|4|8|$5.65066\pm0.03895$|$5.73244\pm0.02382$|$-1.79$|

All three differences have the same sign. The comparison
is useful at the precision shown, and does not exclude
smaller common biases. An independent positive-field
ring test with 131072 records compares magnetization
and the four frequencies $0,1,2,3$ in both channels
with a harmonic trace. The largest discrepancy is 2.09
estimated standard errors or less. The code
`volume_audit.py` uses the fourth angular moment as
an independent coupling measurement and perturbs the
histogram frequencies to test the full derivative in
four cases, including the two-group $36^4$ case.
Converting the stored real observables to single precision
after centring the energy changes the reported estimates
by less than $0.00001$ estimated standard errors in the
finite-field sample.


After observing the common direction of the three
differences we repeated both calculations with fresh
seeds at the same three target settings. Four chains
of 65536 records after 1024 discarded intervals were
used per method per dimension. The independent repetition
in `crosscheck.py` gave the following.

|$D$|$L$|Direct field $g_4$|Zero-field clusters $g_4$|Pull|
|---:|---:|---:|---:|---:|
|2|16|$1.97997\pm0.00018$|$1.97956\pm0.00025$|$+1.32$|
|3|8|$3.68187\pm0.00161$|$3.68500\pm0.00199$|$-1.22$|
|4|8|$5.76812\pm0.01274$|$5.76906\pm0.01235$|$-0.05$|

A common sign did not recur. The original four-dimensional
direct-field estimate differs from its repeat by about
2.9 combined errors. This is a reason to keep the separate
runs visible. We have not replaced measurements in the
original comparison with the repeats.

## 13. Which postulate has been tested?

The finite-stiffness question has different answers at
different levels of the construction.

* **At the cutoff**, (1) is a positive, reflection-positive
  measure on compact spins. The matching equations have
  solutions. This is much weaker than a continuum result.
* **At fixed physical volume**, all smeared moments have
  subsequential limits. One susceptibility ratio tests
  Gaussianity of the entire spin field. A surviving
  fourth cumulant occurs off the coincidence diagonals.
* **As volume grows**, the same ratio still tests
  Gaussianity at fixed positive mass parameter and
  stiffness. A nonzero deficit forces propagation.
  Equation (B9) gives a separate, exact tail condition
  for the physical gap when there are pion states.
  Restoration of full Euclidean invariance is an additional
  issue in this limit.
* **For an interacting relativistic limit in four dimensions**,
  the ordering of the scalar and pion spectral weights
  would have to reverse somewhere by (S2). The bound
  (S8) shows how a finite search range can follow from
  low-energy input. The finite-torus couplings decrease
  in four dimensions for three choices of $z$. Their
  limiting values are not proved by these measurements.
* **For identifying quark observables**, the signed
  short-distance test (S9) is independent of the value
  of the gap. It already rules out a direct coordinate
  identification with the stipulated free Dirac
  ultraviolet moments, under its field hypotheses.

The nearest-neighbour action has the explicit free
trajectory of Section 2, at the cost of divergent
stiffness. With a
[different positive bond kernel](https://github.com/arivero/piongap/blob/273eca5b7cf701a4f74318c7bfe773e39376ae57/papers/pion-range/paper.md)
one can retain finite stiffness, prove a full induced
mass in $D>2$, and produce an interacting continuum
example in $D=2$. In that example an explicit source
allows [local scalar reconstruction by pion products](https://github.com/arivero/piongap/blob/40601215923a5bc1b3222ea5c10cae5e7a2f8627/papers/longitudinal-pion/paper.md).
The broader [energy-density comparison](https://github.com/arivero/piongap/blob/973f0eda91655ca6b5bab63f14c6c2ba8231f1f9/papers/energy-density-gap/paper.md)
gives an alternative sufficient matching requirement
for gap transfer to theories with a local generator of
time translations. None of these changes of action or
observable proves an interacting nearest-neighbour
limit in four dimensions.

## Appendix. When is the ultraviolet problem literally a scalar one?

Here is an exact equivalence with a second **bosonic**
construction problem. It is useful when comparing dimensions.
It also exhibits how completeness can be lost when a coupling
is taken to zero.

Change one assumption of (1). Permit $k$ compact spins
in one lattice cell, with permutation-invariant positive
pair interactions in the cell and between neighbouring
cells. The internal dimension of each spin stays four.
One can regard the spins as occupying distinct sites in
a subdivided cell. Their couplings need not respect
translations smaller than a cell. In particular $k$ is
an additional regulator. This is a vector version of
the [Simon–Griffiths block approximation](https://inspirehep.net/literature/87159).
We include the transfer and generated-space arguments
because convergence of a partition function alone would
not suffice for a gap comparison.

### The radial variable from compact spins

At a fixed lattice regulator consider the ordinary
four-component quartic measure with density
$$
     \exp\left[-\lambda\sum_x |y_x|^4
            -\tfrac12\sum_x r_x |y_x|^2
             +\sum_{xy}J_{xy} y_x\cdot y_y
             +\sum_x H_x y_x^0\right]\prod_x d^4 y_x .
 \tag{A1}
$$
Here $\lambda>0$, $J_{xy}\ge0$, $H_x\ge0$ and $r_x$
are real. All can depend on the cutoff in a subsequent
limit. Each unoriented edge appears once.
At one site take $k$ independent Haar spins $n_i$
and define
$$
        S=k^{-1/2}\sum_{i=1}^k 2n_i,\qquad
        Y=c k^{-1/4} S,\qquad c=(24\lambda)^{-1/4}.
$$
Tilt the spin measure by $\exp(|S|^2/2)$.
On the whole graph add the quadratic, bond and linear
terms of (A1) using $Y$ instead of $y$. Do **not**
insert the quartic term. For fixed graph parameters
the resulting spin law has only positive pair couplings
and nonnegative sources for all sufficiently large $k$.
Indeed the coefficient of $|S|^2/2$ in a cell is
$1-r_x c^2/\sqrt k$.
For $k=1$ the intra-cell term is constant and $Y=2c n$.
The one-spin nearest-neighbour member is then (1) at
rescaled couplings.

**Proposition 3.** At every fixed finite graph the
moments of $Y$ tend to those of (A1) as $k\to\infty$.
For repeated finite spatial slices with positive
sitewise time couplings, the normalized transfers
converge on their nonzero parts in the sense detailed
below, including the first positive energy.

*The one-cell law.* Under the tilted one-cell measure
without the $r,J,H$ terms, add an independent
standard Gaussian $Z$ in four dimensions. The variable
$z=S+Z$ has density proportional to
$$
             e^{-|z|^2/2} W(2|z|/\sqrt k)^k,
$$
by cancellation of the $S$ square in the convolution.
Here $W$ is the angular function of Section 10.
Thus $c k^{-1/4} z$ has density proportional to
$\exp[-k v(y/(c k^{1/4}))]$ with
$v(u)=|u|^2/2-\log W(2|u|)$.
The [one-site estimate (5)](https://github.com/arivero/piongap/blob/273eca5b7cf701a4f74318c7bfe773e39376ae57/papers/pion-range/paper.md#the-two-marginal-measures)
gives convergence of the exponent to $-\lambda|y|^4$.
Its opposite is bounded below by
$C_\lambda\min(|y|^4,\sqrt k\,|y|^2)$.
For every fixed $A>0$ the densities therefore give
uniformly integrable $e^{A|y|^2}$ along the tail.
The added Gaussian has vanishing size after rescaling.
Conditional Jensen gives the same uniform exponential
bounds for $Y$ itself. This proves weak and moment
convergence in one cell. Independence before reweighting
and domination by a fixed exponential of the sum of
squares prove the full finite-graph assertion.

*Transfer convergence.* Write the symmetric one-step
kernel relative to the product of tilted one-cell laws,
putting half the spatial, quadratic and source terms at
each end. All dependence on the microscopic spins is
through the block vectors $Y$. The orthogonal complement
of functions of these vectors is mapped to zero in one
step. On the nonzero part the transfer is precisely the
one with these same kernel factors on the block-vector
law. In particular a microscopic label orthogonal to the
block variables cannot produce a hidden finite energy.

Represent each of the one-cell laws on a common space
by using the same uniform angle and the inverse radial
distribution function applied to one uniform number.
The radii converge almost surely since the limit has
strictly positive density away from zero. The resulting
kernel operators on the common space can have extra
zero modes from the representation. All nonzero eigenvalues
are preserved by conditional averaging. The kernels
converge in $L^2$ of the two slices by the exponential
bounds, including with fixed polynomial insertions.
Consequently the operators converge in Hilbert–Schmidt
and operator norm. The positive kernel has a simple top
eigenvalue, and each transfer is positive semidefinite
by the exponential series for the temporal bonds. The
first two eigenvalues converge, with the second limit
strictly positive by the linear spin features. The
normalized transfer gap and its physical rescaling at
that fixed regulator converge. Polynomial correlations
on the cylinder converge as well, by the ground
projection and the same bounds on kernels with insertions.
$\square$

Consequently in the order $k\to\infty$ **before**
removing the lattice regulator the spin-block problem
is exactly the quartic scalar problem in any dimension.
For a specified countable sequence of boxes and tests
there is also a diagonal choice of $k$ matching each
finite growing list of readings up to an error tending
to zero. One may require convergence of the physical
gap on that same diagonal by choosing the tolerance
on the log eigenvalue ratio smaller than the time spacing
by a vanishing factor. This is an existence argument
for a choice of $k$ and provides no bound uniform down
to $k=1$. In particular the implication cannot be
reversed to claim that the ordinary one-spin model has
the same critical limit.

For a numerical check the script `block.py` takes $c=1$
in a single cell, without inter-cell terms or additional
quadratic or linear terms. It integrates the radial density
of the convolved variable and subtracts the independent
Gaussian contributions to the second and fourth moments.
The pair $(\mathbb E|Y|^2,\mathbb E|Y|^4)$ changes from
$(4,16)$ at $k=1$ through $(4.053496,17.732510)$ at
$k=2$ and $(4.330637,23.798742)$ at $k=4096$, tending
to $(\sqrt{6\pi},24)$. The second case is also calculated
by a direct integration over the relative angle of two
spins.

### A scalar interaction and the density of pion histories

At fixed cutoffs the quartic model itself admits an
exact result about which states its pions see. Take a
finite connected spatial graph with strictly positive
couplings on the edges, positive sitewise temporal
coupling $b$ and $\lambda>0$. Write $y_x=(s_x,p_x)$.

**Proposition 4.** For nonnegative fields with $H_x>0$ at
at least one site, bounded
functions of $p$ and their time translates on the
vacuum generate the whole transfer space of (A1).
At $H=0$ on every site the generated space is precisely
the even subspace under simultaneous reversal of all
$s_x$. In the decoupled Gaussian case $\lambda=0$,
when the quadratic measure is stable, the mixing
mechanism is absent.

*Proof.* Use Lebesgue measure on the slice variables
and move the one-site factors to the symmetric transfer
kernel. Its block from pion coordinates $p'$ to $p$
has the form
$$
       T_{pp'}=c(p,p') M_{r(p)} K M_{r(p')},\qquad
       M_r(s)=\exp(-\sum_x r_x s_x^2),\quad
       r_x(p)=\lambda |p_x|^2 .
 \tag{A2}
$$
Here $c(p,p')>0$ is scalar, and $K$ is the pure
longitudinal kernel
$A(s)\exp(b\sum s_x s'_x)A(s')$. The function $A$
is the exponential of half of the longitudinal
on-slice log weight. Its leading quartic is strictly
negative. All kernels needed below are Hilbert–Schmidt.
$K$ is positive with dense range. Indeed its quadratic
form is a sum of squares of polynomial moments against
$A$ with strictly positive coefficients. Vanishing of
all of them forces the function to vanish by uniqueness
of the Fourier transform, since quartic decay makes the
moment generating function entire.

Let $X$ project onto the closed history space. It
commutes with all bounded pion multipliers and with the
transfer, by reduction under self-adjoint generators.
Thus $X=X(p)$ is a measurable projection on the
longitudinal fibres. Commutation with (A2) holds for
almost every pair of pion values and we can cancel the
positive scalar $c(p,p')$. Define a bounded injective map
from the longitudinal Hilbert space into the full one by
$$
        (Vf)(p)=w(p)M_{r(p)}K^{1/2}f
$$
for any strictly positive $w$ of finite $L^2$ norm.
The cancelled equation gives $[X,VV^*]=0$.
Polar decomposition yields an orthogonal projection
$Y$ with $XV=VY$. Indeed $X$ preserves the closure of
the range of $V$ and commutes with the square root
of $VV^*$ there. Passing through the polar isometry
gives the stated identity.

Since $X$ is fibrewise, $Y$ commutes with
$V^*1_E(p)V$ for every pion set $E$, and hence with
$K^{1/2}M_{2r}K^{1/2}$ for almost every $r$ in the
positive orthant. The image of pion measure has full
support there since $\lambda>0$. Strong continuity
extends this to all $r\ge0$. At zero we get commutation
with $K$. Its square root has dense range, so cancellation
in matrix elements gives $[Y,M_r]=0$ for all $r$. In
$XV=VY$, the range of $M_{r(p)}K^{1/2}$ is dense for
each finite $p$, so $X(p)=Y$ almost everywhere. No
unbounded inverse of a Gaussian multiplier is needed.

Now $Y$ is fibrewise over $u_x=|s_x|>0$, acting on
signs $\epsilon_x=\operatorname{sign}s_x$. In the sign
basis indexed by subsets $B$ with characters
$\prod_{x\in B}\epsilon_x$, the bare angular kernel
$\exp(b\sum_x u_x u'_x\epsilon_x\epsilon'_x)$ is
diagonal with eigenvalues proportional to
$\prod_{x\in B}\tanh(b u_xu'_x)$, with the same positive
factor for every $B$. Conjugate $Y(u)$ by the positive
diagonal $A(u,\epsilon)$ to get
$D(u)=A(u)^{-1}Y(u)A(u)$ on each finite sign fibre.
The block commutation with $K$ becomes
$D(u)K_{uu'}=K_{uu'}D(u')^\dagger$ for the bare
angular kernel. A nonzero entry between different
subsets would factor their eigenvalue ratio into a
function of $u$ times one of $u'$. On any site of
the symmetric difference this would factor
$\tanh(b u_xu_x')$ or its inverse. This is impossible
by the cubic term at zero, using continuity of the
cross-product identity for four positive arguments.
Thus $D$ is a constant real diagonal projection in
the character basis.

Self-adjointness of $Y$ gives commutation of $D$ with
$A(u)^2$, hence with its logarithm. Its nonconstant sign
terms are the fields $H_x u_x\epsilon_x$ and bonds
$J_{xy}u_xu_y\epsilon_x\epsilon_y$. Varying the radii
separates them. Each field connects a subset with the
subset toggled at that site. Together the edge
toggles generate all changes by even subsets on a connected
graph, by summing along paths modulo two. Adding even one
field toggle connects the two parity classes. Hence with
a positive field at any site all entries of the projection
agree. It is nonzero on the vacuum, so it is the identity.
With no field the edge toggles preserve parity. The
positive vacuum has
a nonzero constant sign component and all pion words
are globally even. This selects precisely the even
projection. The Gaussian claim follows by independence
of the longitudinal and transverse coordinates.
$\square$

This proof is at finite spatial regulator. The
[interacting plane reconstruction](https://github.com/arivero/piongap/blob/40601215923a5bc1b3222ea5c10cae5e7a2f8627/papers/longitudinal-pion/paper.md)
uses a different argument to retain local substitutions
after cutoff removal. In the Gaussian limits of the
[shrinking-range construction](https://github.com/arivero/piongap/blob/273eca5b7cf701a4f74318c7bfe773e39376ae57/papers/pion-range/paper.md)
one loses the scalar direction even though the gap can
stay fixed. This is why a finite-regulator completeness
proof needs a separate analysis under refinement.
