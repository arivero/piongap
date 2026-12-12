---
title: "A sufficient Wilson estimate for the Yang–Mills gap"
subtitle: "From relaxation of gauge-invariant time differences to physical decay"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

A scalar field-space estimate would suffice for a physical
Yang–Mills gap on the periodic Wilson histories considered
here. In the action convention $\beta\sum_p(1-\operatorname{Re}
\operatorname{tr} U_p/N)$, it is enough to bound the
gauge-invariant Langevin generator below by $c\beta a^2$
on the complement of functions invariant under Euclidean
time translations. A weaker version only tests the weight
of slow modes in particular bounded observables. We prove
the implication, with an explicit positive physical
rate. The required estimate at weak bare coupling is open.

The proof uses the locality of the Wilson Hessian on link
indices. A shifted inverse controls spatial propagation
without a uniform lower bound on all one-forms. An expansion
in this inverse needs an estimate only on scalar functions.
The constants multiply variances, allowing the use of
bounded approximations of the renormalized fields.
We also give continuum criteria involving a countable total
family and successive doublings of Euclidean time. A
second approach uses conditional prediction on alternating
time slices. It recovers the exact gap of a two-dimensional
Wilson circle and gives a distinct, unresolved estimate
in four dimensions.

## 1. Which part of the pion proof can be used?

In a [compact pion construction](https://github.com/arivero/piongap/blob/273eca5b7cf701a4f74318c7bfe773e39376ae57/papers/pion-range/paper.md#4-a-mass-from-the-spin-constraint-including-in-four-dimensions)
a conditional fluctuation estimate gives a positive shift
in an operator representing covariances. Its inverse
controls decay with Euclidean separation. There the shift
can be computed and gives the physical mass in a Gaussian
limit. Here the local interaction is a plaquette product.
The spin Hessian, its coefficient $c_D$ and its correlation
signs have no assumed gauge analogue.

What survives is a mathematical question. Can a lower bound
for an operator **differentiating in configuration space**
give an exponential decay rate in **physical time**?
The operators have different spectra. For example, on a
Gaussian lattice with action
$\beta(\phi,(\mathcal L+a^2m^2)\phi)/2$, the scalar
Langevin gap in the convention below is $\beta a^2 m^2$.
The physical gap is $2a^{-1}\operatorname{arsinh}(am/2)$.
The first number tends to zero at fixed $\beta$ as the second
tends to $m$. Keeping track of this square-root conversion
is important.

The use of stochastic dynamics for lattice Yang–Mills and
mass gaps has precedents, in particular
[Shen, Zhu and Zhu](https://arxiv.org/abs/2204.12737)
at strong coupling. See also
[Gubinelli, Hofmanová and Rana](https://arxiv.org/abs/2305.12017)
for continuum correlation decay from stochastic quantization
in a different theory. We use a weighted Hodge Laplacian
and spectral projections on the **original finite Wilson
probability space**. No simulation-time convergence estimate
is inferred from individual plaquette measurements.

### What the continuum construction supplies

Use one compact connected gauge group, one fixed
representation and one Wilson history. For explicit
constants below take $SU(N)$ in its fundamental
representation. Work in units $\hbar=c_{\rm light}=1$.
In the
[November construction, Eq. (2.28)](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=13)
$\beta=1/g_{\rm bare}^2$ in front of the normalized
plaquette cost. The spacing $a$ tends to zero at fixed
physical period $R$. Then take one admitted increasing
sequence of periods and its common refinement for the
field hierarchy. A vacuum character gives a physical
theory. The [scope statement](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/README.md)
separates this construction from the mass-gap problem.

In particular, for the finite smeared boundary words specified
in [the internal reconstruction estimates](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/EveryPhase/Extension.lean#L44-L68)
the positive energy measure obeys, in reference units,
$$
      \nu_v((0,u])\le C_v u^2,\quad 0<u\le1,\qquad
      \langle v,(e^{-tH}-P_0)v\rangle\le C'_v t^{-2},
                              \quad t\ge1 .
 \tag{1}
$$
This is also the content of
[Section 46.4 of the manuscript](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=391).
Here $P_0$ removes the entire zero-energy space.
The constants can depend on the word. The measure
$\mathbf1_{(0,1)} E\,dE$ meets both estimates and has
positive weight in every open interval above zero.
The target is one $\Delta>0$ with
$\nu_v((0,\Delta))=0$ on a **total** field family.

Section 2 gives equivalent tests directly in the limiting
vacuum. Sections 3–5 give a separate sufficient estimate
with a local generator on the cutoff tori. We use the
bounded grid representatives of the November manuscript,
and make the transfer through those representatives explicit.
The calculation compares neither the vacuum nor the transfer
operator of a matter theory to the pure theory.

## 2. What would be equivalent to the target?

Choose a countable total family of nonzero vectors $v_j$
in the excited space, obtained by projecting the finite
field words off the vacuum. Use a countable dense set of
tests and the span of their words. In a nontrivial theory
one can weight their positive measures by strictly positive
numbers $w_j$ so that
$$
     C(t)=\sum_j w_j\langle v_j,e^{-tH}v_j\rangle,\qquad
                  C(0)=1,\qquad C(t)\le K t^{-2}\quad(t\ge1).
 \tag{2}
$$
For example start with weights
$2^{-j}/(1+\|v_j\|^2+C'_j)$ from (1) and normalize.
The spectral support of the sum has the full lower edge.
If the spectral projection on an open interval is nonzero
it cannot annihilate the entire family.

The [positive-measure test in the pion gap paper](https://github.com/arivero/piongap/blob/6272365fbc7ac21863ac747589bd30936a9c9f38/lattice/pion-spin/gap.md#7-after-cutoff-removal)
now applies without any spin inequality. The gap equals
the abscissa of convergence of $\int_0^\infty e^{\mu t}C(t)\,dt$,
with zero allowed as the answer. Equivalently for
$b_n=\int_0^\infty t^{2n} C(t)\,dt/(2n)!$ the gap is
positive precisely when every moment exists and
$\sup_n b_{n+1}/b_n<\infty$. The supremum is then
$\Delta^{-2}$. These are moments of $E^{-2}$ against
$E^{-1}\,d\nu(E)$, so log convexity and the root test
prove the assertion. Estimate (1) supplies $b_0$.

### A test with two separations

One can also avoid taking high derivatives. Fix a time
unit $\tau>0$. For a trial gap $\delta>0$ define
$$
   D_\delta(t)=e^{-\delta t}+\frac{C(t)}{1+t/\tau},
   \qquad
   Q_\delta(t)=\frac{D_\delta(2t)}{D_\delta(t)^2}.
 \tag{3}
$$
For **any** sequence $t_n\to\infty$ the following are
equivalent.

1. $\Delta\ge\delta$.
2. $Q_\delta(t_n)$ is bounded.
3. $Q_\delta(t_n)\to1$.

Indeed if $\Delta\ge\delta$, then
$0\le C(t)\le e^{-\delta t}$ and
$$
 \frac1{(1+1/(1+t/\tau))^2}\le Q_\delta(t)
                              \le 1+\frac1{1+2t/\tau}.
$$
If $\Delta<\delta$, some interval ending strictly below
$\delta$ has positive weight. Eventually $e^{-\delta t}$
is smaller than the second term of $D_\delta(t)$.
Since $C(2t)\ge C(t)^2$ by positivity and $C(0)=1$,
$$
                   Q_\delta(t)\ge
                     \frac{(1+t/\tau)^2}{4(1+2t/\tau)}
                               \longrightarrow\infty .
$$
The denominator $1+t/\tau$ makes the divergence hold
even for an isolated lower level. This comparison uses
only positive numbers. Testing a finite list of times
cannot exclude an arbitrarily weak extra spectral line.

### A sufficient estimate without choosing a trial mass

A polynomial loss on doubling would already improve (1)
to a gap if the exponent were small enough. Suppose for
all sufficiently large dyadic times $t$ in reference units
$$
               C(2t)\le A t^p C(t)^2,\qquad 0\le p<2 .
 \tag{4}
$$
Then for any such starting time $T$,
$$
         \Delta\ge \frac1T
           \log\frac{1}{2^p A T^p C(T)} .
 \tag{5}
$$
Indeed iterate (4) and take the limit of
$-\log C(2^k T)/(2^k T)$, using
$\sum_{k\ge0}2^{-k-1}=\sum_{k\ge0}k2^{-k-1}=1$.
Equation (2) makes (5) positive at some sufficiently large
$T$. The exponent two is a real obstruction to this
argument. For the normalized measure $E e^{-E}dE$ one
gets $C(t)=(1+t)^{-2}$ and $C(2t)/C(t)^2\sim t^2/4$.

In the Hilbert direct sum take
$v=(\sqrt{w_j}v_j)_j$ and the diagonal Hamiltonian.
The reciprocal of the ratio in (4) is the fraction
of the squared norm of $e^{-tH}v$ projected back onto
the unit vector $v$. Thus (4) asks for a quantitative
overlap. It is a sufficient condition and can fail
even for a gapped spectrum if weight near the bottom
is too thin. The equivalence (3) does not assume (4).


## 3. A locality estimate for configuration-space derivatives

Consider a finite product of compact connected Riemannian
manifolds indexed by links $e$. Use the product metric and
a smooth probability $d\omega=Z^{-1}e^{-S}d{\rm vol}$.
On scalar functions write
$$
          A=d_\omega^* d=-\Delta+\nabla S\cdot\nabla ,
$$
where $d$ is the exterior derivative and $d_\omega^*$
its adjoint in the probability measure. The scalar null
space consists of constants. We work with complex functions,
using the Hilbert-space covariance
$\operatorname{Cov}(F,G)=\langle F-\omega F,G-\omega G\rangle$,
antilinear in the first entry. On one-forms use
$$
          B=d d_\omega^*+d_\omega^*d
              =\nabla_\omega^*\nabla+\operatorname{Ric}
                                             +\nabla^2 S .
 \tag{6}
$$
In the Hodge formula the last two terms act on fibre
indices. The second equality is the weighted Bochner
identity, obtained from the ordinary one by adding the Lie
derivative along $\nabla S$ to the Laplacian. This adds
$\nabla_{\nabla S}$ to the connection Laplacian and the
Hessian to its zeroth-order part. We need $B\ge0$ and
$B d=d A$, which follow from $d^2=0$. One may first
work on smooth functions and then use the compact elliptic
spectral resolution. The corresponding covariance formula
is the [Helffer–Sjöstrand method](https://arxiv.org/abs/1703.10011).
Below we never invert $B$ at zero.

Assign to each link a time label $t_e$ on a periodic grid
in lattice units. Let the off-diagonal blocks of the Hessian
satisfy
$$
    (\nabla^2 S)_{ef}=0\quad\text{if }{\rm dist}(t_e,t_f)>1,
    \qquad
    \sup_e\sum_{f:\,t_f\ne t_e}
                    \|(\nabla^2 S)_{ef}\|_\infty\le J .
 \tag{7}
$$
Use any positive upper bound $J$. The distance in (7) is
periodic. The norm is the supremum of the block operator
norm on the configuration space. The product connection
and Ricci term act diagonally in the link label.

Fix $\lambda>0$ and define
$$
    \alpha=\operatorname{arcosh}(1+\lambda/(2J)),\qquad
    s_\lambda(F)=\|\mathbf1_{(0,\lambda)}(A)F\|_2,\qquad
    \sigma_F^2=\operatorname{Var}F .
$$
Here $s_\lambda$ measures slow **configuration-space**
modes. It is not a projection onto physical energy.

**Theorem 1.** If square-integrable functions $F,G$ depend
on sets of links at temporal distance $r$ from one another,
then
$$
   \boxed{\quad
     |\operatorname{Cov}(F,G)|\le
           4 e^{-\alpha r/2}\sigma_F\sigma_G
                              +s_\lambda(F)s_\lambda(G) .
        \quad}
 \tag{8}
$$
No uniform gap in the one-form Laplacian is assumed.
The estimate uses the variances of the observables and
has no factor counting links in their supports.

### A shifted inverse controls propagation

Take $F,G$ smooth at first. Write $M=B+\lambda$ and choose
a positive diagonal weight $W$ on link indices equal to
one on the support of $G$ and $e^{\alpha r}$ on that of
$F$. For instance use the exponential of $\alpha$ times
the distance from the support of $G$, capped at $r$.
This operator on one-forms is constant in field space.
It commutes with the connection part of (6) even on the
curved factors. In the Hermitian part of $WMW^{-1}$ the
change in each off-diagonal block is multiplication by
$\cosh(\log W_e-\log W_f)-1$. By the row and column
bounds of (7) its operator norm as a perturbation is at most
$J(\cosh\alpha-1)=\lambda/2$. Consequently
$$
     \operatorname{Re}(W M W^{-1})\ge M-\lambda/2\ge M/2 .
$$
In particular
$$
        \|M^{1/2}(W M W^{-1})^{-1}M^{1/2}\|\le2 .
 \tag{9}
$$
To verify this, solve the conjugated equation with right
side $M^{1/2}f$ for smooth $f$, pair with the solution
and use the form inequality. Extend the bound by density.
All weights and their inverses are bounded on each finite
grid. They preserve the operator domain.

For integers $j\ge0$ introduce the matrix elements
$$
       a_j=\langle dF,\lambda^j M^{-j-1}dG\rangle .
$$
Insert $W$ across the supports. Apply (9) to each of
the $j+1$ inverses, with $j$ middle factors
$\lambda M^{-1}$ of norm at most one. Since
$$
        \|M^{-1/2}dF\|^2
             =\langle F,A(A+\lambda)^{-1}F\rangle
             \le\sigma_F^2 ,
$$
we have
$$
                   |a_j|\le 2^{j+1}e^{-\alpha r}
                                          \sigma_F\sigma_G .
 \tag{10}
$$
The identities used here are also valid when the weight
takes gradients outside the exact one-forms. Positivity
of the full $B$ is essential. Coercivity on that full
space is unnecessary.

### A scalar estimate controls the remainder

Put $F_0=F-\omega F$, $G_0=G-\omega G$.
On a scalar eigenfunction of $A$ of eigenvalue $u>0$,
the $j$th multiplier represented by $a_j$ is
$u\lambda^j/(u+\lambda)^{j+1}$. Hence with an empty sum
allowed,
$$
  \operatorname{Cov}(F,G)=\sum_{j=0}^{k-1}a_j
       +\langle F_0,[\lambda(A+\lambda)^{-1}]^kG_0\rangle .
 \tag{11}
$$
On $u\ge\lambda$ the last multiplier is at most $2^{-k}$.
On $0<u<\lambda$ use Cauchy–Schwarz. Choosing
$k=\lfloor\alpha r/(2\log2)\rfloor$ makes each of
$2^{k+1}e^{-\alpha r}$ and $2^{-k}$ at most
$2e^{-\alpha r/2}$. This proves (8). Approximation in
$L^2$ by smooth functions on the same link sets completes
the argument. No differentiability of a bounded limiting
cylinder representative is required. $\square$

The two estimates can also be used with the exact last
term of (11). For example a slow eigenfunction invariant
under translation of the time grid is orthogonal to the
difference between any observable and its translate.
Its eigenvalue can approach zero arbitrarily fast without
entering the last term for these differences.

## 4. Specialization to the pure Wilson law

On a periodic four-dimensional lattice of spacing $a$
with sufficiently many sites in each direction take
$$
       S(U)=\beta\sum_{p}
          (1-N^{-1}\operatorname{Re}\operatorname{tr}U_p),
            \qquad d\omega=Z^{-1}e^{-S}\prod_e dU_e .
 \tag{12}
$$
The independent links have the positive coordinate
orientations. Use $SU(N)$, $N\ge2$, and the bi-invariant
metric $-\operatorname{tr}(XY)$ on anti-Hermitian tangent
coordinates. Label each link by the time of its initial
site. Two independent links in the same plaquette differ
in time by at most one. A mixed derivative of a single
plaquette cost has norm at most $\beta/N$. Indeed the
two tangent matrices are separated by unitary matrices
inside a trace, so Hilbert–Schmidt Cauchy–Schwarz applies.
Inverse link orientations merely change the location and
sign of the generator.

For a temporal link there are six time-space plaquettes,
each with only the upper spatial link at a different
label. A spatial link has two such plaquettes, contributing
one and three different-label neighbours. Spatial plaquettes
do not contribute. Thus
$$
                              J=6\beta/N
 \tag{13}
$$
works in (7). For other fixed compact matrix groups one
can replace $1/N$ by the supremum of the normalized
two-link derivative in the chosen metric, keeping the
representation and the action convention fixed. Only
this estimate on mixed derivatives will be used at
weak bare coupling.

Let $\mathcal I$ be the space of gauge-invariant scalar
functions in $L^2(\omega)$. Let $\Pi_{\rm stat}$ be
averaging over all discrete Euclidean time translations
of the configuration. These translations are shifts of
the spacetime torus. They are distinct from the evolution
generated by $A$. Gauge invariance and translations
reduce $A$ by isometry and invariance of $S$. We propose
the following sufficient estimate on the admitted fine
tori, with a constant $c>0$ in physical inverse length
squared.
$$
   \int\sum_e |\nabla_e f|^2\,d\omega
      \ \ge\ c\beta a^2\int |f|^2\,d\omega
       \qquad(f\in\mathcal I,\ \Pi_{\rm stat}f=0).
 \tag{14}
$$
It suffices to test smooth functions in this subspace.
Haar averaging and time averaging preserve smoothness
and commute with form approximation. This inequality
allows all gauge modes outside $\mathcal I$ and all
time-stationary modes inside $\mathcal I$ to behave
independently of the bound.

For a gauge-invariant time difference
$F=P-\tau_u P$ with $u$ an allowed grid shift, (14)
makes $s_\lambda(F)=0$ for $\lambda=c\beta a^2$.
The same is true of reflected and translated copies.
The physical rate in (8) tends to
$$
    \frac{1}{2a}\operatorname{arcosh}(1+c N a^2/12)
                       \longrightarrow \gamma=\frac12\sqrt{cN/6}.
 \tag{15}
$$
In particular the bare coefficient cancels in this
conversion. A bound only at a fixed bare coupling away
from the chosen continuum history cannot be substituted
for (14).

### A check at strong coupling

Here is a deliberately conservative example of (14).
With the chosen metric the Ricci curvature on each $SU(N)$
factor is $N/2$ times the metric, from minus one fourth
of the Killing form. A second derivative twice along a
single link is bounded by $\beta/N$ times the squared
tangent norm by the geodesic exponential and the trace
norm of the squared generator. Every link lies in six
plaquettes with four entries each including the diagonal.
Thus the full Hessian is bounded below by
$-24\beta/N$. Equation (6) on gradients gives the
scalar gap bound
$$
                            N/2-24\beta/N
$$
when positive, by applying it to nonconstant scalar
eigenfunctions. This verifies a volume-independent
relaxation bound for $\beta<N^2/48$. No optimal
strong-coupling range is claimed. The pointwise estimate
loses its sign as the Wilson history goes to weak bare
coupling. At that end (14) remains a dynamical question.


## 5. From bounded Wilson observables to the reconstructed spectrum

We give the passage in detail. It prevents two possible
mistakes. Replacing a physical word by a fixed bounded
approximation incurs an additive error, which can eventually
dominate a decaying signal. And the time circle at fixed
physical period gives a thermal trace, even if a different
infinite-time cylinder at that spacing has a gap. We keep
the periodic Wilson law throughout.

### The data used from the construction

Use the following properties on the same history.

* The physical observables have real reference labels up to
  complex linear combination, with separated correlations
  on successively finer allowed grids. In each vacuum
  character the positive-time word vectors span densely
  after taking the closure, and forward translations are
  $e^{-tH}$. The unselected correlations are the averages
  of the character correlations. The latter are continuous
  functions of the character on separated configurations,
  with a full-support averaging measure.
* For every separated grid monomial $F$ of these labels,
  take a sufficiently fine fixed grid, include the reflected
  labels, and add a fixed forward time padding to separate
  it from the reflected slab. There are bounded gauge-invariant
  approximations $P_{k,a,R}$ at each sufficiently large
  fixed level $k$. Their suprema are bounded by $C_{F,k}$
  uniformly on the ordered cutoff and period tails, and
  their support radii at each insertion shrink as $k$
  increases. They respect grid translations and reflection.
  For each fixed nonnegative integer $n$ we use the
  approximation
$$
 \begin{split}
 b_{k,n}^{a,R}
       &=\omega_{a,R}\big((\Theta P_{k,a,R})\,\tau_{nu}P_{k,a,R}\big),\\
 \limsup_R\limsup_a |b_{k,n}^{a,R}-b_n|
       &\le C_F\eta_k,\qquad \eta_k\to0 .
 \end{split}
 \tag{16}
$$
Here $\Theta$ is the antilinear time reflection appropriate
to the labels, $u>0$ is a common physical grid shift with
$u/2$ also allowed, and $b_n$ is the unselected continuum
pairing of the padded literal word. Each delay is taken
on tori large enough for both slabs, with no wraparound
of their individual supports. The limits are the cutoff
limit at fixed physical period first and then the admitted
period subsequence. This convention applies to all
double upper limits below.

The first input uses the reconstruction and vacuum selection
in [Sections 35, 44 and 46](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=389).
Strict time order can be obtained by approximation of
distinct insertions with time ties, by continuity of
the doubled Gram kernel. Then approximate positions by
successively finer grids. The second input is the
bounded grid construction of
[Lemma 33.1, pp. 336–340](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=336).
For a reflected left word and a forward right word use
its final cell-by-cell replacement argument, including
both sets of labels. Put the insertions in distinct
centred grid cells. Each term in the telescoping difference
has one replacement with vanishing cell seminorm and fixed
bounds on the other factors, by (23.10), Lemma 23.2 and
the pullback estimate on p. 340. This gives (16).
The estimate only has to vanish for each fixed $n$ in
the first argument below.

The use of bounded pullbacks, reflection Gram matrices
and time differences follows the [test on bounded coarse
cylinders and the two boundary slices](https://github.com/arivero/navstokgap/blob/3bc80139cb14d0134f68a5f6b8b2da4c12fcbb2e/notes/mass-gap-obligations-lattice.md#time-increments-conditioned-on-the-two-site-seams).
Our proposed input is instead the scalar estimate (14)
or the following more restricted condition on the **fine**
configuration-space generator.

### The sufficient low-weight estimate

**Theorem 2.** Under the data just specified, take
$\lambda_a=c\beta a^2$ with one $c>0$ for the whole
family. For each monomial and every sufficiently large
fixed $k$ put $P_k=P_{k,a,R}$ and $D_k=P_k-\tau_u P_k$.
It suffices that
$$
                 \limsup_R\limsup_a
                  \|\mathbf1_{(0,\lambda_a)}(A)D_k\|_2^2=0 .
 \tag{17}
$$
Then the physical gap in every selected vacuum character
is at least $\gamma$ in (15). In particular (14) implies
this conclusion. The latter implication also holds when
(14) is known only on the indicated ordered tails.

*Proof.* The time difference has mean zero on every
torus. Its reflected correlation at delay $n u$ equals
$$
        e_{k,n}^{a,R}=b_{k,n}^{a,R}-2b_{k,n+1}^{a,R}
                                              +b_{k,n+2}^{a,R}.
$$
The two cross terms are equal by reflection and translation.
Apply (8) to the translated and reflected time differences.
The slow projections have identical norms since the Wilson
law and $A$ are invariant under these symmetries.
For fixed $n$ and sufficiently large tori the support
distance in lattice steps is at least $(nu-d_F)/a-O(1)$
for a fixed padding allowance $d_F$ independent of large
$k$. Thus (15) and (17) imply
$$
              \limsup_R\limsup_a |e_{k,n}^{a,R}|
                          \le C'_{F,k}\,e^{-\gamma nu}.
 \tag{18}
$$
For small delays enlarge the constant. It is finite at
each fixed $k$.

For that $k$ extract simultaneous bounded accumulation
values $b_{k,n}$ at all integer delays, by diagonal
subsequences in the prescribed order. Reflection positivity
implies positivity of the finite matrices
$(b_{k,i+j})_{i,j=0}^m$ and $(b_{k,i+j+1})_{i,j=0}^m$
for all $m$. Use the translated half-slab insertions and
then shift both halves forward by $u/2$ for the second
test. They fit on every sufficiently large torus at
fixed matrix size. One may use the site reflection at
time zero, with all supports strictly away from both
fixed slices. The reflected pairing is the Gram matrix
of conditional means on those slices, by factorization
of the Wilson action into the two halves.

It follows that $b_{k,n}=\int_0^1 x^n\,d\mu_k(x)$ for a
finite positive measure. For a direct argument put the
first matrix form on polynomials. Multiplication by $x$
is symmetric, positive by the second matrix, and preserves
null vectors by Cauchy–Schwarz. Iterating
$\|x^j p\|^2\le\|p\|\,\|x^{2j}p\|$ and using boundedness
of $\|x^j p\|$ at fixed $p$ shows $\|x p\|\le\|p\|$.
The spectral measure of the constant polynomial gives
the representation.

Now $e_{k,n}=\int x^n(1-x)^2\,d\mu_k$. Write
$q=e^{-\gamma u}$. Bound (18) excludes all mass of
$(1-x)^2d\mu_k$ on $(q,1]$. A positive weight above
$q$ would eventually outrun any fixed multiple of $q^n$.
Therefore the finite-delay inequality
$$
                  0\le e_{k,n+1}\le q e_{k,n}
 \tag{19}
$$
holds for every $n$. The constant $C'_{F,k}$ has
disappeared. Only now let $k\to\infty$ at fixed $n$
using (16). This gives (19) for the corresponding
second differences of the original $b_n$.

Finally in each phase let $x=e^{-uH}$ in the functional
calculus. The second differences of $b_n$ are the
phase averages of the positive moments with factor
$(1-x)^2$ of the word vectors. Equation (19) shows
the averaged spectral measure has no support on $(q,1)$.
For a nonnegative continuous function supported in that
interval the corresponding integral is nonnegative and
continuous in the phase, by polynomial approximation and
continuity of finite Gram readings on the compact character
space. Its average is zero. Full support then gives zero
in every phase. This removes every energy in $(0,\gamma)$
seen by the padded word. The padding multiplies a spectral
measure by $e^{-2dE}>0$ for finite $E$, so it can be
removed. Closure on the total word family gives the full
gap in the reconstructed field space. $\square$

The proof requires the same constant $c$ for all these
word vectors. The approximations need neither a common
supremum bound as $k$ increases, nor a uniform ordinary
variance of the literal cutoff fields at coincident points.
The time filter is nonzero at every finite positive
physical energy. Losing weight at arbitrarily small
energies by that filter is compatible with the proof,
which excludes an **open** interval by support.

### A version with nonzero errors

If (17) at fixed $k$ is too strong, write $\epsilon_{F,k}$
for its left side and retain the uniform-in-separation
error in (16) for separated clusters. For $n$ large,
the literal second difference then obeys
$$
      0\le e_n\le K_F C_{F,k}^2 e^{-\gamma nu}
                                +\epsilon_{F,k}+4 C_F\eta_k .
 \tag{20}
$$
Here $K_F$ includes only the physical support allowance
and the numerical constant in (8). Suppose some $\rho>0$
common to the monomials admits unbounded integers $n_r$
with levels $k_r$ such that the right side is at most
$A_F e^{-\rho n_r u}$. Then the physical gap is at
least $\rho$. This follows directly by positive spectral
support on the subsequence. In particular with
$e_k=\epsilon_{F,k}+4 C_F\eta_k\to0$ and
$C_{F,k}^2\le A_F e_k^{-p}$ for a fixed $p\ge0$, one
can take $\rho=\gamma/(p+1)$ by choosing $n$ near
$(p+1)\log(1/e_k)/(\gamma u)$ for nonzero $e_k$.
The zero-error case follows by taking $n$ sufficiently
large. Mere convergence of the two errors with no control
of the prefactor does not by itself give this last rate.


## 6. An alternative using only conditional distributions of time slices

A different route avoids the eigenvalues of any infinitesimal
simulation generator. It asks how well the fields on one
set of Euclidean time slices can be predicted from those
on interlaced slices. It uses only conditional expectation
under the Wilson probability measure.

Take a physical step $h>0$ with $h/a$ integral and
$R=2Mh$ on the periodic rows being considered. Assume
an admitted sequence with this divisibility and with
$u=2h$ allowed for the grid words in (16). Equivalently one
can use commensurate rows tending to this step with the
corresponding matching. We state the exact fixed-step version.
Let $P$ denote conditional expectation onto the spatial
links on **all** the slices $2jh$ and $Q$ the corresponding
projection onto the slices $(2j+1)h$. These are orthogonal
projections in the finite configuration probability space.
Both preserve gauge invariance and commute with the shift
$\tau_{2h}$, because the two sets of variables are stable
under gauge transformations and under this shift. Let
$\mathcal D$ be the invariant-observable subspace orthogonal
to the fixed space of $\tau_{2h}$.

The Wilson action supplies a useful exact fact. Given the
spatial links on the $P$ slices, the open slabs between
successive such slices are independent. Every plaquette
either lies in a fixed slice or involves the interior of
a single slab. Haar measure on all remaining links factors.
The same is true for $Q$. This is the site reflection
factorization of [Section 23.2 of the November manuscript](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=260)
used on several slices. Internal temporal links, including
those incident to the endpoints, remain in their slab.
No gauge fixing or lower probability bound on a specified
boundary configuration is required.

**Theorem 3.** Suppose for one $h$ there is $0<q<1$
uniform in the cutoff and growing periods such that
$$
     \|Qf\|_2\le q\|f\|_2
                \quad (f=Pf,\ f\in\mathcal D).
 \tag{21}
$$
Under the same continuum matching assumptions as in
Section 5, the physical gap on the corresponding history
satisfies
$$
                \boxed{\quad \Delta\ge h^{-1}
                            \operatorname{arcosh}(1/q) .\quad}
 \tag{22}
$$
In (21) the best prediction of $f$ from the odd slices
loses at least $1-q^2$ of its variance, by orthogonal
projection. The estimate has to include nonlinear functions
of many even slices.

*Proof.* First let $F,G$ be gauge-invariant time
differences with shift $2h$, in slabs of temporal distance
$r>4h$. Then
$\langle F,G\rangle=\langle PF,PG\rangle$ by conditional
independence. Each projected support extends at most $2h$
past the original one on either side. Both projected
functions belong to $\mathcal D$.
Write $f=PF,g=PG$ and $S=PQP$ on the range of $P$.
It is positive and self-adjoint. By (21) its restriction
to $\mathcal D$ has spectrum in $[0,q^2]$.

Whenever two functions of the even slices use disjoint
slice sets, conditioning on the odd slices gives
$$
             \langle f,g\rangle=\langle Qf,Qg\rangle
                                     =\langle f,Sg\rangle .
$$
Each open slab between odd slices contains only one even
slice, which proves the first equality. The support of
$Sg$ has spread by at most $2h$ on the even grid. Thus
for $k$ with $2h(k-1)<r-4h$,
$$
              \langle f,g\rangle=\langle f,S^j g\rangle
                                 \qquad(0\le j\le k).
 \tag{23}
$$
The argument uses the periodic distance, with the
prescribed separation on both sides. Linear combination
allows any polynomial $p$ of degree at most $k$ with
$p(1)=1$ in place of $S^j$. Use the Chebyshev polynomial
of the first kind,
$$
       p(x)=\frac{T_k(2x/q^2-1)}{T_k(2/q^2-1)} .
$$
Its absolute value on $[0,q^2]$ is bounded by
$$
        \frac{1}{\cosh(2k\,\operatorname{arcosh}(1/q))}
               \le 2 e^{-2k\,\operatorname{arcosh}(1/q)} .
$$
This follows from $2/q^2-1=\cosh(2\operatorname{arcosh}(1/q))$.
Take $k=\lfloor(r-4h)/(2h)\rfloor$. Contraction of
conditional expectation proves exponential decay of the
covariance with rate (22), up to a constant depending on
$q$ and the fixed supports. Apply this to reflected copies
of $D_k$ in Section 5 with shift $u=2h$ and use the same
positive moment argument (18)–(19). Here the polynomial
degree and the approximation level in Section 5 are
independent indices. $\square$

The result survives an important relaxation. In (23)
the displayed polynomial has magnitude at most one on
the entire interval $[0,1]$. Thus an extra term
$$
       \|\mathbf1_{(q^2,1]}(S) f\|_2\,
       \|\mathbf1_{(q^2,1]}(S) g\|_2
 \tag{24}
$$
suffices if the contraction estimate fails on other
observables. It is enough for these contributions on
the specific projected time differences to vanish in the
ordered limits at every sufficiently large fixed
approximation level. Translations by $2h$ and reflection
about an even slice preserve this projection. A version
with an error budget follows from (20).

### A positive benchmark with the exact mass

Consider a stationary real Gaussian field whose covariance
sampled every $h$ units is $\rho^{|i-j|}$,
$\rho=e^{-mh}\in(0,1)$, or its periodic Gaussian
chain defined by the nearest-neighbour precision. Up to
a positive common factor the precision matrix has diagonal
$2\cosh(mh)$ and nearest-neighbour terms $-1$.
On a ring of $2M$ sites, Fourier transformation by pairs
of sites gives a two-by-two matrix with diagonal
$2\cosh(mh)$ and off-diagonal $-(1+e^{i\theta})$
and its conjugate. Inverting it shows that the normalized
even-to-odd correlations of the Fourier modes are
$$
                   \frac{|\cos(\theta/2)|}{\cosh(mh)},
                       \qquad \theta=2\pi j/M .
$$
For jointly Gaussian variables the norm on centred functions
is the largest linear correlation. To see it, whiten both
blocks and diagonalize their cross covariance by a singular
value decomposition. Conditional expectation on the Hermite
polynomials then multiplies by products of the singular
values, by the Gaussian exponential identity. Every
nonconstant product is bounded by the largest single
factor. Thus (21) holds with $q=1/\cosh(mh)$, and
nonstationary modes approach it as $M$ grows.
Equation (22) returns $m$ exactly. The same calculation
for each spatial mode of a free field gives the smallest
energy at zero spatial momentum. This benchmark also
explains the use of (23) instead of ordinary iteration,
which by itself gives only $-\log(q)/h$.

### Why the bound is sufficient and can be too strong

A transfer gap controls propagation along a stationary
chain. Inferring a missing slice from **two** neighbours
can use additional information. The following finite
chains distinguish these properties even with a strictly
positive symmetric transfer and a uniform energy gap.

Take a prime $p$ and the $n=p^2+p+1$ one-dimensional
subspaces of $\mathbb F_p^3$. Let $B_{ij}=1$ if representative
vectors have zero dot product and zero otherwise. This
symmetric matrix allows diagonal entries. It has row sum
$p+1$ and
$$
                  B^2=p I+\mathbf1\mathbf1^T .
$$
Two distinct projective points have a unique common
orthogonal point. Define the stochastic matrix
$$
      K=(1-p^{-1})\,\frac{B+2\sqrt p\,I}{p+1+2\sqrt p}
                    +p^{-1}\frac{\mathbf1\mathbf1^T}{n} .
 \tag{25}
$$
It is strictly positive in every entry and has positive
eigenvalues. Its nonconstant eigenvalues are at most
$3\sqrt p/(p+1+2\sqrt p)$, which tends to zero.
Use the stationary chain with uniform one-site law.
With probability $1-O(p^{-1/2})$ the two steps adjoining
a given site both use the $B/(p+1)$ part of the mixture
and their outer points are distinct. Indeed the return
probability of that part in two steps is $1/(p+1)$.
On this event the middle point is recovered exactly from
its neighbours by the common orthogonal point rule.

Choose a bounded real one-site function $f$ of mean zero
and variance bounded below uniformly, for instance the
centred indicator of half the points rounded down.
The difference $f(X_0)-f(X_2)$ has variance bounded below
for large $p$ by the two-step eigenvalue bound. Predict
both sites from the intervening odd grid by the preceding
rule, assigning an arbitrary point on ties. The squared
error is $O(p^{-1/2})$. Conditional expectation has no
larger error. This difference is orthogonal to the
stationary subspace of the two-step shift. All the
fixed-window readings just used can also be approximated
on sufficiently large even rings with density proportional
to the product of the entries of $K$, since the normalized
powers converge to the uniform projection at fixed $p$.
The resulting prediction norm approaches one. Tensoring
with an independent symmetric two-state chain having
eigenvalues $1,e^{-mh}$ fixes the transfer gap to $m$
for all large $p$ while preserving the example.

This example is a check on the logical direction of (21).
It motivates the restricted test (24). It does not show
that a similar loss occurs on the Wilson history.


## 7. An exact alternating-time criterion in the vacuum

There is a useful distinction between the last sufficient
condition and an exact version in the reconstructed Hilbert
space. In that space one only needs **linear sums over
the slice labels**. The states placed at the labels can
themselves be arbitrary field histories. No Gaussian
assumption is needed.

Let $T=e^{-hH}$ on the excited space and let $v_i$ range
over a dense linear set of prepared states. For finite
lists indexed by integer times use the Gram form
$$
          \mathcal K(v,w)=
               \sum_{i,j}\langle v_i,T^{|i-j|}w_j\rangle .
 \tag{26}
$$
This is positive. For a spectral value $x$ of $T$, the
scalar kernel $x^{|i-j|}$ is positive by the Poisson
kernel on the circle, or by continuity at $x=1$.
Define $q_{\rm lin}$ to be the supremum of
$$
     \frac{|\mathcal K(v,w)|}
            {\sqrt{\mathcal K(v,v)\mathcal K(w,w)}}
$$
over lists with positive denominator, $v$ supported on
even labels and $w$ on odd labels.

**Proposition 4.** On a nonzero excited space the exact
relation is
$$
                  q_{\rm lin}=\operatorname{sech}(h\Delta).
 \tag{27}
$$

*Proof.* For fixed $0\le x<1$ the Fourier sums on the
two grids are
$$
 \begin{split}
       \sum_j x^{2|j|}e^{ij\theta}
           &=\frac{1-x^4}{1-2x^2\cos\theta+x^4},\\
       \sum_j x^{|2j+1|}e^{ij\theta}
           &=\frac{x(1-x^2)(1+e^{-i\theta})}
                          {1-2x^2\cos\theta+x^4}.
 \end{split}
$$
The modulus of the second divided by the first is at
most $2x/(1+x^2)$, attained at zero frequency. Applying
Cauchy–Schwarz in frequency and the spectral representation
proves the upper bound with $x_*=\|T\|=e^{-h\Delta}$,
by monotonicity on $[0,1]$. At $x_*=1$ the upper
bound is just one.

Conversely, for a single spectral value $x_*$ put the same
unit input on each of $n$ successive even labels, and on
the $n$ shifted odd labels of the other list. The ratio
tends to $2x_* /(1+x_*^2)$ by summing the geometric series.
For $x_*=1$ each finite ratio for this scalar kernel
is one. For each fixed $n$, replace the scalar kernel
by a unit vector spectrally localized arbitrarily close
to $x_*$. Such intervals have nonzero projections. The
finite Gram entries are continuous polynomials in $x$.
Finally approximate that vector by the dense set, at
fixed finite list size. This proves sharpness. $\square$

The entries of (26) are reflected physical matrix elements.
They can differ from ordinary thermal products of nonlinear
functions of many slices in (21). On an infinite-time
stationary reversible transfer chain with a full single-slice
Hilbert space, (26) is exactly the covariance of linear
sums of centred one-slice functions. In a field reconstruction
arbitrary positive-time words replace those functions.
One may use $(1-T)$ applied to a total set of words to
remove the vacuum, since its range is dense off the
ground space.

An equivalent frequency test needs just one vector at a
time, with all linear combinations allowed. Take a prepared
vector $v$ before subtraction and set
$$
        e_n=\langle v,(1-T)^2 T^n v\rangle
             = b_n-2b_{n+1}+b_{n+2},\quad
        b_n=\langle v,T^n v\rangle .
$$
Here $T$ again acts also on the vacuum. These $e_n$ are
nonnegative, and the two-sided sum converges by
telescoping. The readings
$$
 \begin{split}
    U(v)&=e_0+2\sum_{n\ge1}e_n=b_0-b_2,\\
    V(v)&=e_0+2\sum_{n\ge1}(-1)^n e_n
 \end{split}
$$
have spectral kernels $1-x^2$ and $(1-x)^3/(1+x)$,
respectively. Both vanish at $x=1$.
Consequently
$$
      \boxed{\quad
       \inf_{v:\ U(v)>0}\frac{V(v)}{U(v)}
                       =\tanh^2(h\Delta/2).
            \quad}
 \tag{28}
$$
Indeed their pointwise ratio is $[(1-x)/(1+x)]^2$.
The lower bound follows on the whole space and spectral
localization gives equality. A dense linear span suffices
since both kernels are bounded and continuous. If the gap
is zero take a nonzero spectral projection strictly above
ground but arbitrarily close to it before the approximation.
The alternating sum after the $n$th term has error at most
$2e_{n+1}$ because $e_n$ decreases.
Thus finite separated readings can disprove a proposed
common bound. A positive lower bound on a finite subspace
can still decrease to zero on the full span.

## 8. A gauge calculation where the prediction estimate closes

There is a concrete Wilson case in which (21) can be proved
on a continuum trajectory and where optimizing (22)
recovers the exact mass. Space is a circle of fixed
length $L_s$ in $1+1$ dimensions. It has only the
holonomy degree of freedom after imposing Gauss's law.
This example tests the passage from a conditional law
to an energy. It has no propagating four-dimensional
gluon degrees of freedom.

### A bound from one intervening slice

Let the transfer over $h$ have a positive symmetric
kernel $K_h(x,y)$ on the single-slice space, with the
reference measure including any ground-state normalization.
The conditional law of one odd slice given its two
neighbouring even slices $x,y$ is
$$
     \mathcal P_{x,y}(dz)=
          \frac{K_h(x,z) K_h(z,y)}{K_{2h}(x,y)}\,d\sigma(z).
 \tag{29}
$$
This is also the law obtained by integrating the finer
slabs of a Wilson transfer. A change of reference measure
by a ground-state transform leaves (29) unchanged.

Suppose changing **one** boundary at fixed other boundary
changes (29) in total variation by at most $\epsilon$
uniformly. Total variation here is the supremum of the
probability difference on events. If $2\epsilon<1$,
then (21) holds with $q=2\epsilon$ even on all centred
functions of the even slices. Indeed for a bounded function
let $\operatorname{osc}_j f$ be the supremum of its change
on altering only slice $j$. Under conditional expectation
one boundary affects at most two neighbouring predictions.
Using conditional independence and telescoping these two
changes gives
$$
      \sum_{j\ {\rm odd}}\operatorname{osc}_j(Q f)
           \le 2\epsilon
                      \sum_{j\ {\rm even}}\operatorname{osc}_j f
                 \qquad(f=Pf).
$$
The same inequality applies going back. Thus for centred
$f$ the norm of $(PQP)^n f$ is at most
$(2\epsilon)^{2n}\sum_j\operatorname{osc}_j f$.
Use the spectral theorem at fixed ring size and density
of bounded functions, then $\|QP\|^2=\|PQP\|$ on this
centred subspace. This proves the assertion. Rings with
at least two distinct boundary slices of each parity suffice.

A convenient sufficient condition is
$1-\epsilon\le K_h\le1+\epsilon$ after normalization.
To verify the variation bound put
$r=K_h(x',z)/K_h(x,z)$ under $\mathcal P_{x,y}$.
It lies in $[1/b,b]$, $b=(1+\epsilon)/(1-\epsilon)$.
The total variation is
$\mathbb E[(r-\bar r)_+]/\bar r$. Bounding the positive
part by the chord on this interval and maximizing over
$\bar r$ gives $(b-1)/(b+1)=\epsilon$.

### The two-dimensional Wilson circle

Take $SU(2)$ and $\beta=4/(g^2a^2)$ in (12), now on
a square lattice in two spacetime dimensions. In the
angle variable $\theta$ for the slice holonomy the
probability measure is
$(2/\pi)\sin^2\theta\,d\theta$, $0\le\theta\le\pi$.
The characters $\chi_n(\theta)=\sin(n\theta)/\sin\theta$,
$n\ge1$, are an orthonormal basis. Indeed gauge
transformations set all links along a tree in the
spatial circle to one. The remaining link is determined
up to conjugation.

For a strip of physical time $h$, normalized by the
constant-state eigenvalue, the kernel is
$$
 K_{a,h}(x,y)=\sum_{n\ge1}
       \left(\frac{I_n(\beta)}{I_1(\beta)}\right)^{h L_s/a^2}
                       \chi_n(x)\chi_n(y).
 \tag{30}
$$
Here $I_n$ is a modified Bessel function. For a direct
derivation the one-plaquette weight is
$e^{\beta\cos\theta}$. Integration against $\chi_n$
gives $I_{n-1}-I_{n+1}=2n I_n/\beta$.
Convolution divides the coefficient by $n$ by matrix
element orthogonality. Glue plaquettes, integrating
each shared link against Haar and then the strip's
two side edges to close the spatial circle. The identity
$\int\chi_n(AU)\chi_m(U^{-1}B)dU
=\delta_{nm}\chi_n(AB)/n$ keeps one representation
throughout. Conjugation averaging the closing edge
changes the final character to a product of the boundary
characters divided by $n$. The factor for each plaquette,
relative to the trivial representation, is exactly the
ratio in (30). For the character method see e.g.
[Fukuma and collaborators, Section 2](https://academic.oup.com/ptep/article/2021/12/123B03/6415218).

At fixed $n$, Laplace expansion gives
$I_n(\beta)/I_1(\beta)=1-(n^2-1)/(2\beta)+O_n(\beta^{-2})$.
The expansion need not be uniform in $n$. Successive
ratios $I_{j+1}/I_j$ decrease with $j$ since they
start as $\beta/(2j+2)$ and solve
$r_j'=1-(2j+1)r_j/\beta-r_j^2$. Thus the $n$th ratio
in (30) is bounded by the first nonconstant one to
power $n-1$. Along the limit the latter after the strip
power is bounded by a fixed number below one, and
$|\chi_n|\le n$. Dominated convergence gives the
kernel limit and
$$
   \sup_{x,y}|K_{a,h}(x,y)-1|
     \le\epsilon_a(h)\ \longrightarrow\
       \epsilon(h)=\sum_{n\ge2} n^2
                      e^{-g^2 L_s h(n^2-1)/8},
 \tag{31}
$$
where $\epsilon_a$ is the corresponding sum of the
finite-spacing multipliers times $n^2$.

At any fixed $h$ large enough for $2\epsilon(h)<1$,
the prediction bound is uniform for all fine cutoffs
and arbitrary large time periods divisible by $2h$.
The resulting lower bound from (22) tends as $h\to\infty$
to $3g^2 L_s/8$, since the leading term of (31) is
$4e^{-3g^2L_s h/8}$. This is precisely the energy of
$\chi_2$, which supplies the upper bound. In this fixed
spatial volume the continuum transfer follows directly
from the multipliers, and the long periodic time limit
selects the constant vacuum by the summable tail.
All gauge-invariant slice functions are covered.

For a four-dimensional system a pointwise kernel ratio
on the entire spatial slice can be far too expensive.
Even the product of independent copies of a positive
kernel with maximum above one can have an exponentially
large maximum in the number of copies. But the norm of
conditional expectation on the centred subspace of
independent copies is the **largest** of the individual
centred norms, by decomposing each copy into constants
and their orthogonal complement. Thus failure of this
particular sufficient test for (21) need not invalidate
the prediction route.


## 9. What would move the Yang–Mills question?

For a specified vacuum, either (3), (27) or (28) would
answer the gap question exactly. For a possible proof
using Wilson probability, (14) is a sufficient inequality
on functions of links. One may weaken it to (17) on the
matched increments. In terms of the stationary stochastic
evolution, for $\tau>0$ the quantity
$$
       \langle D_k,\exp[-\tau A/(\beta a^2)] D_k\rangle
$$
is positive and measurable by a two-sample stationary
correlation at stochastic lag $\tau/(\beta a^2)$.
A bound by $C_k e^{-c_0\tau}$ in the ordered upper limits
for all large $\tau$, with common $c_0>0$, would imply
(17) at every $c<c_0$. Multiply by $e^{c\tau}$, use
spectral positivity and then send $\tau$ to infinity.
An algorithm using a different generator would need a
comparison of its rates to this one. A finite series of
relaxation measurements is a check on the choice of
observables and scales.

There is a complementary way to identify a specific failure
of the proposed input. Take a unit-norm gauge-invariant
trial function $f$ of vanishing shift average. The spectral
projection of $f$ on $[\lambda_a,\infty)$ has norm at
most $\sqrt{\langle f,Af\rangle/\lambda_a}$. Thus
$$
  s_{\lambda_a}(D_k)\ge
     |\langle f,D_k\rangle|
          -\sigma_{D_k}\sqrt{\langle f,Af\rangle/\lambda_a}.
$$
The two right-hand measurements use an overlap and the
ordinary link-gradient integral in (14). A strictly
positive lower bound surviving the ordered limits for
arbitrarily large fixed levels would disprove (17) for
that choice of $c$ and family. It would leave the
physical gap question open.

The conditional prediction tests (21) and (24) are
alternative sufficient estimates at one physical grid
spacing. They avoid the choice of a Langevin metric.
All the Wilson tests require control on a family reaching
the full physical space. A bound for the scalar stress
trace alone addresses only its spectral support. The
pointwise curvature calculation in Section 4 does not yet
give the needed estimate on the weak-coupling histories.
No pion mass, quark mass or positive probability of an
individual gauge configuration is an input to a solution
of that remaining problem.

## 10. Finite checks

The companion `checks.py` verifies the shifted inverse
identity on an inhomogeneous Gaussian ring, including
a spectral interval below the chosen shift, and the
alternating-grid identities for nine mass and spacing
pairs. It constructs the finite projective chains (25).
For $p=5,11,23$ the largest nonconstant transfer
eigenvalue is respectively $0.5125,0.4854,0.4097$,
while the fraction of variance of one centred indicator
predicted from its two neighbours increases from $0.2962$
through $0.4517$ to $0.5989$. These readings concern
one site. The asymptotic argument in Section 6 uses a
time difference to remain in $\mathcal D$.

For the gauge circle choose $g^2 L_s=8/3$ so that
the true gap is one. The table gives the continuum
sum (31), the largest centred conditional singular
value for a **six-slice** ring from character quadrature,
and the lower bound (22) based on $q=2\epsilon(h)$.

| $h$ | $\epsilon(h)$ | Six-slice norm | Lower bound |
|---:|---:|---:|---:|
| 3 | 0.202172 | 0.099328 | 0.518333 |
| 4 | 0.073472 | 0.036619 | 0.651351 |
| 6 | 0.009916 | 0.004957 | 0.768918 |
| 10 | 0.000182 | 0.000091 | 0.861371 |

The finite calculation uses seven and nine nodes per
class angle and the first 79 characters. It constructs
the joint law of the two three-slice sets from the six
kernels, whitens by the two marginals and removes the
constant vector. The measured norm uses **all** centred
functions in the quadrature space. Only the analytical
bound $2\epsilon(h)$ was used uniformly in the number of
slices. At spatial length one, $h=4$ and spacings
$1/8,1/16,1/32,1/64$, the exact first Wilson energy from
(30) decreases from $1.005221$ to $1.000081$.
This tests the normalization of a specific gauge example.
No four-dimensional Wilson measurement is inferred.
