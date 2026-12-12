---
title: "The full transfer gap from one pion correlator"
subtitle: "A standalone nearest-neighbour chiral action in arbitrary dimension"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

One pion field need not see the lowest state of a general field
theory. We prove that it does for the ferromagnetic $SU(2)$
principal chiral spin action on a finite spatial graph with an
infinite time axis. A single transverse zero-momentum two-point
function has the **full** transfer gap, including the scalar
sector, at every nonnegative external field. The argument
combines conditional sign clusters, a two-plane correlation
inequality, and cyclicity of longitudinal histories in the
rotation-invariant sector. It uses no quarks or gauge variables.

This turns a uniform regulated gap into a question about a
single tilted susceptibility and gives an equivalent sequence
of inverse-moment tests. We give a separate formulation that
can be applied directly to an autonomous continuum theory.
For reflection-positive spin limits with locally bounded
renormalized first and second moments we prove that one fixed
positive pion smear again detects the full gap. At exactly
zero source the even spectrum starts at least twice as high.
The order of taking the long-time and continuum limits matters.

## 1. Which vacuum?

A physical mass gap is measured from the vacuum at zero density.
In nuclear physics a high binding energy **per nucleon** in the
iron and nickel region compares systems with positive baryon
number. It does not minimize the total energy relative to the
vacuum. At fixed baryon number one may instead ask about a
nuclear ground state, its excitations or separation energies.
A chemical potential changes the minimization again. No baryon
density, nuclear background, photon or electron is assumed here.

We ask the vacuum question in a theory given directly in pion
variables. Use the group coordinate
$$
             U_x=\sigma_x\,1+i\sum_{a=1}^3\tau_a p_x^a,\qquad
             n_x=(\sigma_x,p_x)\in S^3 ,
$$
with Pauli matrices $\tau_a$ and normalized Haar measure.
The action on a graph gives the probability weight
$$
    \frac1Z\exp\left(\sum_{xy} J_{xy} n_x\cdot n_y
                          +\sum_x h_x\sigma_x\right),
                  \qquad J_{xy}\ge0,\quad h_x\ge0 .
 \tag{1}
$$
This is the standard two-flavour nearest-neighbour chiral action
with a real alignment term, since
$\operatorname{Re}\operatorname{tr}(U_x^\dagger U_y)/2
=n_x\cdot n_y$. The group is a **target space**. There is no
local colour action. The fourth coordinate has only a sign left
after the three $p$ coordinates are fixed. There is no
independent radial particle in the definition of (1). Composite
scalar excitations are allowed.

In fact the exact marginal on $|p_x|<1$ has density proportional
to
$$
 \prod_x \frac{d^3p_x}{r_x}\,
  \exp\left(\sum_{xy}J_{xy} p_x\cdot p_y\right)
   Z_{\rm Ising}\big(\{J_{xy}r_xr_y\},\{h_xr_x\}\big),
       \qquad r_x=\sqrt{1-|p_x|^2}.
 \tag{2}
$$
Sum $\sigma_x=\pm r_x$ to see this. The sign partition
function in general couples arbitrarily many sites. Choosing
only the northern chart everywhere would change the theory.

### The spectral statement

Take a finite connected spatial graph $\Lambda$ with positive
couplings on its edges, including the one-site case. Repeat it
in Euclidean time, with temporal links $b>0$ at every site and
time-independent nonnegative longitudinal fields. One may use
either nonzero fields at every site or zero field. We state
the symmetry classification for these two choices. Times in
this paper are lattice steps unless a physical spacing $a_t$
is displayed. Write $T$ for the one-step transfer divided by
its largest eigenvalue, $\Omega$ its normalized ground vector
and
$$
    C(t)=\left\langle \left(\sum_{x\in\Lambda}p^1_x(0)\right)
                      \left(\sum_{y\in\Lambda}p^1_y(t)\right)\right\rangle .
$$
The mean is zero by symmetry. A common constant normalization
of the sum makes no difference.

**Theorem 1.** If the top nonvacuum transfer eigenvalue is $q$,
then
$$
     \boxed{\quad q=\lim_{t\to\infty} C(t)^{1/t}
                     =\lim_{t\to\infty}\frac{C(t+1)}{C(t)},
                \qquad \Delta=-a_t^{-1}\log q .\quad}
 \tag{3}
$$
In particular no invariant scalar, higher angular momentum or
unseen sign sector lies below the pion threshold. The theorem
does not assert simplicity of the first excitation, saturation
by one state at finite time, or a gap bounded away from zero
as the lattice is refined.

For $h_x=h>0$,
[Lees and Taggi, Theorem 1.1](https://arxiv.org/abs/2006.06654)
give exponential decay of transverse correlations for classical
$O(N)$ spins on bounded-degree infinite graphs in their setting.
Our problem is whether the transverse observable suffices for
the entire transfer spectrum of (1). It is important here to
include operators invariant under all the unbroken rotations.

At **zero** field a stronger finite-graph comparison is given
in [OpenAI, *Exact mass asymptotics for the two-dimensional
O(4) lattice model*, Section 2](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/exact-mass-o4.pdf).
It bounds even covariances by the square of a largest
cross correlation. Sections 2–5 below include the broken
symmetry at positive field by a different argument. Section 8
adapts the pairing and Fourier comparisons to fields smeared
over an increasing number of sites, also in a longitudinal
field. The constants there must survive renormalization.

## 2. Two inequalities for the four-component measure

We include the correlation arguments to specify exactly which
positivity properties are used. They belong to the
[rotator inequalities of Dunlop](https://doi.org/10.1007/BF01608730)
and the [Ginibre method](https://doi.org/10.1007/BF01646537).
They do not require positivity of every correlation between
arbitrary invariant bond observables.

Write
$$
    M_x=\langle\sigma_x\rangle,\quad
    L_{xy}=\langle\sigma_x\sigma_y\rangle-M_xM_y,\qquad
    G_{xy}=\langle p^1_x p^1_y\rangle.
$$
Allow inhomogeneous $h\ge0$ on any finite graph. We need
$$
       \partial_{h_z}G_{xy}\le0,\qquad
                 0\le L_{xy}\le G_{xy}.
 \tag{4}
$$
Split each spin into two planes
$$
    (\sigma,p^3)=\sqrt u\,(\cos\alpha,\sin\alpha),\qquad
    (p^1,p^2)=\sqrt{1-u}\,(\cos\theta,\sin\theta).
$$
Haar measure gives uniform $u\in[0,1]$ and two uniform angles.
Conditioned on all $u$ the two systems are independent planar
rotators. Their couplings are $J_{xy}\sqrt{u_xu_y}$ and
$J_{xy}\sqrt{(1-u_x)(1-u_y)}$. The first has cosine fields
$h_x\sqrt{u_x}$, the second has zero field.

For a plane with nonnegative pair and cosine couplings,
expectations of $\cos(k\cdot\alpha)$ and covariances of two
such cosines are nonnegative for arbitrary integer Fourier
vectors. Expand the exponentials in characters for the first
assertion. For the second introduce an independent replica,
set the two angles to $a+b$ and $a-b$ at each site and
integrate $a,b$ with product Haar measure. This substitution
preserves the Haar integral as a surjective torus homomorphism.
The covariance numerator becomes an integral of
$2\sin(k\cdot a)\sin(l\cdot a)\sin(k\cdot b)\sin(l\cdot b)$
times the doubled Boltzmann factor. Each term in that factor's
expansion has nonnegative coefficient and is the same product
of cosines in $a$ and in $b$. Each integral is a square.

It follows that the $u$ marginal has a log-supermodular density.
Indeed in the log partition function of either plane a mixed
$u_x,u_y$ derivative contains two types of terms. Second
derivatives of the couplings between distinct variables are
nonnegative, multiplying nonnegative expectations. Products of
first derivatives are nonnegative within either plane, multiplying
nonnegative covariances. This includes the external fields.
The sign gives the lattice condition for
[FKG association](https://doi.org/10.1007/BF01651330) on the
cube by integration over rectangles, or by discretization of
the continuous density.

The conditional mean of $\sigma_z$ increases with every $u$,
whereas the conditional mean of $p_x^1p_y^1$ decreases. The
latter uses $\cos\theta_x\cos\theta_y$ in the second plane,
a positive sum of Fourier cosines. Independence and association
give $\operatorname{Cov}(\sigma_z,p_x^1p_y^1)\le0$.
Within the first plane the two conditional longitudinal means
are increasing and their conditional covariance is nonnegative.
Thus $L_{xy}\ge0$.

Finally a common infinitesimal rotation of $\sigma$ and $p^1$
gives $M_x=\sum_y h_yG_{xy}$. Differentiation gives
$$
              L_{xz}=G_{xz}+\sum_y h_y\partial_{h_z}G_{xy}
                           \le G_{xz}.
$$
This proves (4). In particular $G$ is entrywise nonnegative.
All arguments are valid at zero field by continuity.

### Longitudinal sources at arbitrary positive strengths

For two nonnegative finitely supported vectors $u,v$ let
$F_u=\exp(\sum_x u_x\sigma_x)$ and define $F_v$ similarly.
Their log correlation ratio is
$$
  \log\frac{\langle F_u F_v\rangle}
                 {\langle F_u\rangle\langle F_v\rangle}
      =\int_0^1\!\!\int_0^1
             \sum_{xy}u_x v_y L_{xy}(h+s u+t v)\,ds\,dt.
$$
Equations (4) bound the integral between zero and
$\sum u_xv_yG_{xy}(h)$. Hence
$$
  0\le\operatorname{Cov}(F_u,F_v)
       \le e^{\|u\|_1+\|v\|_1}
                   \sum_{xy}u_x v_y G_{xy}(h) .
 \tag{5}
$$
For the last step use $1-e^{-w}\le w$ multiplying
$\langle F_u F_v\rangle$. These constants do not depend on
separation. Exponentials with nonnegative coefficients generate
a uniformly dense algebra of functions of finitely many
longitudinal coordinates by Stone–Weierstrass. We will use
(5) on the exponential vectors themselves, without taking any
uniform bound on the coefficients in this approximation.
The inequalities pass to the infinite time cylinder from
finite time by ordinary limits.

## 3. All nonsinglets are controlled by one pion

The normalized transfer has the form $T=c A K A$ on
$L^2((S^3)^\Lambda)$ with
$$
 A(n)=\exp\left[\tfrac12\sum_{\langle xy\rangle\subset\Lambda}
             J_{xy}n_x\cdot n_y+\tfrac12\sum_x h_x\sigma_x\right],
 \qquad K(n,n')=\exp\left[b\sum_x n_x\cdot n'_x\right].
 \tag{6}
$$
This is compact, self-adjoint and positive. The expansion of
the exponential gives positive coefficients for every
polynomial feature of the spins. Their span is dense on the
compact spin space, so the kernel has no null space. Strict
positivity of its continuous integral kernel gives a simple
largest eigenvalue and an everywhere positive continuous
eigenfunction. Normalizing the top eigenvalue to one defines
$c$. The ground-state transfer correlations are the
infinite-time limit of periodic correlations, by compactness
and the spectral theorem. For example $K$ is Hilbert–Schmidt
and transfer powers from the second on are trace class.

The limit $q_\pi=\lim C(t)^{1/t}$ exists by the spectral
theorem and is also the increasing limit of the ratios in
(3). Every individual $G_{xy}(t)$ is bounded by $C(t)$,
using entrywise positivity. The sum field has nonzero norm
since the ground amplitude is strictly positive.
It has mean zero and $0<q_\pi<1$.

Condition now on all spin coordinates except the sign of
$p_x^1$ at every spacetime point. Those signs are a zero-field
ferromagnetic Ising model with couplings
$J_{xy}|p_x^1||p_y^1|$, including the temporal bonds. Given
the amplitudes, one can expand each bond of strength $K$ as
$$
    e^{-K}\big[1+(e^{2K}-1){\bf1}_{s_x=s_y}\big] .
$$
Thus conditional on the resulting occupied edges, signs are
independent symmetric variables on connected components.

Consider spin monomials $F,G$ on separated slabs, each odd
under the global reflection of $p^1$. For the sign average
of their product to survive, a component must connect sites
carrying odd powers on the two slabs. All other spin factors
have absolute value at most one. For each possible connecting
pair retain one factor $|p_x^1||p_y^1|$. Its expectation
times the connection indicator is exactly $G_{xy}$. Hence
$$
   |\langle F G\rangle|
          \le\sum_{x\in{\rm supp}\,F,\ y\in{\rm supp}\,G}G_{xy}.
 \tag{7}
$$
Apply this with one time slice and its reflected translate.
The vectors $F\Omega$ with such polynomials are dense in the
odd subspace, since $\Omega$ is strictly positive and even
and polynomials are dense. A spectral projection of $T$ at
values higher than $q_\pi$ on this subspace would therefore
give a monomial whose positive self-correlation violates
(7) for sufficiently large separation.

This applies to every reflected transverse axis by rotation.
The common orthogonal complement of the odd spaces is exactly
the $O(3)$-invariant space, because reflections generate the group.
These subspaces reduce $T$. Consequently **every nonsinglet**
is bounded in transfer eigenvalue by $q_\pi$. This holds also
when $h=0$ by using this subgroup of the enlarged symmetry.

## 4. Why longitudinal histories exhaust the scalar sector

Let $\mathcal K$ be the closed span of vectors obtained from
$\Omega$ by finite words in $T$ and multipliers depending
only on the $\sigma_x$. It is enough to use products of
the positive exponentials in (5) and steps of $T$. The
word closure is invariant under the generating self-adjoint
operators and hence reducing. We prove
$$
             \mathcal K=L^2((S^3)^\Lambda)^{O(3)} .
 \tag{8}
$$
There can be angular correlations between different sites
in an invariant state, so functions of the individual
longitudinal coordinates on a *single* slice would not suffice.

Write $u_x=\sigma_x$, $r_x=\sqrt{1-u_x^2}$ and
$p_x=r_x\omega_x$, $\omega_x\in S^2$. The measure disintegrates
into a strictly positive density on $(-1,1)^\Lambda$ and
product spherical measure on the angles. The projection $X$
onto $\mathcal K$ commutes with the longitudinal multipliers
and is therefore a measurable field $X(u)$ of orthogonal
projections on the angular space. This can also be seen by
taking angular matrix entries and commuting with each
longitudinal indicator.

Set $B(u)=A(u)^{-1}X(u)A(u)$ with $A$ from (6). In a finite
box $A$ and its inverse are bounded. Commutation with $T$
and self-adjointness of $X$ imply, after cancelling the
strictly positive scalar part of the transfer kernel,
$$
       B(u)K_{uv}=K_{uv}B(v)^\dagger,\qquad
       K_{uv}(\omega,\omega')=
              \exp\left[b\sum_x r_x(u)r_x(v)\,
                                   \omega_x\cdot\omega'_x\right].
 \tag{9}
$$
The equality holds for almost every pair $(u,v)$ by uniqueness
of the Hilbert–Schmidt kernel.

### The angular block label is preserved

Use the tensor product of spherical harmonics with local degrees
$\ell_x$. The angular eigenvalue of $K_{uv}$ is the product of
$$
           k_\ell(t)=\tfrac12\int_{-1}^1e^{t z}P_\ell(z)\,dz,
                 \qquad t=b\,r_x(u)r_x(v),
$$
where $P_\ell$ is a Legendre polynomial. These functions are
positive at positive $t$. Rodrigues' formula and integration by
parts give
$$
 k_\ell(t)=c_\ell t^\ell
         \left(1+\frac{t^2}{2(2\ell+3)}+O(t^4)\right),
         \qquad c_\ell>0 .
 \tag{10}
$$
For $\ell\ne j$ the ratio $k_\ell(b r s)/k_j(b r s)$ is
not the product of a function of $r$ and a function of $s$.
Indeed a factorization would force the mixed derivative of
its logarithm to vanish, contradicted by the $r^2s^2$ term.
An almost-everywhere factorization gives the same contradiction
by continuity of the cross-product identity at four positive
radii.

In (9) a nonzero matrix entry between two different lists of
degrees would factorize the ratio of their eigenvalues in
$u,v$. Positivity of the eigenvalues ensures that if one
entry is nonzero on a set of positive measure then the two
factors are nonzero almost everywhere. Fix the variables at
every site except one with different degrees and apply (10).
This excludes the entry. For equal degree lists, (9) says the
entry is constant and equal to the conjugate reverse entry.
The angular basis is countable. Thus $B(u)$ is a constant
self-adjoint $B$ commuting with every site's angular Laplacian.

### Recovering all angular invariants

Self-adjointness of $A B A^{-1}$ implies $[B,A(u)^2]=0$.
Taking the logarithm and varying $u$ gives commutation with
each edge multiplier $M_{xy}=\omega_x\cdot\omega_y$. Indeed
the nonconstant angular terms in the logarithm have coefficients
$J_{xy}r_xr_y$ which are independent monomials on an open cube.
The commutations hold for every interior $u$ by operator norm
continuity. In particular $X=B$.

For a path $x,y,z$ with distinct vertices, on the finite
harmonic span use the sphere Laplacian with nonpositive
eigenvalues to obtain
$$
       [[\Delta_y,M_{xy}],M_{yz}]
              =2(M_{xz}-M_{xy}M_{yz}).
 \tag{11}
$$
This is the product rule and projection of the two gradients
to the tangent plane at $\omega_y$. The finite harmonic span
is preserved by the coordinate multipliers and by $B$. The
right side is bounded. Iteration on a simple path gives
commutation with every pairwise dot product by connectivity.

The all-zero angular degree block is one dimensional.
Its component of $\Omega$ is positive, so $X\Omega=\Omega$
forces $B$ to be identity there. It follows that its range
contains every angular polynomial in the pairwise dot products,
with arbitrary longitudinal coefficients. The Gram matrix
separates simultaneous $O(3)$ orbits, including degenerate
configurations. Stone–Weierstrass on the compact quotient
and density of the longitudinal functions prove inclusion
of all the invariants. The reverse inclusion holds since the
starting vector and generators are invariant. This proves (8).

### Closing the gap test

A reflected self-correlation of a vacuum-subtracted longitudinal
exponential history is exactly the covariance in (5) with
two reflected sets of sources. At fixed history each term
on its right has time separation at least the intervening
number of transfer steps. Its exponential rate is controlled
by $q_\pi$. A higher transfer eigenvalue on the invariant
excited space would contradict the density in (8) by a
nonzero projection of one of these histories. Combining with
Section 3 proves (3). At $h=0$ the longitudinal direction
itself belongs to the degenerate multiplet and the same proof
applies. At a positive field it is important to use the
**inequality**, since rotation of the vacuum field into a
transverse direction is no longer a symmetry.

## 5. A direct lower bound and an equivalence with susceptibility

Now take a homogeneous positive field on a spatial torus with
translation-invariant spatial couplings. Define the zero-temperature
susceptibility per spatial site by
$$
     \chi=\sum_{t\in\mathbb Z}\sum_{x\in\Lambda}
                       G_{(0,0),(x,t)}=M/h,\qquad
     M=\langle\sigma\rangle .
 \tag{12}
$$
In a finite spatial box it is finite by compact transfer and
positivity of the ground, before any uniform estimate is made.
The rotational identity follows either from global rotations
on the cylinder or by summing the local identities below.
At $h=0$ use the correlation sum or the zero-field derivative.

**Theorem 2.** On every such cylinder,
$$
  \boxed{\quad
     a_t\Delta\ \ge\ \log(1+1/(b\chi))
               \ \ge\ \log(1+h/b),\qquad
     4b\chi\ \le\ \coth^2(a_t\Delta/2).
     \quad}                                                     \tag{13}
$$
The first and last bounds extend to zero field. In particular at
fixed $b>0$ the existence of a strictly positive lower bound in
lattice units, uniform over the spatial volumes, is equivalent
to a uniform upper bound on this **ordinary transverse
susceptibility**. A uniform positive field gives a full gap
uniform in the spatial volume. The proof uses the equality in
Theorem 1 to exclude additional slow sectors.

### Tilting the rotation identity

For this argument $i=(x,t)$ is a spacetime site, $i^+$ its
forward temporal neighbour, $0$ a fixed origin and $p=p^1$.
Use the generator $D_i p_i=\sigma_i,\ D_i\sigma_i=-p_i$
in the expectation of $p_0$, weighted by a function $w_t$
of time. Summing the integrations by parts cancels spatial
bonds, since the weights agree at their endpoints. With
$w_0=1$ the result is
$$
 h\sum_i w_t G_{0i}
   = M+b\sum_i(w_{t+1}-w_t)
       \big[\langle p_0p_i\sigma_{i^+}\rangle
               -\langle p_0p_{i^+}\sigma_i\rangle\big].
 \tag{14}
$$
Every raw coordinate monomial has nonnegative expectation,
by expanding (1) with nonnegative coefficients and integrating
powers on the sphere. The second term in brackets is therefore
nonnegative. The first is at most $M G_{0i}$ since
$\partial_{h_{i^+}}G_{0i}\le0$ by (4). Both three-point
functions are bounded by the corresponding two-point functions
times $M$. This also justifies summation for bounded $w$ on the
infinite cylinder. One may first use finitely supported weights
and pass by absolute convergence. The choice $w=1$ proves (12).

Take $w_t=\exp(\alpha\min(t,n))$ with $\alpha>0$ and $n>0$.
Then $0\le w_{t+1}-w_t\le (e^\alpha-1)w_t$.
Move the resulting multiple of the sum in (14) to the left.
By monotone convergence, whenever $b\chi(e^\alpha-1)<1$,
$$
   \sum_{i}e^{\alpha t}G_{0i}
                \le\frac{\chi}{1-b\chi(e^\alpha-1)} .
 \tag{15}
$$
Convergence forces $a_t\Delta\ge\alpha$ by (3). Taking the
supremum proves the lower bound in (13). $M\le1$ gives the
second inequality. For an inhomogeneous spatial graph with a
common $h>0$, replacing the longitudinal factors by one in
the proof still gives $a_t\Delta\ge\log(1+h/b)$, using all
origins. This route to exponential decay in the four-component
case does not import an external rate.

### One opposite-frequency test

To prove the other direction, take an even temporal circle of
length $N$ and the transfer (6) before normalization. Up to
a constant its temporal kernel is the Gaussian
$\exp(-b\|n-n'\|^2/2)$ on the ambient real vector space of
one slice. Replace $n$ by $n+d_t$ **only in the temporal
bonds**, with arbitrary fixed vectors $d_t$. The partition
function cannot increase. Here is a direct proof. Factor each
Gaussian bond using normalized translates of the same square
root Gaussian in an auxiliary $L^2$ space. With $A$ included,
the map $C_d$ from the spin slice to this auxiliary space has
kernel proportional to $e^{-b|y-n-d|^2}A(n)$. It is
Hilbert–Schmidt, $C_d=U_d C_0$ with $U_d$ unitary translation,
and the bond is $C_d^\dagger C_{d'}$.
Cyclicity and trace Hölder give
$$
 \left|\operatorname{Tr}\prod_{t=1}^N(C_{d_t}C_{d_t}^\dagger)\right|
      \le\prod_{t=1}^N\big(\operatorname{Tr}
                (C_{d_t}C_{d_t}^\dagger)^N\big)^{1/N}
      =\operatorname{Tr}(C_0 C_0^\dagger)^N .
$$
This is Gaussian domination for the required time shift.

Set $d_t=\nu(-1)^t$ on the same transverse axis at all sites.
The exponent changes by
$-4b\nu\sum_{x,t}(-1)^t p_x(t)-2b\nu^2 N|\Lambda|$.
Two derivatives at zero and the infinite-time limit give
$$
      \widehat G(\pi)=
        |\Lambda|^{-1}\sum_{t\in\mathbb Z}(-1)^t C(|t|)
                \le 1/(4b).
$$
For fixed spatial size this limit follows directly by resolving
the periodic trace. Terms with both transfer powers in the
excited space are bounded by a constant times $q^{N-2}$
for each separation, using square summability of the transfer
eigenvalues and bounded multiplication. The two vacuum terms
produce the forward and return series. The vacuum–vacuum
term vanishes.

Write $C(t)/|\Lambda|=\int_{[0,q]}s^t d\nu(s)$ for $t\ge0$.
At frequency zero a mode contributes $(1+s)/(1-s)$ and at
$\pi$ it contributes $(1-s)/(1+s)$. Their ratio is at most
$((1+q)/(1-q))^2$. The upper susceptibility bound in (13)
follows. Finally, at any fixed spatial size the top transfer
eigenvalue is isolated and simple even at zero field.
Continuity of the kernel and of the reduced resolvent at that
point passes (13) to $h=0$.

### What follows on a lattice of unbounded spatial size?

A uniform bound on the transfer eigenvalue away from one
passes to every limiting correlation state obtained from these
cylinders on the corresponding local history space. For any
fixed vacuum-subtracted vector its autocorrelation at a separation
of $t$ steps is at most $q^t$ times its squared norm. Take the
limit on each local history, using the same subtraction, and
then use density. This applies at fixed positive $h$ and $b$
in particular. Conversely an easier continuum or thermodynamic
limit can lose low levels of the approximants. The equivalence
in Theorem 2 is for **uniform control on the cylinders**.
It does not assume continuity of the spectral edge under a
change of representation.

## 6. Equivalent tests entirely in the pion variables

### Two adjacent times give a dense set

There is a direct reconstruction using (2). Take $h_x>0$ at
every site. Write a slice as $(p,s)$ where
$s_x=\operatorname{sign}(\sigma_x)$ and
$\sigma_x=s_x r_x$. Use all vectors
$$
             F(p)\,T\,G(p)\Omega
 \tag{16}
$$
where $F,G$ are polynomials of the three pion coordinates
at the sites. Their span is dense in the full slice Hilbert
space. In particular (3) genuinely tests the same gap one
would obtain from an arbitrary complete pion history.

To prove this fix an interior $p$, with every $r_x(p)>0$,
and vary the preceding coordinate $p'$. Apart from the
invertible diagonal factor $A(p,s)$ and nonzero factors
independent of $s$, the vectors produced by sharply localizing
$G$ at $p'$ are the sign columns
$$
    v_{p'}(s)=\sum_{s'}\exp\left(
            b\sum_x r_x(p)r_x(p')s_xs'_x\right)
                    A(p',s')\Omega(p',s').
$$
The Fourier coefficients of $A(p',s')\Omega(p',s')$ in the
sign basis $\prod_{x\in S}s'_x$ are nonnegative. Start with
the constant function, multiply by $A$, propagate and iterate.
Factors $e^{u s_x}$ and $e^{u s_xs_y}$ for $u\ge0$ have
nonnegative coefficients. A temporal sign propagation is
diagonal with factors proportional to
$\prod_{x\in S}\tanh(b r_x(p)r_x(p'))$, also nonnegative.
All remaining weights under the integrals are positive.
Normalized powers converge to the continuous positive ground
function, uniformly after one extra kernel application. The
constant coefficient is positive. Multiplication by the
explicit field factor in $A$ therefore makes the coefficient
at $S$ strictly positive if all $r_x(p')>0$ for $x\in S$.

For each subset $S$ choose $p'$ with $r_x(p')>0$ on $S$
and zero elsewhere, using continuity to take the boundary
values. Then $v_{p'}$ has only subset modes of $S$ and its
$S$ entry is nonzero. These $2^{|\Lambda|}$ columns are
triangular and independent. If a vector were orthogonal
to (16), testing first against arbitrary $F$ and then
against a countable dense set of $G$ would give fibre
orthogonality to every such column for almost every $p$.
The integral kernel is continuous, so testing against $G$
does allow the limiting choices of $p'$. This proves density.
The positive field was used essentially in this argument.
The coefficients obtained by inverting the columns need
not stay bounded as that field decreases.

At zero field a global flip of all $\sigma$ signs is invisible
to pion words. Even so (3) still locates the full gap. Equality
of gaps is a weaker assertion than equality of spaces.

### A single partition-function insertion

For an example using only pion variables, put
$$
   B_\lambda(t)=
    \left\langle \exp\left[
        \lambda\sum_x \big(p_x(0)\cdot p_x(t)
                   +p_x(-1)\cdot p_x(t+1)\big)\right]\right\rangle
                -B_\lambda(\infty),\qquad \lambda>0 ,
$$
where the subtracted reading uses independent copies for the
two slabs. Expansion gives positive multiples of all the
centred autocorrelations of the monomials in (16), each with
its matching reflection. The expansion is absolutely convergent
in a finite box. By (16) and spectral positivity the exponential
rate is the full gap at positive field. At zero field its linear
term already attains the gap by (3). The kernel therefore
measures the gap with a specified source, irrespective of how
many multiparticle levels occur in the box.

### One tilted susceptibility at fixed physical scale

Let $\widehat C(\theta)=|\Lambda|^{-1}
\sum_{t\in\mathbb Z} e^{it\theta} C(|t|)$, so
$\widehat C(0)=\chi$. Assign probability measure
$dP(s)=\chi^{-1}(1+s)(1-s)^{-1}d\nu(s)$. Direct summation gives
$$
 \frac{\widehat C(\theta)}{\chi}
      =\int\frac{dP(s)}{1+k^2/\mathcal M(s)^2},
 \qquad
 k=\frac2{a_t}\sin(\theta/2),\qquad
 \mathcal M(s)=\frac{1-s}{a_t\sqrt{s}}.
 \tag{17}
$$
Use the value $+\infty$ at $s=0$. Consider a sequence of
boxes with $0<a_t\le a_{\max}$. The following three conditions
are equivalent.

1. The full transfer gaps have a common positive lower bound
   in physical units.
2. There is a fixed $\mu>0$ for which
   $\widehat C(i\mu a_t)/\chi$ stays finite and uniformly
   bounded, with the numerator defined by the positive
   bilateral sum.
3. For $b_j=\int\mathcal M(s)^{-2j}\,dP(s)$ there is one
   finite upper bound on $b_{j+1}/b_j$ for every $j\ge0$
   and every box.

Indeed finiteness of the tilted sum implies $\Delta\ge\mu$.
Conversely take $\mu$ strictly below a uniform lower bound
$\delta$. On substituting the imaginary frequency, the
squared ratio subtracted from the denominator in (17) is
at most $\sinh^2(a_t\mu/2)/\sinh^2(a_t\delta/2)
\le(\mu/\delta)^2$. This gives the uniform bound. The moment
ratios increase to the essential supremum of
$\mathcal M^{-2}$ by log convexity and the root test. By (3)
that number is
$$
              \frac{a_t^2}{4\sinh^2(a_t\Delta/2)} .
$$
A uniform upper bound $B$ gives
$\Delta\ge (2/a_t)\operatorname{arsinh}(a_t/(2\sqrt B))$
uniformly for the stated spacings. The coefficients $(-1)^j b_j$
are the small-frequency Taylor coefficients in $k^2$.
The usual second-moment length tests just $b_1$.

The lower bound from (13) behaves as $1/(a_t b\chi)$ when
$b\chi$ is large. The necessary bound from the other side
allows $\chi$ as large as order $a_t^{-2}/b$ at a fixed
physical gap. For instance, if $\chi$ grows as $a_t^{-2}$
and $b$ stays of order one, (13) alone loses the physical
rate. The tilted and all-order criteria retain the exact
question.

## 7. After cutoff removal

There are two logically different ways to use these results.

**Uniform regulated route.** Under convergence of a generating
family of reflected moments in the chosen vacuum, a positive
uniform physical gap passes to the limit by the finite-time
transfer inequality. For an arbitrary fixed history one uses
the regulated norm of that same history as the prefactor.
There is no need to pass the coefficients of the angular
commutator construction to the limit. The construction was
used in each box to make (3) valid on its *whole* space.

**Intrinsic continuum route.** Suppose instead that we already
have a continuum vacuum theory generated by a specified list
of smeared pion fields. We allow arbitrarily many insertions.
Take a countable total family of prepared vectors $v_j$ in
the positive-energy complement, using the full ground-space
subtraction. For example take a dense set of smooth positive-time
histories, then centre. Define
$$
       C_*(t)=\sum_{j\ge1}
          \frac{2^{-j}}{1+\|v_j\|^2}\,
                 \langle v_j,e^{-tH}v_j\rangle .
$$
Its finite positive spectral measure has the entire positive
support by totality. No invisible low-energy interval can
cancel in this sum. The exact gap of this theory is
$$
 \Delta_*=\sup\big(\{0\}\cup
       \{\mu>0:\int_0^\infty e^{\mu t}C_*(t)\,dt<\infty\}\big).
 \tag{18}
$$
Equivalently set
$a_j=(2j)!^{-1}\int_0^\infty t^{2j}C_*(t)\,dt$.
On a nontrivial excited space the gap is positive exactly
when all these moments are finite and
$\sup_j a_{j+1}/a_j<\infty$. In that case this supremum is
$1/\Delta_*^2$. To prove it, integrate the spectral measure
against $E^{-2j-1}$ by Tonelli and use the same moment-ratio
argument as in (17). The even time transform has a convergent
small-frequency expansion of radius $\Delta_*$ in frequency.
Finiteness at every fixed order alone would allow, for example,
the measure $\mathbf1_{0<E<1}e^{-1/E}dE$, for which the
ratios diverge.

In this intrinsic route replacing $C_*$ by a single pion
requires a new argument. In a continuum limit of (1) with
convergent smeared pion random variables and their second
moments, at least the nonsinglet bound has a stable version.
Take a bounded Lipschitz function of finitely many pion
smearings odd under reflection of component one, and a
translated reflected copy. Conditional on the sign clusters
its mean is zero. Changing one cluster sign changes its value
by at most twice the Lipschitz constant times the sum over that
cluster of the absolute smearing weights times $|p^1|$,
including any field normalization. Expose the independent signs
successively. The martingale difference at a step is bounded
by half this change. Summing products of the two differences
bounds the correlation by the product of Lipschitz constants
times the one-pion cross correlation with absolute smearing
weights. This estimate passes to the stated limits with smooth
positive envelopes. Bounded Lipschitz functions are dense
for the finite lists of random variables. Thus in an
$O(3)$-invariant pion probability reconstruction it suffices to
control the pion and the invariant sector. One may use a
countable scalar family obtained by rotation averaging in (18).
The longitudinal density assertion (8) was proved here for
finite spatial graphs.

These qualifications prevent a silent exchange of limits.
A positive spectral weight tending to zero can make the
gap of a sequence smaller than the gap of its limiting
measure. For example
$\delta_1+a^2\delta_a$ tends weakly to $\delta_1$, with
arbitrarily small positive support before the limit.
Neither a finite Taylor polynomial nor a fixed statistical
precision can replace the full tests.

The autonomous spin theorem depends on the ferromagnetic
two-plane structure and the strictly positive temporal kernel.
It does not give a single-pion gap theorem for a generic
higher-derivative chiral action, a determinant measure, or
pure Yang–Mills theory. It gives a concrete pion-only
formulation of the same spectral question on the specified
family of theories.

## 8. The gap of the limiting field from one local pion

We now give the extra argument needed after (18). It works
directly on the correlation functions that survive the limit.
It needs no lower bound for the overlap of a lattice vector
with the first excited eigenfunction.

### Hypotheses and result

Use reflection-positive approximations of (1) with
nonnegative longitudinal source. For each of the four
coordinates take the **same** positive renormalization and
volume weights, writing the smeared variable as
$$
              X^i(f)=\sum_x w_x f(x)n^i_x,\qquad
                   w_x>0,\quad n^0=\sigma,\quad n^i=p^i .
$$
Here sites are given their physical coordinates and $w_x$
may depend on the cutoff. Assume the following conditions.

* The smeared moments converge to a translation-invariant
  reflection-positive vacuum theory on infinite Euclidean
  time, with its positive-energy reconstruction. We use
  smooth real tests of compact support. Space can be a
  fixed torus or Euclidean space.
* For every nonnegative test $f$, the **uncentred**
  $\langle X^0(f)\rangle$ and $\langle X^1(f)^2\rangle$
  stay bounded. It suffices to have the bounds for smooth
  positive envelopes of the tests in question. Spatial and
  temporal translates have the same bounds. One can also
  take limits first at each fixed separation, with the
  translated bounds uniform in the limit.
* We take the Hilbert space generated by these fields,
  or just by the three pion coordinates. We subtract the
  vacuum vector. A second zero-energy vector in this space
  would count as zero gap.

The first hypothesis is a construction problem. The second
is automatic if the indicated moments of all the uncentred
fields converge with the common normalization. It is
substantive when one is given only the pions, or a separately
centred and rescaled longitudinal field. Applied to fixed
physical smearings it permits a divergent point variance.
We do not require a fixed value of the microscopic field
under refinement.

**Theorem 3.** Fix any nonzero nonnegative smooth test $f$
with compact support at positive times. Write
$$
       C_f(t)=\big\langle \Theta X^1(f)\,
                     \tau_t X^1(f)\big\rangle,\qquad
       m_f=\lim_{t\to\infty}-t^{-1}\log C_f(t) .
 \tag{19}
$$
Here $\Theta$ reflects the time argument, $\tau_t$ translates
the other slab forward, and (19) uses the **limiting** law.
Assume the pion creates a nonzero vector. Then the full
vacuum gap of either field-generated space is $m_f$.
If all approximants have zero field, the vacuum-subtracted
space even under simultaneous spin reversal has energies
at least $2m_f$. On the pion space this parity is simultaneous
pion reversal.

The statement includes $m_f=0$. One may therefore use
$C_f$ alone in (18), in the tilted integral or in all the
moment ratios. It remains possible for the regulated gaps
to be smaller than $m_f$ in the limit.

### A bound which survives smearing

Use nonnegative tests for each factor in a polynomial
monomial. Real signed tests are finite differences of such
tests, formed with smooth envelopes in the same open slab.
Take a finite list on one slab and its reflected translate
on the other. Let $g$ be the sum of the tests on the first
slab and put
$$
                   K=\langle\Theta X^1(g)\,\tau_t X^1(g)\rangle .
$$
Until the last step this denotes a **regulated** correlation.
For every monomial $P$ in that list and every $0<\epsilon<1$
we will show, for $K\le1$,
$$
  0\le \operatorname{Cov}(\Theta P,\tau_t P)
                 \le C_{P,\epsilon} K^{\,d(1-\epsilon)} .
 \tag{20}
$$
Here $d=1$ in general, and $d=2$ for an even monomial at
identically zero field. The constants use the one-slab
bounds above and the degrees. They are independent of the
largest site weight and the number of sites. At finite
cutoff use reflected slabs for which reflection positivity
holds, with the time plane placed at their midpoint.
The same estimates apply to monomials built from any
sublist, including repeated tests.

Our starting point is the finite-graph method of
[OpenAI, *An isolated particle pole for the two-dimensional
O(3) spin field*, Proposition 4.1](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/An-Isolated-Particle-Pole-for-the-Two-Dimensional-O3-Spin-Field-October-4-2026/o3-particle-pole.pdf)
and its four-component form in Proposition 2.2 of the
O(4) paper cited in Section 1. Directly summing a bound
on point monomials would lose powers of the field
normalization. We keep the sums inside the correlation
bounds. We treat the source explicitly, since it breaks
the exchange of a pion with $\sigma$.

**Local moments.** All fixed moments on a slab are uniformly
bounded. In fact for nonnegative $u_x=w_x g(x)$ the identity
(4) along $h+s u$ implies
$$
 \log\langle e^{\lambda X^0(g)}\rangle
       \le \lambda\langle X^0(g)\rangle
             +\tfrac12\lambda^2\langle X^1(g)^2\rangle,
                          \qquad \lambda\ge0 .
 \tag{21}
$$
Replacing any source vector by its length along the
longitudinal direction can only increase the partition
function. To see it, expand the bonds and sources, and
integrate the sphere tensors by positive sums of pairings.
Each open line contributes a scalar product of its source
endpoints, bounded in absolute value by the product of
their lengths. The resulting lengths for an added source in
any component of either sign are at most $h_x+\lambda u_x$.
Monotonicity then bounds the exponential moments of both
signs in any component by the right side of (21) after
exponentiation. This proves the assertion by Hölder. It
also gives polynomial density for every finite list, by
uniqueness of its Laplace transform. Products on the two
slabs have the same uniform bounds by Hölder.

We use two elementary consequences repeatedly. A conditional
expectation of such a product has bounded moments of every
finite order by Jensen. If $U\ge0$ has such bounds and
$\mathbb E U\le c K^b$, while $V$ has all the moment
bounds, then for any $\eta>0$ small enough
$$
                 \mathbb E(U|V|)\le C_\eta K^{b(1-\eta)} .
 \tag{22}
$$
Apply Hölder to $U^{1-\eta}$ and $U^\eta |V|$.
A finite number of these losses can be made smaller than
any chosen loss in (20).

### Crossing pairs

In the expansion of a product of spins on the two slabs
each site integral of even degree $2k$ is the sum of all
Kronecker pairings divided by $4\cdot6\cdots(4+2k-2)$.
This follows by integrating a standard Gaussian vector in
polar coordinates. Odd site integrals vanish. Lines through
bond factors give a pairing of external legs, including
the longitudinal source legs, with nonnegative coefficients
independent of the external coordinate assignments. The
coefficients stay nonnegative after summation against the
nonnegative tests. A transverse leg can pair only with
another transverse leg of its own colour. At zero field one
may use all four colours on equal terms.

Consider terms having at least one pair of transverse legs
across the slabs. For each choice of the two leg labels,
give the selected pair colour two and every other transverse
leg colour one. Leave longitudinal legs unchanged. The
resulting moment majorizes all original terms with that pair,
since it retains each compatible pairing and all coefficients
are positive. At zero field all legs may be reassigned.
If the degree on each slab is even at zero field, a crossing
requires at least two crossing pairs. In this case assign
colours two and three to two selected pairs, and colour one
to the rest. The number of choices here depends on the
degrees alone.

For a selected pair in colour $j$ condition on the absolute
values and all remaining coordinates, averaging over the
signs of colour $j$. For two selected colours the two sign
laws are conditionally independent zero-field Ising models.
The conditional pair moment $U_j$ of the two smeared fields
is nonnegative and has bounded moments. Its expectation is
at most $K$. With two colours at zero field,
$$
          \mathbb E(U_2 U_3)
   = \big\langle X^2(f_1)X^2(f_2)X^3(f_3)X^3(f_4)\big\rangle
                       \le K^2 ,
$$
where each of the two pairs joins the slabs. For the last
inequality put the two colours in different planes as cosine
coordinates and apply the opposite monotonicities in Section
2. The remaining factors have bounded moments. Equation
(22) now bounds the entire crossing contribution by the
right side of (20). This already proves (20) for a
monomial odd in any transverse colour, as its mean vanishes
and such a crossing is compulsory. At zero field the same
holds for any odd colour, including the longitudinal one.

### Single-colour covariances in a field

Write $P_j$ for a monomial all in colour $j$ and let
$V_j=\operatorname{Cov}(\Theta P_j,\tau_t P_j)\ge0$.
At zero field and even degree, use different colours on
the two slabs. Their covariance is nonpositive by the
two-plane argument. The difference from $V_j$ is precisely
the crossing contribution just bounded. Indeed the product
of the individual expectations is the same and all
within-slab pairings have the same weight. This gives
the desired even exponent at zero source.

For the general field first take $j=0$. All covariances of
two longitudinal monomials with nonnegative weights are
nonnegative, by the conditional cosine expansion and association
in Section 2. Expand the two exponentials of $X^0(g)$,
one on each slab. Their covariance therefore majorizes
$V_0$ up to a degree-dependent constant. Their log correlation
ratio is at most $K$ by the interpolation leading to (5).
Their joint moment is bounded by (21) and Hölder. Thus
$$
                              V_0\le C K .
 \tag{23}
$$
This uses the joint exponential moment in place of the
pointwise supremum in (5).

For an even-degree $P_1$ compare with $P_3$ on the opposite
slab. Write $Y_{1j}=\operatorname{Cov}(\Theta P_1,\tau_t P_j)$.
The difference $V_1-Y_{13}$ is again exactly the crossing
contribution. We claim
$$
                |Y_{13}|\le -Y_{10}\le\sqrt{V_1 V_0} .
 \tag{24}
$$
For the first inequality condition on $u$ as in Section 2.
The conditional mean of $P_1$ decreases in $u$.
Both conditional means of $P_0\pm P_3$ increase in $u$.
Indeed in the first plane each sine factor has Fourier
coefficients of the same absolute value as those of a
cosine. With an even number of sines their product is a
real sum of cosines. Replacing all sines by cosines
majorizes every coefficient in absolute value, including
after collecting equal frequencies and summing the site
weights. The couplings and the external cosine field in
this plane increase with $u$. Conditional independence and
association prove the first inequality. Reflected
Cauchy–Schwarz proves the second one.

Consequently $V_1\le 2(V_1-Y_{13})+V_0$, by the arithmetic
and geometric mean inequality. This proves (20) for every
single-colour monomial. The argument does not require the
conditional sine-pair expectation itself to be monotone
in an external field.

### Combining both planes without a bound on the spin norm

It remains to consider a monomial $P=P_A P_B$ with even
numbers in each transverse colour, and also even longitudinal
degree when using the zero-field improvement. Use the planes
$A=(\sigma,p^3)$ and $B=(p^1,p^2)$ of Section 2.
Write $P_A^*,P_B^*$ for the versions with all sines replaced
by cosines. On the first slab denote conditional means by
$$
       a=\mathbb E(P_A\mid u),\quad A_*=\mathbb E(P_A^*\mid u),
       \qquad
       b=\mathbb E(P_B\mid u),\quad B_*=\mathbb E(P_B^*\mid u) .
$$
Use primes for the opposite slab. Conditional independence
gives
$$
 \operatorname{Cov}(P,P')=
   \mathbb E\,\operatorname{Cov}(P,P'\mid u)
               +\operatorname{Cov}(ab,a'b') .
 \tag{25}
$$
Here $P$ denotes the observable placed on the first slab.
A plane with no factors contributes one.

The cosine comparison of (24) and the nonnegative conditional
cosine covariances give
$$
  |\operatorname{Cov}(P_A,P_A'\mid u)|
       \le \operatorname{Cov}(P_A^*,P_A^{*\,\prime}\mid u)=:U_A .
$$
Define $U_B$ likewise. Each nonnegative $U$ has expectation
at most the corresponding **full** single-colour covariance.
Indeed the omitted covariance of the conditional means is
nonnegative by association. The conditional covariance in
(25) equals the conditional $A$ covariance times the conditional
joint $B$ moment, plus the conditional $B$ covariance times
$aa'$. Thus (22) and the single-colour bounds handle its
expectation.

For the last term of (25) the key issue is that the smeared
variables need not be bounded uniformly in the cutoff.
For ordered $u\le \widetilde u$ the changes of $a,b$ are
bounded in absolute value by the increase of $A_*$ and
the decrease of $B_*$, respectively. This is the same
Fourier comparison, applied to $A_*\pm a$ and $B_*\pm b$.
Clip each of $a,b$ to $[-J,J]$, $J\ge1$, and denote the
product of the clipped values by $W$. Clipping is
one-Lipschitz. Thus
$$
        J D\pm W\ \text{are increasing},\qquad D=A_*-B_* .
$$
Association for matching and opposite signs on the two slabs
gives $|\operatorname{Cov}(W,W')|\le J^2\operatorname{Cov}(D,D')$.
The two like-plane terms of the last covariance are bounded
by the full single-colour estimates. The two unlike-plane
terms equal full covariances by conditional independence,
so reflected Cauchy–Schwarz bounds them by the geometric
mean of the same single-colour estimates.

Removing the clippings costs at most $C_q J^{-q}$ for any
fixed $q$, by (21), Jensen, Hölder and the moment tail bound.
Take $J=K^{-\delta}$ with $\delta>0$ arbitrarily small
and then $q$ sufficiently large. At $K=0$ let $J$ go to
infinity directly. These estimates prove (20) with every
stated exponent. All estimates were for reflected
correlations of the same monomial. This is enough for the
spectral conclusion.

### Passing to the limiting theory

Fix the physical slab separation first. Pass (20) to the
limit. There is no sum of pointwise error terms to control.
The existence of the rate in (19) follows by the positive
spectral representation of the prepared vector. The pion
covariance is a positive distribution on nonnegative
smearings. Any fixed nonnegative compact test $g$ can be
bounded by a finite sum of constant multiples of spacetime
translates of $f$, by covering its support with translates
of a region where $f$ is strictly positive. For sufficiently
large $t$, each cross term of this sum is bounded by
$C_f(t+s)$ for some fixed shift $s$. Indeed the two
translations combine into a time shift in the reflected
separation and a relative spatial translation. The latter is
unitary and commutes with the transfer, so Cauchy–Schwarz
removes it. This argument also shows that $C_f$ cannot
vanish identically when the pion creates a nonzero vector.

If $m_f>0$, the limiting $K$ for each list therefore decays
at least at the rate $m_f$. Equation (20) for every
$\epsilon>0$ puts the spectral support of every centred
monomial in $[d m_f,\infty)$. An energy
smaller than $d m_f$ would contradict (20) for sufficiently
small $\epsilon$. Linear combinations and closure preserve
this spectral restriction. Density of the monomials follows
from the generating-field hypothesis and (21). The
spectral measure in (19) has infimum $m_f$, whether
or not it has an atom there.
If $m_f=0$, the pion alone proves the zero gap. This
proves Theorem 3. $\square$

The result is intrinsic to the limiting spin-field law.
Extra observables carrying sectors outside this reconstruction
would require separate tests. In particular the proof supplies
no reconstruction of a quark or Yang–Mills Hilbert space.


## 9. Transfer calculations independent of the inequalities

The companion `transfer.py` checks the mechanisms on small
spatial graphs. For one site the transfer at zero field has
eigenvalues proportional to $I_{l+1}(b)$ on the sphere
harmonics of degree $l$. At transverse angular momentum $j$
the longitudinal coordinate has matrix element
$$
 \langle l+1,j|\sigma|l,j\rangle=
        \tfrac12\sqrt{\frac{(l-j+1)(l+j+2)}{(l+1)(l+2)}} .
$$
This is the Gegenbauer recurrence with parameter $j+1$.
Multiplication by $\exp(h\sigma/2)$ on both sides of the
diagonal transfer implements the field. Comparing degree
cutoffs 28 and 42 at sixteen settings gives consistent gaps
and susceptibilities. At zero field one longitudinal and three
transverse states are degenerate as expected.

For two sites with spatial coupling $J$, a separate product
quadrature uses Chebyshev quadrature of the second kind in the
longitudinal coordinate, Legendre nodes on the polar cosine
and equally spaced azimuths. The table shows the last order,
six nodes in each nonperiodic variable and twelve azimuths.
The independent susceptibility readings use the sum over time
from the transfer resolvent and the magnetization divided by
the applied field. Energies use $a_t=1$.

| $b$ | $h$ | $J$ | First gap | Fraction of the pion norm on the lowest triplet | $\chi$ from either reading |
|---:|---:|---:|---:|---:|---:|
| 0.70 | 0.30 | 1.00 | 1.56479 | 0.99977 | 0.47149 |
| 1.35 | 0.80 | 0.65 | 1.12126 | 0.99676 | 0.50832 |

The measured fractions below one are consistent with equality
of thresholds. The single pion need not be an eigenvector.
None of the inequalities in the proof uses the numerical
harmonic cutoff or the quadrature.
