---
title: "The full transfer gap from one pion correlator"
subtitle: "A standalone nearest-neighbour chiral action in arbitrary dimension"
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

## 8. Transfer calculations independent of the inequalities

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
