---
title: "What pion correlations force about free quarks"
subtitle: "Positivity in every dimension and the neutral space in four dimensions"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

Can existence of a positive pion theory be equivalent to existence
of underlying fermions? We give a restricted converse with a precise
hypothesis about the pion moments. Specify the connected functions
by the free Dirac cycles with an arbitrary real weight $z$ per
closed cycle. Only flavour-nonsinglet pseudoscalar sources are
given. For at least three flavours positivity is equivalent to
$z$ being a nonnegative integer. For a doublet the allowed set
depends on spin dimension and mass. In four spacetime dimensions
half-integers occur at zero mass, while a common nonzero mass
forces integrality. The calculation uses limits of products at
distinct points, and the rank pattern repeats modulo eight.

For an integer multiplicity in four dimensions, three or more
flavours, or a massive doublet, we also show that all neutral
global colour singlets are cyclic for the pion fields. For the
massless doublet we identify a larger orthogonal symmetry and
its invariant space. The results are for a prescribed family
of moments. They give no inference to a dynamical colour
connection or to a quark pole in an interacting gauge theory.

## 1. The input and the question

Let $D\ge2$ count spacetime dimensions and $f\ge2$ Dirac
flavours have common mass $m\ge0$. Use Hermitian, mutually
anticommuting matrices of square one
$$
      \alpha_1,\dots,\alpha_{D-1}, K,\beta,\qquad
      s=2^{\lfloor(D+1)/2\rfloor}.
$$
The spin space has dimension $s$. Take a minimal irreducible
representation of these $D+1$ matrices. Thus the Dirac
representation is doubled in odd spacetime dimension. In
Hamiltonian notation $h=-i\sum_i\alpha_i\partial_i+\beta m$,
$\gamma^0=\beta$, $\gamma^i=\beta\alpha_i$ and
$K=i\beta\gamma_\chi$. This fixes a pseudoscalar coupling also
when the irreducible odd-dimensional Dirac representation by
itself has no such chirality matrix. It fixes a convention for
comparing dimensions. Other odd-dimensional choices can change
the result.

The operators for the **definition of the data** are matrices
$M=K\otimes T$ where $T$ ranges over the traceless Hermitian
flavour matrices. We allow their complex span and use the adjoint
$M^\dagger$. Write $O_M$ for the source. In the integer benchmark
its realization is
$$
             O_M(x)=\sum_{a=1}^{z}:q_a^\dagger(x) M q_a(x): .
             \tag{1}
$$
The copy label $a$ is called colour. There is only global colour
symmetry in this comparison. The gap of the neutral free theory
is $2m$ for $m>0$ and zero at $m=0$. Its “pion” density creates
a continuum of pairs.

Here is a bosonic specification that makes sense for arbitrary
$z$ before positivity is tested. For separated Euclidean points
use $\gamma_{E0}=\beta,\ \gamma_{Ei}=-i\beta\alpha_i$,
$S_m=(m-\gamma_E\cdot\partial)G_m$ with $G_m$ the Euclidean
scalar Green function, and $D_m=S_m\beta$ times flavour identity.
Only the derivative is used for $D=2,m=0$. Take one-point
functions zero and, for $n\ge2$,
$$
  W_n^c=-z\sum_{\rm cycles}
    \operatorname{tr}\big[M_{i_1}D_m(x_{i_1}-x_{i_2})
                M_{i_2}\cdots M_{i_n}D_m(x_{i_n}-x_{i_1})\big].
 \tag{2}
$$
The omitted factors alternate propagators and matrices along
the cycle. Sum over directed cycles modulo cyclic permutations.
Obtain the full moments by summing products over partitions.
Equivalently define the Wightman distributions at each order
by polynomial continuation in $z$ of the ordinary normal-ordered
Dirac moments. Every closed colour cycle supplies one factor
$z$. Consequently the degree is at most $\lfloor n/2\rfloor$,
and finitely many integer values suffice to specify a given
distribution. This fixes ordering and distributional prescriptions
without guessing a fractional determinant at collisions.

We test positivity for all finite words in these data. With one
copy and an integer tensor product it follows from the free
Dirac Fock construction. The question is whether any other $z$
works. For precedents in which positivity quantizes a contraction
coefficient see [Nikolov, Stanev and Todorov](https://arxiv.org/abs/hep-th/0110230)
and [Bakalov, Nikolov, Rehren and Todorov](https://arxiv.org/abs/math-ph/0604069)
on conformal and bilocal fields. Here the available sources are
local Dirac pseudoscalars, with a possible mass, and the main
issue is how small a spin rank their products can resolve.

### The classification

**Theorem 1.** For $f\ge3$ the data are positive exactly for
$z\in\mathbb Z_{\ge0}$. The off-diagonal flavour units in both
orientations suffice. For $f=2$ use all three components. Put
$k$ equal to the entry in the table. The precise condition is
$$
                    kz\in\mathbb Z_{\ge0}.
                    \tag{3}
$$

| $D$ modulo eight | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $m=0$ | 1 | 1 | 1 | 2 | 2 | 2 | 2 | 2 |
| $m>0$ | 1 | 1 | 1 | 1 | 1 | 2 | 2 | 2 |

The column 1 here begins at $D=9$. Quantum mechanics is discussed
separately below. The zero-copy theory is trivial. In the entries
with $k=2$ one real self-conjugate multiplet realizes $z=1/2$.
In particular positivity of the **triplet alone** in four
dimensions is weaker at zero mass, even though its nonzero-mass
version uses the same kinetic matrices. The table concerns
the entire moments (2) at the indicated $m$. A short-distance
massless limit only tests the first row.

**Theorem 2.** In $D=4$ and at positive integer $z$, let
$\mathcal H_P$ be the closed span of all finite pion words on
the free vacuum. For $f\ge3$ or $m>0$,
$$
              \mathcal H_P=\mathcal H_{\rm Fock}^{U(z)}.
              \tag{4}
$$
This is also the zero-net-number part of the global $SU(z)$
singlets. For $f=2,m=0$ in the realization by $2z$ real copies,
$\mathcal H_P$ is the $O(2z)$ invariant space. This last assertion
also holds for odd $2z$. The proof uses the singularities on
two light cones to obtain bilocal actions from local fields.
It does not use a regulator-dependent equal-time commutator.

## 2. What can be made from two nearby insertions?

For positive integer $z$ also use (1) with arbitrary matrices
$M$. Call a matrix available if its insertion can be obtained
from the original fields by linear operations and successive
separated point limits, including subtraction of scalar
contractions. We first work between separated Euclidean
spectators. This suffices for positivity in Theorem 1. In
Section 5 we give the corresponding operator-domain argument
for Theorem 2.

Put $x_\pm=x\pm r n/2$, with $n$ a Euclidean unit vector, and
$v_D=1/|S^{D-1}|$. The leading single contraction in
$O_M(x_+)O_N(x_-)$ after removing its expectation is
$$
 \frac{v_D}{r^{D-1}}\,O_{M A N-N A M}(x),\qquad
 A=\gamma_E(n)\beta=n_0+i\sum_{j=1}^{D-1}n_j\alpha_j .
 \tag{5}
$$
Indeed the two cross contractions leave the two possible
bilinears, and the leading spin kernel is odd in the displacement.
The normal product of four fields is regular with the other
points separated. Thus the available complex matrix space
is closed under $M A N-N A M$ for each of $A=1,\alpha_j$.
The time direction gives ordinary matrix commutators.
Spatial directions give the remaining operations.

Taking $M=N=K\otimes\tau_a$ for a doublet, the angular average
also recovers $O_\beta$ if $m>0$. For any $f\ge2$ one can sum
over generators normalized so $\sum T^2=1$. For $D>2$ the
leading nonconstant contribution after centering and averaging
is
$$
        -\frac{4m v_D}{D(D-2)}\,r^{2-D}\,O_\beta .
        \tag{6}
$$
To check the sign use $\bar q=q^\dagger\beta$. The scalar part
of the propagator gives $-2m v_D r^{2-D}/(D-2)$ because
$(i\gamma_\chi)^2=-1$. The odd kernel times the first displacement
of the two remaining quark fields gives
$v_D r^{2-D}[(\partial_\mu\bar q)\gamma_{E\mu}q-
\bar q\gamma_{E\mu}\partial_\mu q]/D$. The free equations
give $2m O_\beta$ inside this bracket. Contributions of the
other terms vanish after multiplication by $r^{D-2}$. In $D=2$
the leading mass term is $-(m/\pi)\log(1/r)O_\beta$ and the
derivative term stays bounded. A finite average on coordinate
axes suffices throughout. Division by $m$ in this procedure
does not give a massless construction.

Starting with $K\otimes\mathfrak{sl}_f$, (5) gives
$1\otimes\mathfrak{sl}_f$ and $\alpha_j\otimes\mathfrak{sl}_f$.
For $f\ge3$, three distinct indices already give
$1\otimes E_{ik}$ from the $ij$ and $jk$ pseudoscalars.
Commuting the resulting flavour matrices through the original
fields supplies the diagonal differences as well.

### At least three flavours

The anticommutators of traceless matrices span the whole
flavour matrix space for $f\ge3$. Products through a third index
give off-diagonal units, and the pair sums of diagonal units
span all diagonals. If $m>0$, commuting $\beta$ through
$K\otimes T$ gives $\beta K\otimes T$, then another bracket
with $K\otimes T'$ gives $\beta\otimes\{T,T'\}$ up to a scalar.

Let $g_1,\ldots,g_D$ denote $\alpha_1,\dots,\alpha_{D-1},K$.
We now have each individual $g_i$ times every traceless
flavour matrix, and $\beta$ times them when the mass is
nonzero. Induct on the number of different spin generators.
Appending a new one by the ordinary commutator uses the
flavour commutator for an even preceding length and the
anticommutator for an odd length. Therefore every spin
monomial in these generators occurs with every traceless
flavour matrix.

For even $D$ the first $D$ Clifford generators span the full
spin matrix algebra by their products. For odd $D$ they span
two full blocks, the two eigenvalues of their central volume
element. The last generator $\beta$ interchanges those blocks.
Even with just the first $D$ generators a rank-one spin matrix
in one block is available. This proves the spin-rank-one
assertion needed in Section 4.

For later use, when the spin algebra is full we can also make
the flavour identity times every matrix. Take the same traceless
flavour operator in both slots and sum its squares to the identity.
With $A=1$ the brackets span all traceless spin matrices.
With $A=\alpha_1$ take $M=K,N=\alpha_1 K$ in the spin slots
of (5). The output is $2\,1$. Hence all local bilinears are
available in these cases.

## 3. Why the doublet depends on dimension

For two flavours use Pauli matrices $\tau_a$ and set
$\varepsilon=i\tau_2$. Transposition conjugated by
$\varepsilon$ fixes the identity and negates all three Pauli
matrices. On the abstract complex Clifford algebra of the $g_i$
let $\theta_s$ reverse the order of factors. When $\beta$ is
available let it also send $\beta$ to $-\beta$ before reversal.
Combine it with the flavour transpose above to form $\theta$.
This is a linear order-reversing involution. Since the matrices
$A$ in (5) are even under $\theta_s$, the operation preserves
the $\theta$-odd subspace. The starting pions and the extra
$\beta$ are odd.

### Generating the whole odd subspace

For an ordered monomial $g_I$ with $l$ distinct factors and
without $\beta$, the sign under $\theta_s$ is
$(-1)^{l(l-1)/2}$. The available matrices include the following.

| $l$ modulo four | Flavour factor for $g_I$ | Flavour factor for $\beta g_I$ when $m>0$ |
|---:|---|---|
| 0 | All three Pauli directions | Identity |
| 1 | All three Pauli directions | All three Pauli directions |
| 2 | Identity | All three Pauli directions |
| 3 | Identity | Identity |

For the first column of flavour factors, lengths zero and one
were obtained in Section 2. At length $4j+2$ append a new
generator to a length $4j+1$ word with the same Pauli matrix.
The commutator gives the identity in flavour. For $4j+3$ use
that length $4j+1$ word and one other generator, with a further
distinct $\alpha_i$ in the middle slot of (5). Interchanging
the outside words reverses the sign. An $\alpha_i$ is always
available among the desired indices, since only $K$ is of
another type. At $4j+4$ take an ordinary bracket with a new
generator and a Pauli matrix. At $4j+5$ use two different
Pauli directions with a nonzero commutator.

For the last column use $\beta$ itself and its bracket with
every odd-length $g_I$ term already available. This gives
both odd lengths with a leading $\beta$. For $l=4j+2$ append
a generator to $\beta g_{I'}$ at $l-1$ with a different Pauli
direction. At $4j+4$ use the $4j+2$ entry with a further
generator and one $\alpha_i$ between them in (5), taking equal
Pauli factors. This proves the table. The construction takes
place before representing the monomials, so it remains valid
when two monomials become proportional in a particular spin
representation.

### Reversal on spin matrices

Here are details of the rank calculation. For even $D$ the
$2^D$ products of the $g_i$ span $\operatorname{Mat}_s$.
This follows, for example, by representing successive Clifford
pairs by Pauli strings with a prefix of $\sigma_3$ factors.
For odd $D$ the same strings and the extra $\beta$ span
$\operatorname{Mat}_s$, with the $g_i$ alone spanning the two
blocks of equal size described above.

On a full matrix algebra a star-compatible, linear
anti-involution has the form
$$
      \theta_s(M)=J_s M^T J_s^{-1},\qquad
      J_s^T=\sigma J_s,\qquad \sigma=\pm1 ,
 \tag{7}
$$
where $J_s$ is unitary. Indeed composition with ordinary
transpose is a star-automorphism, implemented by a unitary
by matching matrix units. Squaring the anti-involution forces
$J_s^T$ to be proportional to $J_s$. The linear trace of this
map on matrices of size $s$ is $\sigma s$. Its even spin
matrices satisfy that $M J_s$ is symmetric for $\sigma=1$
and antisymmetric for $\sigma=-1$. Thus the minimum nonzero
rank of an even spin matrix is one or two respectively.
Each such matrix is available with $E_{ud}$ as its flavour
factor by the table. The case where the involution does not
descend is addressed below.

* For even $D$ at zero mass count the signs on the Clifford
  words. Their sum is
  $\operatorname{Re}(1+i)^D+\operatorname{Im}(1+i)^D$.
  Dividing by $2^{D/2}$ gives $+1$ for $D=0,2$ modulo eight
  and $-1$ for $D=4,6$.
* For even $D$ at positive mass, $\beta$ is proportional to
  the product of all $D$ generators. The old reversal negates
  that product when $D=2$ modulo four, so the same signs then
  apply. When $D=0$ modulo four the required negation of
  $\beta$ conflicts with the old reversal. Every spin monomial
  can also be represented by $\beta$ times its complementary
  monomial, now of opposite reversal sign. Both flavour factors
  are therefore available for every spin matrix. This is the
  full matrix case in four dimensions.
* For odd $D$ at positive mass the full matrix trace using
  the words with and without $\beta$ is
  $2\operatorname{Im}(1+i)^D$. Divide by $2^{(D+1)/2}$.
  This is positive for $D=1,3$ modulo eight and negative for
  $D=5,7$.
* For odd $D$ at zero mass reversal preserves both blocks when
  $D=1$ modulo four. Their signatures coincide because changing
  the sign of one generator exchanges the blocks and commutes
  with reversal. Their summed trace is
  $\operatorname{Re}(1+i)^D+\operatorname{Im}(1+i)^D$.
  Thus $\sigma=+1$ in the class 1 and $-1$ in the class 5
  modulo eight. When $D=3$ modulo four, reversal interchanges
  the blocks. An even matrix then has two components of the
  same rank, with the first arbitrary. Its minimum rank is two.
  In bases identifying the blocks by the transpose map one may
  choose the implementing $J_s$ off diagonal with blocks $1,-1$.
  It is skew. The choice need only implement the reversal on
  block-diagonal matrices.

This gives precisely the $k$ of Theorem 1. Whenever $k=2$
there is a skew $J_s$ implementing reversal on the needed
spin matrices, with
$$
 J_s\alpha_i^T J_s^{-1}=\alpha_i,\qquad
 J_s K^T J_s^{-1}=K,\qquad
 J_s\beta^T J_s^{-1}=-\beta\quad\text{if }m>0 .
 \tag{8}
$$

### Half a Dirac copy

Put $J=J_s\otimes\varepsilon$ for these cases. It is a
**symmetric** unitary. The free-field transformation
$\mathcal R q=J q^{\dagger\,T}$ is an involution on fields.
It preserves the free equation by (8), the canonical
anticommutators by unitarity, and the vacuum by preservation
of the positive-frequency splitting. Explicitly it exchanges
the annihilation terms of particles and antiparticles and
likewise the creation terms. On a normal-ordered source it acts
as $M\mapsto-J M^T J^{-1}$. In particular it fixes all three
pions and reverses the singlet quark-number density.

For a single Dirac doublet introduce
$$
     \zeta_1=(q+\mathcal R q)/\sqrt2,\qquad
     \zeta_2=(q-\mathcal R q)/(i\sqrt2).
$$
They are independent real fermion multiplets, satisfying the
self-conjugacy condition $\zeta=J\zeta^{\dagger\,T}$. The mixed
contractions vanish by charge and invariance under the exchange,
and Wick's rule gives independence on even products. The spin
transformation is compatible with the real condition since the
boost and rotation generators are built from the $\alpha_i$
and their commutators. Equivalently the real components inherit
proper Lorentz covariance directly from the particle-hole
transformation of the free spinors. For $\theta M=-M$,
$J^{-1}M$ is skew and
$$
       :q^\dagger Mq:
           =\tfrac12:\zeta_1^\dagger M\zeta_1:
               +\tfrac12:\zeta_2^\dagger M\zeta_2: .
 \tag{9}
$$
The two terms have identical connected moments and their
mixed cumulants vanish. Thus either **term**, including its
factor $1/2$, supplies exactly half the Dirac connected
moments. Taking a nonnegative integer number of real copies
gives (2) at all allowed half-integers. This establishes
sufficiency. No flavour gauge field or gauging of a chiral
symmetry is being asserted.

## 4. A negative norm for every excluded multiplicity

Use an available rank-$k$ matrix of the form
$M=R\otimes E_{ud}$, with $\operatorname{rank}R=k$.
Here $k=1$ for $f\ge3$. At integer multiplicity there is no
contraction between two such insertions because the flavours
are distinct. Bring $l$ of them together, with the adjoint
cluster at a reflected point of fixed positive separation.
The collapsed cluster is the Wick product
$:(q_u^\dagger R q_d)^l:$ with colour sums in each factor.
The reflected norm squared $p_l(z)$ is a polynomial of degree
at most $l$ by the cycle rule. The operation giving this
polynomial from **pions only** needs some care.

First perform all matrix extractions with different target
centres distinct. In each extraction take the inner limits
first, with the two clusters on opposite sides of the reflection
plane. For fixed $l$ the number of source factors is bounded
independently of the separations. Scalar subtractions and
linear combinations in the extraction involve polynomials
in $z$ of bounded degree. Their reflected expectations are
therefore polynomials of bounded degree as well, even if the
bound is initially larger than $l$. They converge at every
positive integer by the separated Wick calculation. Interpolation
at finitely many distinct integers gives coefficientwise
convergence and identifies the limiting polynomial for all
real $z$. The same argument applies when the extracted
$ud$ centres are finally brought together. It agrees at all
positive integers with the collapsed Wick polynomial of
degree at most $l$, so it is that polynomial. A positive
theory must give $p_l(z)\ge0$. This proof can use finite
positive-time smears converging to the distinct points.
Positivity on a single density would give only $z\ge0$.

For $k=1$ a copy can occur at most once in the collapsed power.
Thus $p_l$ vanishes at $z=0,1,\dots,l-1$. For $k=2$ use (9).
In a real copy the extracted matrix gives a rank-two skew
form on the $d$ fields alone, since $\varepsilon^{-1}E_{ud}$
has only a $dd$ entry. Its exterior square vanishes. It has no
internal contractions with another such form. Each real copy
again occurs at most once, so $p_l$ vanishes at
$2z=0,1,\dots,l-1$.

The polynomial is nonzero and positive at sufficiently large
integer multiplicity. For example choose $l$ different copies.
The term exciting precisely these copies has nonzero norm.
At positive Euclidean time the free spin covariances for a
particle and a hole at the same spatial point are strictly
positive in spin space. After angular integration their matrices
are integrals of $(1\pm m\beta/\sqrt{p^2+m^2})/2$ times a
positive heat weight, with both signs strictly positive for
$p\ne0$. Thus the nonzero spin matrix gives a nonzero prepared
vector. Permuting distinct even bilinears adds their amplitudes.
It follows that
$$
             p_l(z)=C_l\prod_{j=0}^{l-1}(kz-j),
                        \qquad C_l>0 .
 \tag{10}
$$
For positive noninteger $kz$ choose $l=\lfloor kz\rfloor+2$.
Exactly one factor is negative. This contradicts positivity
of the limiting combination of pion words. Since all limits
are of finite length, negativity is already present for
sufficiently small nonzero splittings in the nested construction.
This proves Theorem 1.

For orientation, at $z=5/2$ and rank one the fourth power
has norm factor $-15/16$. At rank two the same $z$ is
realized by five real multiplets, and the sixth power is
null. In four dimensions the distinction between the two
tests is discontinuous at $m=0$ because the scalar extraction
(6) needs division by the mass.

### The quantum-mechanical case

With time alone choose a two-level Hamiltonian $m\beta$ with
one filled negative level per flavour and copy, $m>0$, and
a source $K$ interchanging the signs. The charged bilinear
$q_u^\dagger K q_d$ can act on the reference only by promoting
the occupied $d$ level to the empty $u$ level. Repeating it
can use each copy only once. The same falling factorial with
$k=1$ follows directly. This particular finite-mode model needs
no short-distance splitting. At zero Hamiltonian there is no
preferred sea from the sign of its energies.

## 5. From local bilinears to neutral states in $3+1$ dimensions

Here we prove Theorem 2 in the actual free Fock realizations.
The issue is whether, even when the moments agree, some
additional neutral states remain invisible. The colour group
is global. We make no claim that commuting covariant Dirac
operators in a fluctuating connection obey the free propagation
identity used below.

### Spacelike extraction on a common domain

The short-distance operations of Section 2 can be performed
in real time. For a unit spacelike $n$ use signature $(+---)$.
The leading contraction is proportional to
$i\not n\beta$ in place of $\gamma_E(n)\beta$. The span for
spacelike $n$ includes the time coefficient and all three
space coefficients. For (6) use a finite signed average with
$$
          \sum w_n=1,\qquad
          \sum w_n n^\mu n^\nu=-g^{\mu\nu}/4 .
$$
For example take $e_1,e_2,e_3$ of weights $3/4,1/4,1/4$
and $(\pm1,\sqrt2,0,0)$ of weights $-1/8$ each.
The Minkowski equations of motion give the same coefficient
in (6). A signed sum is permitted because we take linear
combinations of **vectors** before computing the norm.

We give domain details for the use of these limits inside
longer words. Work on finite-particle vectors with momentum
wavefunctions rapidly decreasing in the weighted $L^2$ sense,
that is, finite norm after every power of the energy.
Consider a normal-ordered product of finitely many free fields
at fixed translates of a common point, smeared in that point
with a smooth compact test. On each particle component it maps
this domain continuously into itself. Indeed its kernel is a
product of bounded on-shell spin factors in $d^3p$ normalization,
polynomial factors for derivatives, phases of modulus one
and the Fourier transform of the test at the sum of created
momenta minus the sum of annihilated ones. The total created
energy is bounded by the absolute transferred energy plus
the total annihilated energy. Arbitrarily high powers of the
former are absorbed by the test and of the latter by the input
vector. Integrating with Cauchy–Schwarz and additional inverse
powers greater than the finite momentum dimension gives the
weighted bounds. Derivatives in any of the translates only add
momentum factors. The same proof works with several independent
test coordinates. The zero-mass spin factors may be chosen
bounded almost everywhere, with no derivatives in momentum
needed.

Thus a Taylor expansion of a smeared normal product in the
displacements is valid on this domain. At fixed nonzero
spacelike split the ordinary product differs from these
normal terms by smooth contractions within the split. It can
be obtained by mollifying the relative coordinate and
approximating the joint test by sums of tensor products.
Taking the inner limits first therefore replaces any one
smeared available bilinear in any fixed word. The other
smeared factors are continuous on the domain, and the number
of particles involved at every finite step is bounded.
Iterating proves that all such word vectors belong to the
closed pion span. This argument concerns approximating vectors.
It does not assume that an arbitrary closed subspace invariant
on a core is invariant under every unbounded closure.

### Using two null segments

Let $x-y$ lie in a compact subset of the open future timelike
cone and take $u=x-z$, $v=z-y$. For a bilocal normal product
use the notation
$$
           L_{xy}(M)=\sum_a :\bar q_a(x) M q_a(y): .
$$
In the full matrix case use arbitrary covariant matrices
$A,B,C$ in local bilinears at $x,z,y$, respectively.
Centre their nested commutator
$[[O_{\beta A}(x),O_{\beta B}(z)],O_{\beta C}(y)]$ by removing
its vacuum expectation. With
$S(u)=\{q(x),\bar q(z)\}$ suppressing the colour delta, the
two terms containing **both** $S(u)$ and $S(v)$ are
$$
    L_{xy}(A S(u) B S(v) C)+
    L_{yx}(C S(-v) B S(-u) A).
    \tag{11}
$$
This is the commutator of even quadratic CAR expressions.
The other two bilocal terms each use $S(\pm(x-y))$ and
just one of the two indicated short legs.

Work away from the vertices of the null cones, with $u^0,v^0>0$.
In four dimensions the scalar causal kernel is, up to convention
for the common nonzero factor, the sum of
$\operatorname{sgn}(u^0)\delta(u^2)$ and
$\operatorname{sgn}(u^0){\bf1}_{u^2>0}$ times a function
smooth at the cone. This follows by the radial wave equation,
with the tail proportional to
$mJ_1(m\sqrt{u^2})/\sqrt{u^2}$. Applying $i\not\partial+m$
gives a leading term proportional to
$\operatorname{sgn}(u^0)\not u\,\delta'(u^2)$, even under
$u\mapsto-u$. The other terms contain at most $\delta(u^2)$
and a locally bounded interior tail.

Use a joint test containing
$$
   u^2 v^2\,\chi(u^2/\epsilon)\chi(v^2/\epsilon)
$$
where $\chi$ is smooth, compactly supported and one near zero.
Also use a smooth cutoff to the future branches, one around
their intersection. In the $\epsilon\downarrow0$ limit only
the two leading null terms in (11) remain. Indeed
$t\delta'(t)=-\delta(t)$ and $t\delta(t)=0$. The two defining
functions have independent gradients in $z$ at the intersection
because $x-y$ is timelike. Use them as two local coordinates.
After the integrations by parts the surviving factors are two
delta measures. Terms missing one singularity have a shrinking
integration in that variable. The kernel $S(x-y)$ is smooth
on this patch. These limits also hold after smearing the
external bilocals on the domain above. In local coordinates
the translated normal product is smooth in the relative
displacements after common translation smearing, and each
coordinate derivative has the same weighted bounds. Compact
partitions of unity then suffice. In particular no ill-defined
product of two coincident light-cone distributions is used.

For the full matrix case choose $B=\not v\not u$ as a smooth
matrix coefficient of the joint test. In the forward term this
gives
$$
             \not u\not v\not u\not v=(x-y)^2\not u\not v
$$
on the intersection. In the reverse term it gives zero from
$\not v^2=\not u^2=0$. The future null intersection measure
is invariant under $u\leftrightarrow v$. Therefore its average
of $\not u\not v$ is $(x-y)^2\,1/2$. Its total measure is a
positive constant, equal to $\pi/2$ for
$d^4z\,\delta^+(u^2)\delta^+(v^2)$ with
$\delta^+(u^2)={\bf1}_{u^0>0}\delta(u^2)$, by the rest-frame
radial integral. Divide by the nonzero smooth factors on the
patch. Varying $A,C$ thus gives every smeared **oriented**
$L_{xy}(M)$ on this open timelike domain. This construction
works even for massless propagation, where the direct interior
anticommutator vanishes.

### The real case

For the massless doublet the table gives exactly the 28
matrices $A$ satisfying $\theta A=-A$ on eight modes, since
$J$ is symmetric. Work now in Hamiltonian slots
$q^\dagger A q$. In the null calculation replace $\not u,\not v$
by $N=\not u\beta$ and $N'=\not v\beta$, tensored with flavour
identity. These have $\theta N=N$, $\theta N'=N'$, and
rank four. Their images $U,V$ are complementary since $N+N'$
is invertible. The forward coefficient in (11) is $A N B N' C$
and the reverse coefficient is its negative $\theta$-transpose.

The forward coefficients span all matrices at each point of
the intersection. To see it, change basis so the symmetric
form is the identity. Then $N,N'$ are symmetric and $A,B,C$
are skew. Restrictions of an alternating form $B$ to
$U\times V$ are arbitrary because $U,V$ are complementary.
It follows that $N B N'$ spans the matrices $u v^T$ for $u\in U$
and $v\in V$. For fixed $u\ne0$, the vectors $A u$ range over
$u^\perp$. As $u$ varies in a space of dimension at least
two these spaces span the whole column space, and the same
holds for $v^T C$. This proves the claim. A nonsingular
minor gives smooth coefficients locally in $x,y,z$. Cover
the compact null intersection by finitely many such patches
and use a partition of unity. The null integrations therefore
give all paired bilocals with matrices $M,-\theta M$ in
the two orientations.

In real components the paired bilocal is precisely
$\sum_{\alpha=1}^{2z}:\zeta_\alpha^\dagger(x) M
\zeta_\alpha(y):$ by (9) with both orientations included.
The same commutator computation applies for an odd number
of real copies. Equivalently first use two real copies and
project onto the second copy's vacuum. Each centred nested
commutator is a sum of independent single-copy terms, proving
the formula per real copy. This explains the unavailable
one-body orientation.

### Exhaustion of the invariant space

The one-particle wavefunctions of the smeared creation parts
of the free fields span densely already in any open spacetime
ball. For example a vector orthogonal to them gives a
positive-frequency distribution vanishing there. Smear spatially
in a smaller ball. Positive-frequency uniqueness continues the
zero in a time interval to all times by the half-plane boundary
value theorem. At each bounded energy cutoff the spatial
Fourier support is then bounded. The resulting spatial function
is analytic and vanishes on the smaller ball, hence everywhere.
Removing the energy cutoff proves the claim.

Take two small balls with one strictly to the timelike future
of the other. The oriented bilocal result and the one-particle
density give all single colour-contracted particle–antiparticle
pairs in the closure. In the real case the same statement is
about two real particles with their orthogonal copy indices
contracted, with the appropriate fermion antisymmetrization.
For a product of $l$ bilocals the highest creation term is
the exterior product of the $l$ pairs. The lower terms are
invariant with fewer excited particles and can be subtracted
by induction. Products are allowed here by the domain and
successive-limit argument, prior to the one-particle density
limit.

Finally the invariant tensors of $U(z)$ on fundamental and
conjugate indices are spanned by pairwise Kronecker contractions,
and those of the full $O(2z)$ on real indices by pairwise
orthogonal contractions. This is the first fundamental theorem
of invariant theory, applied at each finite degree before
antisymmetrizing the external one-particle labels. For background
see [Goodman's lectures on classical invariant theory](https://sites.math.rutgers.edu/~goodman/pub/nuslect.pdf).
A neutral determinant times its conjugate is included by the
alternating sum of pairings. These vectors exhaust the fixed
space. Conversely the sources are invariant under precisely
the group needed for each inclusion, so the closed pion span
cannot be larger. This proves Theorem 2.

For the massless doublet the singlet quark current
$\sum_a:\bar q_a\gamma^\mu q_a:$ is odd under the reflection
of the real copies that implements $\mathcal R$. It has a
nonzero two-point function and is absent from the triplet
span. This is compatible with the
[Wilson result at nonzero spatial spacing](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/pion-algebra/paper.md).
The on-site and Wilson spin terms can explicitly break the
additional symmetry. A chirally broken vacuum is also a
different premise. Interacting colour gauge fields have not
been removed by this proof.

## 6. Interpretation and checks

The numerical multiplicity is not a freely adjustable
coefficient once all the moments in (2) and positivity are
assumed. This is one precise sense in which ultraviolet
consistency can force a quark realization. Even here it
does not identify a unique extension outside the pion
observables. For example $z=3$ gives a compatible free
three-colour realization, with no evidence from (2) for
colour gauge dynamics. Removing the cycle hypothesis breaks
the inference altogether.

When (2) is only a comparison at separated points in a
short-distance limit, Theorems 1 and 2 apply to the free
comparison theory. They do not transfer the free bilocal
equation to the interacting parent at fixed spacetime
scales. In particular the singlet stress of the **fermions**
in (4) and the total stress with a separate ultraviolet
gluon component must be distinguished.

For the spin calculation, `algebra.py` enumerates the
complex span generated by (5) with exact binary Pauli words.
It independently searches for commuting subgroups realizing
the asserted spin ranks through $D=8$. In four dimensions the
doublet gives 28 local matrices at zero mass and 64 at nonzero
mass. In three it gives 16 and 36 in the doubled convention.
The script `contractions.py` sums the two sets of fermion
permutations for reflected powers up to six with equal spin
weights, then checks the two light cones with explicit Dirac
matrices. In the real case the middle, left and full forward
spans in the null calculation have dimensions 16, 32 and 64
respectively. These finite checks illustrate the general
proofs above.
