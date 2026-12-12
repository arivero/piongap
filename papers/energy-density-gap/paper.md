---
title: "The energy-density threshold and the full vacuum mass gap"
subtitle: "A factor-two theorem for a local generator of time translations, with a Wilson Yang–Mills application"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

Let $T_{00}$ be a local energy density whose smeared
charges implement time translations on a cyclic family
of local fields in a relativistic vacuum representation.
Let $M_{00}$ be the lower positive energy edge of its
centred vacuum two-point measure, taking all spatial
momenta. We prove
$$
                     M_{00}/2\ \le\ \Delta\ \le\ M_{00}
$$
for the full mass gap $\Delta$. Both bounds are sharp.
No isolated particle, scattering completeness or cyclicity
of the energy density is assumed. The proof uses a
causal support argument for a matrix element of the
charge commutator.

In each vacuum phase carrying the continued local stress
of the November four-dimensional Wilson Yang–Mills
construction, a strictly positive rate for **one**
centred Euclidean energy-density correlation is therefore
equivalent to a positive physical gap. We give a sufficient
estimate on a single family of bounded Wilson time
differences. **Positivity of the rate for that theory
remains open.** Neither a pole of an arbitrary tensor nor
the stress trace can be substituted in the argument.

## 1. Why a single measurement might suffice

A local field can miss entire sectors. A neutral source
may have zero matrix element to a charged particle.
A product of two charged excitations can still be neutral.
One way to exploit that observation is to construct
separated pairs and prove they lie in the measured space,
as in the [pion history comparison](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/pion-algebra/paper.md#10-detecting-a-gap-even-when-a-single-state-is-invisible).
There the proof uses a symmetry partner and a generation
statement. In a compact pion theory a different
[correlation argument](https://github.com/arivero/piongap/blob/6272365fbc7ac21863ac747589bd30936a9c9f38/lattice/pion-spin/gap.md#8-the-gap-of-the-limiting-field-from-one-local-pion)
proves that one pion attains the full threshold.

The present argument uses the defining action of an energy
density on **all** the local fields. Every excitation with
strictly positive energy has to participate in this action.
Locality constrains the vacuum spectrum that can support
such a commutator. It will suffice to estimate the bottom
of that spectrum, even if the lightest state has no
one-insertion matrix element.

### Assumptions and conclusion

Use spacetime dimension $D=1+d$ with $d\ge1$, signature
$(+,-,\ldots,-)$, and units $\hbar=c=1$. Assume the
following.

* A nontrivial positive-metric vacuum theory has strongly
  continuous translations
  $U(t,\mathbf x)=\exp(iHt-i\mathbf P\cdot\mathbf x)$,
  with joint spectrum in the closed forward cone.
  The joint spectrum is Lorentz invariant and the vacuum
  $\Omega$ is the unique zero-energy direction.
* Compactly smeared local field polynomials $A$ on a common
  invariant domain create a dense set $A\Omega$. Fields
  are tempered with adjoints on that domain and obey
  translation covariance and local commutativity, allowing
  graded locality. We use the usual Wightman distribution
  properties of products. In particular vectors of
  smeared words depend continuously on their Schwartz
  tests. Tests of compact support are sufficient by
  density.
* The Hermitian local field $B=T_{00}-\langle T_{00}\rangle$
  is even and relatively local to this whole family.
  Its spatial charge implements time translations in
  the following sense. For every $A$ as above and real
  $f\in C_c^\infty(\mathbb R)$ with integral one choose
  a smooth spatial cutoff $g$ identically one in a ball
  so large that points outside it at times in
  $\operatorname{supp}f$ are spacelike to all supports
  in $A$. On the word domain the local identity is
$$
              i[B(f\otimes g),A]
                 =\left.\frac{d}{dt}\right|_{0}
                                  U(t)A U(-t).
 \tag{1}
$$
Only its matrix elements on the vacuum are needed.
A simultaneous reversal of the time convention changes
the corresponding signs and has no effect on the result.
There is no assumption that the cutoff charge itself
converges on the vacuum as the ball grows.

Let $d\mu_B(p)$ be the positive tempered two-point
measure, with Fourier convention
$$
          \langle\Omega,B(0) B(x)\Omega\rangle
                      =\int e^{ip\cdot x}\,d\mu_B(p).
$$
This denotes the translation-reduced distribution.
The centring and uniqueness assumption remove the atom
at the origin. Put
$$
   M_{00}=\inf\{p^0:p\in\operatorname{supp}\mu_B\},\qquad
   \Delta=\inf\sigma(H|_{\Omega^\perp}).
$$
Use $+\infty$ temporarily for the edge of a zero measure.
A gapless continuum counts as edge zero even in the
absence of a massless atom.

**Theorem 1.** Under these assumptions the measure is
nonzero and
$$
                   \boxed{\quad \Delta\le M_{00}\le 2\Delta .\quad}
 \tag{2}
$$
The theorem is about the full vacuum space generated
by the specified local fields. An external-charge or
infinite-dressing sector outside this space is a
different representation.

The main step is a special case of the support geometry
underlying the Jost–Lehmann–Dyson method. For related
spectral gap arguments see
[Borchers, *On the Gap in the Spectrum of the Translations*](https://doi.org/10.1007/s00023-002-8609-6).
We give a proof of the particular support statement
needed here. It accommodates a whole compactly smeared
word in the commutator, so its causal cone has finite
thickness.

## 2. A causal support lemma

Write $(t,\mathbf x)$ for spacetime and $(w,\mathbf k)$
for momentum, with Fourier transform against
$e^{-iwt+i\mathbf k\cdot\mathbf x}$.

**Lemma 2.** Suppose a tempered distribution $u$ satisfies
$$
             \operatorname{supp}u\subset
                \{|\mathbf x|\le |t|+R\},\qquad R<\infty .
$$
Suppose also that for some $D_0\ge0$ and $M>2D_0$,
$$
      \widehat u(w,\mathbf k)=0
                   \quad\text{on}\quad D_0-|\mathbf k|<w<M .
 \tag{3}
$$
Then $\widehat u$ vanishes on an open neighbourhood
of $(0,\mathbf0)$.

The coincidence region (3) still allows a backward cone
with tip at positive energy $D_0$. The conclusion removes
a neighbourhood of zero from this possible contribution.
A time-frequency gap without the widening towards
negative frequencies at large spatial momentum would
not give the same geometric argument.

### Step 1. An auxiliary wave equation

Smooth $\widehat u$ by convolution with a compactly
supported approximate identity of radius $\epsilon$
in $|w|+|\mathbf k|$. Denote the result by
$\widehat u_\epsilon$. We may take the inverse Fourier
multiplier $g_\epsilon$ of this convolution to satisfy
for every fixed derivative order
$$
          |\partial^\alpha g_\epsilon(t,\mathbf x)|
                 \le C_{\alpha,\epsilon}
                  \exp[-c_{\alpha,\epsilon}|(t,\mathbf x)|^{2/3}].
 \tag{4}
$$
For an explicit one-dimensional approximate identity
take the distribution of a sum of independent uniforms
on $[-a_j,a_j]$ with $a_j=c j^{-3/2}$. Its Fourier
multiplier is the product of $\sin(a_j y)/(a_j y)$.
At least a constant times $|y|^{2/3}$ factors have
absolute value at most $1/2$ for large $|y|$. For
derivatives of order $l$ divide the factors into $l+1$
arithmetic subsequences. Each subproduct has the same
type of decay and all its derivatives are bounded by
compact support of the corresponding measure. At least
one factor in the product rule is undifferentiated.
Fourier inversion yields a smooth compact density.
Take tensor products and rescale to the required size.

Introduce one extra real variable $s$ and set
$$
     V_\epsilon(w,\mathbf k,s)=
      \mathcal F_{t,\mathbf x}\!
       \left[u\,g_\epsilon
         \cos\!\left(s\sqrt{t^2-|\mathbf x|^2}\right)\right]
                      (w,\mathbf k).
 \tag{5}
$$
The cosine is defined by its entire series in the
squared interval, including negative values. On the
support of $u$ and a fixed slightly larger cone,
the negative part of $t^2-|\mathbf x|^2$ is at most
$C_R(1+|t|)$. For bounded $s$ the growth of the cosine
and all fixed derivatives is bounded by a polynomial
times $\exp(C_{R,s}\sqrt{1+|t|})$. To see this, use
the entire series near squared interval zero, and
differentiate the trigonometric or hyperbolic functions
away from zero. Insert a smooth cutoff equal to one
on a neighbourhood of the support of $u$ and zero
outside the larger cone. It can be chosen as a smooth
function of $\sqrt{1+|\mathbf x|^2}-\sqrt{1+t^2}$
with bounded derivatives. By (4) the resulting multiplier
against $u$ is Schwartz, including after any polynomial
factor and each fixed number of $s$ derivatives.
Thus (5) is a smooth function. The cone thickness is
why rapid decrease by arbitrary powers alone was not
used for this step.

Differentiation gives
$$
       (\partial_w^2-\Delta_{\mathbf k}-\partial_s^2)
                                  V_\epsilon=0,\qquad
       V_\epsilon|_{s=0}=\widehat u_\epsilon,\qquad
       \partial_s V_\epsilon|_{s=0}=0 .
 \tag{6}
$$
In this wave equation **energy is the time variable**.
The hypersurface $s=0$ is noncharacteristic.
Fix $D_1>D_0$ and $M_1<M$ with $2D_1<M_1$.
At every point of
$$
     s=0,\qquad D_1-|\mathbf k|<w<M_1
 \tag{7}
$$
both data vanish for all sufficiently small $\epsilon$,
by (3). The solution vanishes near each such point by
[Holmgren–John uniqueness, Theorem 1.6](https://www.ljll.fr/~laurent/papiers/UC-waves-CIRM-course.pdf#page=6).
Indeed set it equal to zero on one side of the plane.
The two zero Cauchy data ensure the extension still
solves the wave equation locally. Apply uniqueness and
repeat from the other side. The equation has constant
analytic coefficients.

### Step 2. Propagation from a timelike segment

A smooth wave solution vanishing in a neighbourhood
of a compact timelike straight segment vanishes in
the open double cone with those endpoints. Here and
below a double cone is the intersection of the timelike
future of the earlier endpoint with the timelike past
of the later one. To verify the assertion change Lorentz
coordinates for (6) to make the segment vertical, from
$w_-$ to $w_+$ at spatial origin. Compactness supplies
a thin cylinder of zero values. Take spherical harmonics
in the $n=d+1$ spatial variables $(\mathbf k,s)$.
Each radial coefficient $F_l$ of degree $l$ satisfies
$$
    \partial_r^2 F_l-\partial_w^2 F_l
        +\frac{n-1}{r}\partial_r F_l
          -\frac{l(l+n-2)}{r^2}F_l=0 .
$$
At a small positive $r_0$ inside the cylinder both the
coefficient and its radial derivative vanish on the
segment's time interval. View $r$ as evolution time.
The lower-order coefficients are bounded on compact
intervals away from $r=0$. Finite propagation speed one
in this one-dimensional wave equation gives zero for
$r-r_0<\min(w-w_-,w_+-w)$ with $r\ge r_0$.
This also follows by the energy inequality on that
triangle, adding $|F_l|^2$ to the derivative energy and
applying Grönwall's inequality. Completeness of the
harmonics proves the assertion. This argument uses
$d\ge1$.

### Step 3. Recovering a full Cauchy ball

Choose
$$
       D_1<D_2<W<M_2/2<M_1/2 .
$$
Take any spatial unit vector $\mathbf e$, a large $P>0$,
and the two straight segments joining
$$
       A_\pm=(D_2-P,\ \pm P\mathbf e,\ 0)
                   \quad\text{to}\quad B_*=(M_2,\mathbf0,0) .
$$
Both are timelike and entirely within (7). Indeed along
each one, $w+|\mathbf k|$ is between $D_2$ and $M_2$,
and $w\le M_2$. Hence Step 2 gives zero on both open
double cones. At the wave time $w=W$ their union contains
the closed ball
$$
                           |\mathbf k|^2+s^2\le W^2 .
$$
For any point of the ball its distance from the spatial
part of $B_*$ is less than $M_2-W$. Choose the sign of
$A_\pm$ for which $\pm\mathbf k\cdot\mathbf e\ge0$.
The distance from its spatial part is at most
$\sqrt{P^2+W^2}$. This is strictly less than
$P+W-D_2$ for a sufficiently large fixed $P$.

![The strip of zero Fourier data contains two timelike segments. At wave time $W$ the two future cones cover the required ball, which lies inside the past of the common endpoint. The drawing shows one momentum direction and the extra coordinate.](support.png)

The open double cones are fixed independently of the
smoothing. They therefore contain a neighbourhood of the
closed ball with a fixed positive margin. Both the solution
and its $w$ derivative vanish there. Ordinary finite
propagation for (6) backwards from $w=W$ now gives zero
on a fixed neighbourhood of the origin in the extended
space. Restrict to $s=0$ and remove the smoothing in
distributions. This proves Lemma 2. $\square$


## 3. Proof of the threshold theorem

The inequality $\Delta\le M_{00}$ follows from the
spectral theorem on the vectors $B(f)\Omega$ orthogonal
to the vacuum. We prove the reverse comparison including
continuous spectrum.

Fix $0<M<M_{00}$ and any compact joint spectral set
$K$ in
$$
      0<p^0,\qquad p^0+|\mathbf p|\le D_0<M/2 .
 \tag{8}
$$
We will show that the joint spectral projection $E(K)$
is zero. For any $\psi$ in its range and a compactly
smeared local polynomial $A$ put
$$
 \begin{split}
     u(x)&=\langle\psi,[B(x),A]\Omega\rangle=F(x)-G(x),\\
     F(x)&=\langle\psi,B(x)A\Omega\rangle,\qquad
     G(x)=\langle\psi,A B(x)\Omega\rangle .
 \end{split}
 \tag{9}
$$
The fields act on the vacuum word domain. The bra $\psi$
is an arbitrary Hilbert vector in the spectral subspace.
No action of an unbounded local field on $\psi$ is assumed.

**Causality.** Since the supports in $A$ are compact
and $B$ is local and even, $u(t,\mathbf x)$ vanishes
when $|\mathbf x|>|t|+R_A$ for some finite $R_A$.

**The two frequency supports.** The Fourier support of
$G$ is contained in the support of the vacuum field
$B(x)\Omega$, and hence in $w\ge M$. Indeed smearing
$B(x)\Omega$ to the zero vector also gives zero after
applying $A$ to this vector.

For $F$, the energy and momentum transferred by $B$ lie in
$K-\overline V_+$, where $\overline V_+$ is the closed
forward cone. To see the signs explicitly translate the
whole polynomial $A$ by $y$ and consider
$$
      \langle\psi,B(x)A(y)\Omega\rangle,\qquad
                A(y)=U(y)A U(-y).
$$
Use Fourier variables $k$ for $x$ and $l$ for $y$.
Translation of both insertions gives $k+l\in K$, and
translation of the suffix $A(y)\Omega$ gives
$l\in\overline V_+$. For the latter assertion one
may first test the bra on the common domain and move
the adjoint of the smeared $B$ to the left. The zero
matrix element for forbidden suffix support then extends
to any bra by density, since the smeared vector on the
right has finite norm. For the former assertion use
joint translation covariance directly. The smeared
$A(y)$ depends smoothly on $y$ as a translated test
polynomial. Thus the support conclusion in the $x$
variable persists at $y=0$. Equivalently test $x$ first
off $K-\overline V_+$ and use vanishing for all $y$.
This difference set is closed since $K$ is compact.

For every $k=p-l$ in this set,
$$
            k^0+|\mathbf k|\le
           p^0+|\mathbf p|-(l^0-|\mathbf l|)\le D_0 .
$$
Thus the commutator satisfies exactly (3).
By Lemma 2 its Fourier transform vanishes near the origin.

**The charge cannot act on $K$.** The spatial integral
$I(t)=\int u(t,\mathbf x)\,d^d\mathbf x$ is a well-defined
tempered distribution. Use a smooth cutoff equal to one
on the thickened cone and zero outside a slightly larger
one as in Section 2. Multiplying it by a Schwartz time
test gives a Schwartz spacetime test. For a compact time
test it agrees on the support of $u$ with a sufficiently
large fixed spatial cutoff. Equation (1) on the vacuum
therefore gives
$$
                  I(t)=\langle\psi,H A\Omega\rangle
                          \quad\text{as a constant distribution}.
 \tag{10}
$$
The identity for real tests of integral one extends to
every test by linearity and continuity. The derivative
of the translated polynomial exists on the vacuum by
differentiating its compact smearings.

On the other hand take a Schwartz time test $f$ of
integral one with frequency support sufficiently near
zero. Choose a spatial Schwartz function $g$ with $g(0)=1$
and compact Fourier support. For all sufficiently large
$L$ the pairing of $u$ with $f(t)g(\mathbf x/L)$ is
zero by the open Fourier neighbourhood given by Lemma 2.
Inserting the same cone cutoff, these tests converge
in Schwartz topology to $f(t)$ times that cutoff.
Indeed on its support $|\mathbf x|\le |t|+C$, so
the Schwartz tails follow from the time test alone,
and on bounded sets every fixed derivative converges.
Consequently $I(f)=0$. This proof does not interchange
a noncompact time smear with the local charge identity
at fixed spatial radius.

Thus $\langle H\psi,A\Omega\rangle=0$ for every such $A$,
using that $\psi$ has bounded energy. Density gives
$H\psi=0$, so (8) gives $\psi=0$.

**Moving to the lowest energy.** If the spectrum had
a positive energy below $M/2$, there would be a nonzero
joint spectral point in that interval. One can first
restrict to a compact energy subinterval, which bounds
the spatial momentum by the cone condition. For a
timelike point boost to rest, where the energy is
no larger and the momentum vanishes. For a nonzero
lightlike point a boost can reduce the energy and
momentum together by any fixed factor. Lorentz invariance
of the joint spectrum therefore gives a point strictly
inside the region (8) for some $D_0<M/2$. A small
compact neighbourhood would have a nonzero projection,
contradicting the preceding result.

We have proved $\Delta\ge M/2$ for every $M<M_{00}$.
If $M_{00}=+\infty$ the excited space must be zero,
contrary to nontriviality. If $M_{00}=0$ the elementary
upper bound on $\Delta$ suffices. This proves Theorem 1.
$\square$

### Sharpness and the scope of the generator condition

For a free real massive scalar field of mass $m>0$ the
normal-ordered energy density is quadratic. Its action on
the vacuum has two-particle threshold $2m$ and the theory
has gap $m$. For example, apart from normalization its
two-creation coefficient at spatial momenta $\mathbf p,\mathbf q$
contains
$$
   m^2-E_{\mathbf p}E_{\mathbf q}-\mathbf p\cdot\mathbf q,
               \qquad E_{\mathbf p}=\sqrt{m^2+|\mathbf p|^2}.
$$
It vanishes at total spatial momentum zero but is nonzero
for arbitrarily small equal nonzero momenta. This realizes
$M_{00}=2\Delta$.

Restrict the same theory to the even local fields and
their vacuum space. All energy-density correlations stay
unchanged. Even products of smeared free fields generate
the even Fock subspace, where the gap is $2m$. The local
charge still implements translations on that family.
This realizes $M_{00}=\Delta$. Even complete knowledge
of these stress correlations cannot in general distinguish
the two values of the full gap. It can decide **positivity**.

An unrelated massive tensor field can be tensored with a
decoupled massless field without changing its own vacuum
correlations. Its charge would fail (1) on the added field.
For the **total** physical stress one must add the other
sector's stress. A massless free Maxwell field in four
dimensions is especially instructive. It leaves the total
stress trace unchanged in flat space but contributes a
gapless energy-density continuum. See the [trace
comparison and its countertests](https://github.com/arivero/piongap/blob/40601215923a5bc1b3222ea5c10cae5e7a2f8627/glue-trace-matching.md).
Neither of these examples gives a second Yang–Mills
construction. They identify which Ward identity and
which component are necessary for the inference.


## 4. A single Euclidean correlation

Write the time-energy marginal of $d\mu_B$ as $d\nu(E)$.
For $t>0$ define
$$
     C_{00}(t)=\int e^{-tE}\,d\nu(E).
 \tag{11}
$$
This is the connected Euclidean correlation of the
energy density at **zero spatial separation**, with the
appropriate continuation of the two time indices.
The spectral measure is positive. Temperedness and cone
support make the integral finite for positive $t$ even
when the point variance is infinite. No extension of a
Euclidean distribution to coincident spacetime points
is involved. One can equivalently insert a fixed
nonvanishing Gaussian momentum multiplier or start at a
positive time offset.

For every fixed $\tau>0$,
$$
      M_{00}=\lim_{t\to\infty}
             -\frac{\log C_{00}(t)}t
          =-\frac1\tau\log\lim_{t\to\infty}
                       \frac{C_{00}(t+\tau)}{C_{00}(t)} .
 \tag{12}
$$
Indeed $e^{-t_0 E}d\nu(E)$ is a finite measure with
unchanged support for any $t_0>0$. Bound the Laplace
integral below by the weight of an arbitrarily short
interval at the spectral bottom times the fastest
exponential in that interval. The upper bound uses the
whole mass and the slowest allowed exponential.
Monotonicity of the ratios by Cauchy–Schwarz gives
the second equality.

Consequently any of the following is **equivalent** to
$\Delta>0$ under Theorem 1.

* For some $\mu>0$ and some $t_0>0$,
  $\int_{t_0}^\infty e^{\mu t}C_{00}(t)\,dt<\infty$.
* For $a_n=\int_0^\infty t^{2n}C_{00}(t+t_0)\,dt/(2n)!$,
  all the moments exist and their ratios $a_{n+1}/a_n$
  have one finite upper bound.
* At some fixed time increment $\tau>0$ the supremum
  of $C_{00}(t+\tau)/C_{00}(t)$ for $t\ge t_0$ is
  less than one.

The supremum of the moment ratios in the second test
is $M_{00}^{-2}$ by Tonelli and the root test for the
inverse-energy moments. In the first test convergence
at $\mu$ gives $\Delta\ge\mu/2$. These tests need no
control of overlaps of a chosen trial basis with
individual eigenvectors.

One should **retain spatial momenta** in (11). The exact
zero-spatial-momentum insertion of the energy density is
related to the total Hamiltonian. For positive energy,
conservation sets its vacuum transition amplitude at rest
to zero. Small nonzero momenta can carry the full threshold
information even when the value at rest vanishes.
The free example makes this distinction explicit.

### A stronger polynomial starting estimate in four dimensions

If the energy density belongs to a covariant conserved
symmetric stress tensor in four dimensions, its two-point
measure can be written
$$
        d\mu_B(p)=|\mathbf p|^4\,d\Omega_s(p)\,d\sigma(s),
              \qquad d\Omega_s=\frac{d^3\mathbf p}{2p^0},
             \quad p^0=\sqrt{|\mathbf p|^2+s}.
 \tag{13}
$$
The product notation includes integration over $s\ge0$.
Here $d\sigma$ is positive, finite on compact intervals
including zero, and may initially have an atom at zero.
Numerical Fourier constants are absorbed in $\sigma$.
No scale invariance is used.

For details take the positive matrix measure of all
centred tensor components and disintegrate in $s=p^2$.
For example use the pushforward of its trace against a
strictly positive rapid weight as the scalar base measure.
The resulting locally finite matrix measures on each
nonzero mass orbit transform covariantly for almost every
$s$. One may first impose the transformation on a countable
dense subgroup and a countable dense set of compact tests,
then use continuity. An equivariant measure on such an
orbit has a smooth equivariant matrix density relative
to the invariant shell measure. To see it average its
covariance identity against a smooth compact probability
density on the proper orthochronous Lorentz group.
The pushforward by the action of that smooth density,
with the smooth matrix factors, has a smooth kernel on
the orbit by transitivity and the submersion theorem.
The average equals the original matrix measure. This
argument applies on the punctured null cone as well.
There is no atom at the missing vertex by centring.

At positive $s$ go to rest. Conservation kills each component
with a time index at rest. After a boost the $00$ entry
of the tensor is the double contraction of the spatial
tensor with a vector of length $|\mathbf p|/\sqrt{s}$.
Its squared amplitude is $|\mathbf p|^4/s^2$ times a
nonnegative rest reading independent of direction by
rotations. At a null momentum along the third axis,
conservation relates the third row and column to the time
row and column up to signs. A boost taking $(1,0,0,1)$
to $(r,0,0,r)$ therefore multiplies the $00$ amplitude by
$r^2$ and its squared norm by $r^4$. This proves (13)
including the possible null contribution. Finiteness of
$\sigma$ near zero follows by integrating on a compact
spatial momentum annulus away from zero, where the shell
integral of $|\mathbf p|^4$ is bounded below uniformly
for bounded $s$.

Radial integration now yields
$$
 \begin{split}
 C_{00}(t)
      &=2\pi\int_0^\infty e^{-tE}
               \int_{[0,E^2]}(E^2-s)^{5/2}\,d\sigma(s)\,dE,\\
 t^6 C_{00}(t)
      &=2\pi\int_0^\infty e^{-z}
               \int_{[0,z^2/t^2]}(z^2-t^2s)^{5/2}\,d\sigma(s)\,dz .
 \end{split}
 \tag{14}
$$
The second quantity decreases to $240\pi\,\sigma(\{0\})$
by dominated convergence starting at any $t_0>0$.
Thus we have $C_{00}(t)=O(t^{-6})$. This conclusion does
not require a spectral gap. In the conventions of (13),
$M_{00}^2=\inf\operatorname{supp}\sigma$. Any positive
amount of weight below a given squared energy contributes
at energies arbitrarily close above the corresponding
mass.

For instance if $d\sigma=s^\alpha ds$ near zero with
$\alpha>-1$, the low-energy part of (14) decays as a
positive constant times $t^{-8-2\alpha}$. This spectral
test has no gap however high the chosen power. The example
is a statement about (13)–(14), without asserting that such
a density alone defines an implementing stress tensor.

### An estimate at successive doubled times would suffice

Let $C=C_{00}$. A possible target using only two-point
readings is
$$
               C(2t)\le A t^p C(t)^2,\qquad 0\le p<6,
 \tag{15}
$$
on the sufficiently late part of a dyadic sequence in
fixed reference units. The [doubling calculation](https://github.com/arivero/piongap/blob/5a58ac990a67fcc2ce1ab37ab16b0ab41a72c1e7/papers/ym-gap/paper.md#a-sufficient-estimate-without-choosing-a-trial-mass)
and (2) give, at any starting time $T$ in that tail,
$$
         \Delta\ge\frac1{2T}
                      \log\frac1{2^p A T^p C(T)} .
 \tag{16}
$$
For clarity take logarithms of (15), divide by $2t$
and iterate. The sum of the losses is
$T^{-1}\log(2^p A T^p)$, using
$\sum_{j\ge0}2^{-j-1}=\sum_{j\ge0}j2^{-j-1}=1$.
Equation (14) makes (16) positive at some sufficiently
large starting time. The same holds for $p=6$ if
$\sigma(\{0\})=0$ has been proved separately.

This is a sufficient inequality in the **reverse** direction
from ordinary log convexity. A gapped spectrum with extremely
small weight near its edge need not satisfy this particular
polynomial comparison. The tests following (12) are
equivalences without an edge regularity hypothesis.


## 5. Application to the Wilson Yang–Mills construction

Here is the precise use of external results. We work
in one of the constructed pure-gauge vacuum phases.
We use its physical Wightman theory, rather than a
gauge potential on an indefinite state space.
The argument in Sections 2–3 is a further mathematical
deduction. It is not part of the released formal proof.

* The [Wightman assumptions](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Wightman.lean#L226-L278)
  and [the word domain](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Wightman.lean#L85-L108)
  give the spectral, local and cyclic properties. Each
  phase is identified with its continued fields and stress
  in [Phases and PhaseSource](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/VacuumReconstruction.lean#L92-L150).
* The crucial hypothesis (1) is the time-translation
  specialization of
  [ContinuedStress.implements](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/VacuumReconstruction.lean#L52-L88).
  Take the Lorentz path constant at the identity, the
  affine generator a unit time translation, and the
  spatial cutoff one on the specified causal ball.
  The identity on products follows by derivation with
  one common cutoff. In the
  [combined manuscript, Proposition 46.4 and (46.14)](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=396)
  the cutoff refers to the localization of the charge.
  A global charge acting on the vacuum by a norm limit
  is unnecessary.
* Time is the last Euclidean coordinate. By the
  [continuation factors](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/VacuumReconstruction.lean#L32-L38)
  the time-time factor is $-(-i)^2=1$. At distinct
  Euclidean times the correlation (11) is therefore
  the reading of the continued $T^E_{44}$ in that
  phase with the constant part removed.

**Corollary 3.** In this representation set
$$
     C(t)=
       \langle T^E_{44}(t,\mathbf0)T^E_{44}(0,\mathbf0)\rangle
                                       -\langle T^E_{44}\rangle^2 .
$$
For each $\tau>0$ put
$q_*=\sup_{t\ge t_0}C(t+\tau)/C(t)$ for fixed $t_0>0$.
Then a positive full physical mass gap is equivalent to
$q_*<1$, and
$$
     -\frac{\log q_*}{2\tau}\ \le\ \Delta\
                              \le -\frac{\log q_*}{\tau}.
 \tag{17}
$$
This criterion uses a single field with a specific action
on the entire field hierarchy. It requires the complete
tail of one correlation. A finite list of masses or a
one-time ratio does not estimate the supremum from above.

The same abstract proof applies to a matter theory with
the local implementing identity for its **total** stress
including the matter part. For a proposed application it
is necessary to verify the real-time identity (1) on its
own field domain. A Euclidean trace estimate, or an axial
mass normalization for a pion density, does not by itself
verify this premise.

### A sufficient estimate with one type of lattice insertion

The [Wilson estimates of Sections 3–5 of the companion paper](https://github.com/arivero/piongap/blob/5a58ac990a67fcc2ce1ab37ab16b0ab41a72c1e7/papers/ym-gap/paper.md#3-a-locality-estimate-for-configuration-space-derivatives)
can now be restricted to the energy density. We describe
the quantifiers because a single fixed raw plaquette
or the time integral of the Hamiltonian would be an
incorrect substitution.

Take the same Wilson history with pure $SU(N)$ fundamental
links, action $\beta\sum_p(1-\operatorname{Re}\operatorname{tr}
U_p/N)$ and metric $-\operatorname{tr}(XY)$.
Take the real reflection-even $T^E_{44}$ and its bounded
representatives $P_{k,a,R}$ from
[Lemma 33.1 of the construction](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=336).
Fix an allowed physical grid and enough initial time
padding for separated pairs. For $u$ a fixed physical
translation with $u/2$ on the grid, put
$D_k=P_{k,a,R}-\tau_u P_{k,a,R}$.
Let $A=d_\omega^*d$ be the nonnegative scalar
configuration-space generator on the finite periodic
Wilson probability space. Suppose there is one $c>0$
such that for each sufficiently large **fixed** $k$,
$$
       \limsup_R\limsup_a
             \|\mathbf1_{(0,c\beta a^2)}(A)D_k\|_2^2=0 ,
 \tag{18}
$$
along the stated ordered tails. No corresponding bound
on other field labels is required for this implication.

Then on each vacuum phase recovered from that history,
$$
                     \Delta\ge \frac14\sqrt{cN/6}.
 \tag{19}
$$
Indeed the proof of the companion Theorem 2 before its
last density step shows that the spectral measure of
the **one padded insertion** on positive energies has
lower edge at least $\frac12\sqrt{cN/6}$. Here is the
mechanism. The weighted inverse estimate gives exponential
decay of its reflected time differences at each fixed
approximation level after the ordered limits. Positivity
of the Hankel matrices in integer grid delays translates
the rate into a finite-time contraction without the
level-dependent prefactor. One can then remove the
approximation, using (33.1) for the real, reflection-even
label. Averaged positive measures with the time difference
filter exclude an open interval in each phase by
continuity and full support of the phase measure.
The padding contributes $e^{-2dE}$ and the difference
contributes $(1-e^{-uE})^2$ to the measure. Neither
vanishes on any finite strictly positive energy.
This gives the lower bound on $M_{00}$. Use (2) in
place of a density assumption for $T_{00}$ to obtain
(19).

Likewise the restricted alternating-slice estimate (24)
in that paper for these same increments, at physical
spacing $h$ with $u=2h$, would suffice and give the
lower bound $\operatorname{arcosh}(1/q)/(2h)$.
The original whole-family sufficient estimates give
stronger constants if available. The improvement here
is the reduction to **one** label, including its
specified normalization, approximations and time shifts.

### What remains

The continuum field construction and its local translation
law give the equivalence in (17). Establishing a nonzero
lower threshold of that particular correlation is the
remaining infrared problem. Estimate (18) and the
alternating-slice condition are sufficient approaches,
and the doubling inequality (15) is a direct long-distance
target. We have not proved any of those estimates on the
four-dimensional continuum Wilson trajectory.


## 6. What a pion theory would have to recover

### From the Euclidean translation flux to the local charge

For clarity we describe the matter-theory hypotheses
separately. In the [massive six-flavour target](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Physics.lean#L136-L177)
the total stress is even and conserved, and the Ward
normalization is written as a Euclidean flux around a
single insertion. The [graded field reconstruction](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Wightman.lean#L81-L151)
selects a vacuum. A separated Euclidean flux and the
real-time commutator (1) are different statements.

For the reconstructed theory of
[Theorem 113.1, pp. 919–921](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=919)
one can make the time-translation passage by the
following specialization of the argument of
[Section 46.7, pp. 396–399](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=396).
The analytic inputs used here are the ordered tubes,
common analytic continuations at spacelike exchange with
strict spectator heights, and successive tempered partial
boundaries established in the construction of Theorem
113.1. We use this manuscript-level argument for the
graded extension, separately from the explicit pure-gauge
field in the formal statement.

Fix an insertion $A$ at relative position zero. Put the
stress next to it in either order. Keep the remaining
fields at strictly separated imaginary times, with the
prefix below and the suffix above those two insertions.
Let $F_\pm(z)$ be the two ordered analytic correlations
of the time-time component integrated with a spatial
function $g$ equal to one on a ball. The variable $z$
is the relative complex time of the stress, with imaginary
part respectively positive and negative. Use a real
interval short enough that the support of $\nabla g$
is spacelike from the origin throughout it. On each side,
conservation expresses $\partial_z F_\pm$ as an integral
of the space-time components against spatial derivatives
of $g$, with the same continuation factors. The two
derivatives extend across this interval as one analytic
function. This is exactly where even parity of the stress
is used. No sign is picked up on exchanging it with a
fermionic field. Local primitives now show that the
difference of the continued $F_\pm$ is constant there.

Evaluate the constant first at imaginary spectator times.
In the Euclidean Ward identity use the cutoff
$g(\mathbf x)\chi(t_E/\epsilon)$ with $\chi$ one near
zero and compactly supported. The spatial derivative
terms vanish as $\epsilon\to0$ by regularity on the
spacelike collar. The two terms with the derivative
of $\chi$ give the difference of the two analytic
primitives at zero, with the Euclidean ordering signs.
The Ward identity identifies that difference with the
Euclidean time derivative of $A$ in the spectator
correlation. Continue the spectator times in their
ordered domain. Pair first against a test in the
small real interval, taking the partial boundary for
the relative time of the adjacent pair. Then take the
remaining gaps to zero. The joint tempered partial
boundary property gives exactly the corresponding
difference of real-time word distributions. This
avoids restricting a field product to coincident real
times. With $z=t+i t_E$ the derivative continuation and
the order of the commutator give (1).

Translate the origin back to the support of the compact
test for $A$, using a single sufficiently large ball and
a time interval containing all required relative times.
The same reasoning applies to every prefix and suffix
on the common domain. Integrate in the insertion test
and use the product rule with the same cutoff for each
factor. Thus (1) holds for the total stress with these
reconstruction inputs. The proof of (2) is unchanged,
including on the states created by odd local fields.
This conclusion uses no degeneracy of flavour masses.
It does not replace the pure-gauge measure by a measure
with a determinant.

### A smaller matching obligation than full state equivalence

Work now in any one qualifying vacuum theory. Let
$\mathcal H_\pi$ be the closed vacuum span of histories
of a proposed adjoint-closed pion family, allowing time
translation. It is reducing for the time evolution. Write
$P_\pi$ for the projection and $\Delta_\pi$ for the gap
seen in this space after removing the ground state. Let
$v_B$ be the energy-density vector prepared at a fixed
positive Euclidean depth $d$. Its measure is
$e^{-2dE}d\nu(E)$. It can be defined by first smoothing
in space and taking the point limit at fixed depth, by
cone support and temperedness.

**Corollary 4.** Suppose for some $E_*>0$ and every open
interval $I\subset(0,E_*)$,
$$
        \mathbf1_I(H)v_B\ne0
            \quad\Longrightarrow\quad
        \mathbf1_I(H)P_\pi v_B\ne0 .
 \tag{20}
$$
Then
$$
      \boxed{\quad \tfrac12\min(\Delta_\pi,E_*)
                                     \le\Delta\le\Delta_\pi .\quad}
 \tag{21}
$$
Indeed below both $\Delta_\pi$ and $E_*$ the conclusion of
(20) is impossible. This forces the same open band to be
absent from the energy-density measure. Apply (2).
No lower bound on the overlap fraction is needed for
this exact implication. A uniform lower bound would help
a quantitative approximation.

A sufficient condition for (20) is that
$\mathbf1_{(0,E_*)}(H)v_B$ belongs to the pion space.
In particular recovering that **one** vector by convergent
pion products in the reflected norm is enough. An even
weaker condition for (21) is that every interval in (20)
with positive energy-density weight has some nonzero
pion spectral projection, possibly orthogonal to that
particular vector. A single overlap somewhere in a broad
band does not give the interval-by-interval condition.

For an autonomous pion action the gap in (21) can be taken
from that action only after matching the relevant histories
to the microscopic pion measurements. This identifies a
different task from reconstructing all the gauge-theory
states. The [plane scalar reconstruction](https://github.com/arivero/piongap/blob/40601215923a5bc1b3222ea5c10cae5e7a2f8627/papers/longitudinal-pion/paper.md)
is an example of a successful local recovery in a bosonic
theory. In the [six-flavour short-distance comparison](https://github.com/arivero/piongap/blob/d81c074c554cc922e1f964c7a0314513593062aa/papers/pion-uv/paper.md)
taking a common ultraviolet limit first loses a gluonic
part of the shear. This is neither a proof nor a disproof
of (20) for the total energy density at fixed physical
depth. That matching problem and a positive rate remain
open.
