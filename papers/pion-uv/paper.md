---
title: "Can a pion theory exist in the ultraviolet?"
subtitle: "What follows from quark existence, what requires a gap, and a four-dimensional stress test"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

A collection of pion fields can define a positive, local continuum
theory at arbitrarily short distances. This follows by restriction
from a quark theory containing those fields. It requires no mass
gap. The converse needs more information than the existence of
a bosonic theory. We separate this question from the removal of
the cutoff in a proposed pion action.

For the specified six-flavour construction we identify the
short-distance comparison line of each off-diagonal pseudoscalar.
An alternating four-point function has a connected part tending
to $1/162$ of the adjacent two-point product. In the limiting
reflected inner product, the best squared projection of a total
spatial shear onto the span of pion products is exactly $9/17$.
A missing gluonic contribution accounts for the other $8/17$.
This result takes the common short-distance limit **before**
closing the span. We give a separate two-scale calculation in
which logarithmic operator mixing can recover the missing direction.
That calculation has extra dynamical hypotheses.

## 1. Four different postulates

Fix the spacetime dimension $D$, the vacuum, field labels, adjoints,
normalizations and any sectors to be compared. A change of these
data can change the answer. Here “pion” may mean a specified
renormalized pseudoscalar density, even when it has no particle pole.
We use the following statements.

* **Quark theory.** A microscopic gauge theory has a continuum
  realization containing specified gauge-invariant meson fields.
  This says nothing by itself about asymptotic coloured particles.
* **Pion theory in the ultraviolet.** A proposed set of all
  pion moments defines a local positive-energy theory, including
  positivity on arbitrary words, covariance, a vacuum and
  short-distance distributions. The fields are defined at all
  physical resolutions. For a proposed action there is the
  additional task of deriving those moments from that action
  as its regulator is removed.
* **Equivalence.** The pion moments agree with those of the
  quark observables under a specified dictionary. For equivalence
  to a whole sector the mapped words must also be total there.
  To identify the local nets one needs a local dictionary in
  both directions, beyond a unitary identification of global
  state spaces.
* **Mass gap.** The positive excitation spectrum has infimum
  bounded away from zero in a stated space. This is a question
  about large separations. Existence of a sharp pion of mass
  $m_\pi$ requires an atom on its mass shell, and identifying
  it with the lowest excitation requires another comparison.

The strong extra postulate is that an independently specified
pion theory exists in the ultraviolet **and** realizes the desired
matching. If an action is intended, the list of counterterms,
their limiting prescription, the observables and any additional
sectors are part of the proposal. A few terms of a classical
action do not specify this postulate.

### The forward implication is a theorem

Let $P$ be an adjoint-closed, covariant family of even fields
of an existing Wightman theory. Include all their translates.
Use the algebraic domain of smeared words applied to $\Omega$
and take its Hilbert closure $\mathcal H_P$. The domain is
invariant under those fields. Vacuum moments on it inherit
temperateness, locality, positivity and covariance. The
translation representation restricts to the closed invariant
space, hence inherits the spectral condition. Uniqueness of the
translation-invariant vacuum passes to the subspace if it holds
in the parent. Cyclicity holds by construction. A derivative field
is just another allowed smearing. No pointwise products of
distributions have been required.

If a separate pion theory supplies the same moments, the word
map preserves inner products, descends through the null vectors
and completes to a unitary onto $\mathcal H_P$ when the pion
vacuum is cyclic. It intertwines translations. Thus the gap
and the spectral measures of the matched fields agree **there**,
including the case of zero gap. For a band the same conclusion
needs identification of both the dynamics and the corresponding
spectral projections. Equality of two-point functions alone can
miss the full connected four-point function, as in the
[scalar and Dirac example](https://github.com/arivero/piongap/blob/659813737cb0aac541992cae4bbfc65842acb0b3/papers/field-matching-counterexample/paper.pdf).

A baryon field with nonzero baryon number cannot be produced by
net-neutral words in a charge-preserving vacuum. Nor does an
unseen massless sector spoil positivity of the pion moments.
Tensoring with a decoupled sector leaves all those moments fixed
and can lower the global gap to zero. Conversely, in a specified
infinite-volume theory the neutral sector can constrain charged
energies by forming distant charge-conjugate pairs. Under the
generation, clustering and reversal hypotheses in
[Theorem 4 of the spatial Wilson calculation](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/pion-algebra/paper.md#10-detecting-a-gap-even-when-a-single-state-is-invisible)
one has $\Delta_P/2\le\Delta_{\rm loc}\le\Delta_P$. This
**uses** a rate of decay. The restriction proof does not supply
one.

### A gap gives no ultraviolet estimate

For each cutoff $N$ take a positive sum of independent scalar
fields with masses $m_n=n$ and squared coefficients
$\exp(\sqrt n)$, $1\le n\le N$. All these local generalized
free theories have gap one and the first pole has a fixed residue.
Each Euclidean two-point function has a finite limit at every
positive separation. Nevertheless the spectral measure has
faster than polynomial growth. Already a bounded spatial momentum
ball on the $n$-th shell has weight bounded below by
$C\exp(\sqrt n)/n$ for $D\ge2$. A positive tempered measure must
be integrable against some inverse polynomial. Thus there is no
tempered limit in this normalization. In quantum mechanics use
the same oscillator sum. More directly, at Euclidean time $r$
the term near $n=1/(4r^2)$ grows as $\exp(1/(4r))$ times a
power of $r$. Contact terms cannot repair this behaviour away
from zero.

In the other direction massless free scalars in $D>2$, massless
currents in $D=2$ and the compact flavour theory in Section 3
give ultraviolet theories without a positive gap. Even complete
local moments together with a positive gap do not force a
particular microscopic realization. A candidate quark model
is a further mathematical statement about the same correlations.

### The converse needs charged data or special moments

A Hilbert space reconstructed from pions contains no preferred
factorization of its local operators into quark fields. With an
observable net and suitable localized, transportable charge
sectors with finite statistics, conjugates and a symmetric
tensor structure, [Doplicher and Roberts](https://doi.org/10.1007/BF02097680)
give a field-algebra reconstruction with a compact internal
group under their hypotheses. The category and localization
conditions are substantial inputs. Cone-localized braid sectors
in low dimensions and charges requiring flux at infinity require
separate treatment. A compact group obtained this way would
still need identification with the intended colour gauge
description and dynamics.

There is a useful restricted converse. In the companion study
[*What pion correlations force about free quarks*](../pion-loops/paper.md), the input is
the **entire** Dirac cycle form of the pion moments with one
unspecified numerical multiplicity. For at least three flavours
in $D\ge2$, positivity forces a nonnegative integer multiplicity
and there is a free Dirac realization. For a massless doublet in
$D=4$ half-integers are also possible. That theorem addresses a
specific family of all-scale distributions. Ultraviolet consistency
alone does not impose their cycle form.

## 2. What would be required of the pion action?

Consider a conventional chiral kinetic term
$$
      \frac{F^2}{4}\operatorname{tr}
          (\partial_\mu U^\dagger\partial^\mu U),\qquad
          U\in SU(f).
$$
Two often implicit assumptions lead to different ultraviolet tests.

### A bounded matrix at a point

In a vacuum with unique invariant vector, a nonconstant local
scalar field cannot have bounded vacuum norm at a point in
$D\ge2$. To see this, subtract the vacuum part of one component.
Its positive spectral measure has some nonzero weight in a
finite range of invariant masses, possibly on a massless
shell. At equal spatial position and positive Euclidean time
$r$ this part alone contributes at least
$$
 C\int_{p_0}^{1/r}p^{D-3}\,dp
 \quad\text{for sufficiently small }r ,
 \tag{1}
$$
where $p_0>0$ is fixed larger than the masses being used.
Indeed $e^{-r\sqrt{p^2+s}}$ is bounded below there and the
on-shell measure has radial density proportional to
$p^{D-2}/\sqrt{p^2+s}$. In two dimensions the lower bound is
logarithmic. A massless zero mode requiring separate infrared
treatment does not improve the large-momentum estimate. The
same lower bound follows for approximate delta smearings from
a Fourier transform bounded below near the origin.

If $U(x)$ is literally unitary at a spacetime point on this
Hilbert space, every entry is bounded and its vacuum two-point
function at positive time stays bounded by contraction. This
contradicts (1) unless the component has no excitations. By
locality and the vacuum separating property it is then constant.
The proof also rules out a nontrivial distributional limit of
uniformly bounded, unrescaled point variables with the same
positive metric. It applies to every mass gap.

A lattice spin of unit length is perfectly admissible. A
nonconstant continuum field made from it needs a singular
normalization, composite prescriptions or a different observable
such as a current. A normal-product constraint on the continuum
field does not say that the field is a bounded point operator.
Thus (1) does **not** preclude nonlinear sigma models.

For example, attempt to use the ordinary Wick vertex
$:\exp(i\alpha\phi):$ of a free massive scalar. Its separated
opposite-charge covariance is $\exp(\alpha^2 G_D(r))$.
In $D=2$ the logarithm in $G_2$ gives a power, as in bosonization.
In $D>2$, $G_D(r)\sim r^{2-D}/[(D-2)|S^{D-1}|]$. The exponential
then exceeds every power. Pairing against dilations of a
nonnegative test supported in an annulus rules out a distribution
extension at the origin. This excludes that **particular** Wick
prescription even with a massive scalar. Changing to an interacting
ultraviolet definition is a different possibility.

### A derivative expansion

In units with $\hbar=c=1$, $[F^2]=D-2$ and a canonically
normalized pion has engineering dimension $(D-2)/2$. The
two-derivative nonlinear interaction is organized by
$E^{D-2}/F^2$, up to group and loop factors. Graph counting
with $L$ loops and vertices of derivative orders $d_v$ gives
$$
              2+(D-2)L+\sum_v(d_v-2).
 \tag{2}
$$
Use $D L-2I+\sum_v d_v$ and $I=L+\#\{v\}-1$.
At $D=4$ every loop adds two orders. The chiral expansion
can be renormalized to any specified finite order with
appropriate low-energy constants. Equation (2) furnishes no
limit of the complete sequence, and growth of the lowest-order
amplitude beyond its regime would not prove nonexistence of
a nonperturbative completion. A linear sigma model adds radial
dynamics and supplies a different short-distance problem.

## 3. Following the postulates in dimension

Here $D$ includes time. The fourth column records the scope of
the reverse implication. Each example has its own field content.

| $D$ | Autonomous bosonic starting point | Gap question | What can be inferred about quarks? |
|---|---|---|---|
| 1 | Quantum rotor with bounded coordinates | First nonconstant Laplace eigenvalue | Many microscopic realizations can share the same quantum mechanics. |
| 2 | Compact flavour boson, currents and vertices | A massless flavour sector can coexist with a massive singlet. | Bosonization supplies specific fermion dictionaries, including charge and zero-mode choices. |
| 3 | Constructive scalar theories and a possible critical vector description | A mass deformation or a broken phase is a separate choice. | Matter, parity and global charges fix the candidate dictionary. A spin model alone does not determine it. |
| 4 | Pseudoscalar subtheory of the specified Wilson construction | Its physical spectral edge remains open. | Its normalized short-distance moments detect free quark loops. The same limit also contains independent glue. |
| $>4$ | Free fields and composite fields still exist | Either gapped or gapless examples exist. | The ordinary gauge and pion couplings both have negative mass dimension. A new ultraviolet construction would be needed for their generic interacting versions. |

**One dimension.** For a rotor on $S^n$ the Hilbert space is
$L^2(S^n)$ and $H=-\Delta/(2I)$ for $I>0$. Coordinate
multipliers are bounded, the eigenvalues are
$l(l+n-1)/(2I)$ and the first gap is $n/(2I)$. The heat
semigroup exists without a time lattice. A harmonic oscillator
gives a separate noncompact realization. A positive gap is
not required for continuum quantum mechanics. For example,
the direct sum of a ground line and multiplication by $E$ on
$L^2((0,1),dE)$ has positive energies accumulating at zero.
There is no high spatial momentum integral (1).

**Two dimensions.** The [two-current calculation](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/schwinger-pions/paper.md)
constructs a pion field theory directly by oscillators and
winding sectors, then identifies the corresponding quark
space. Two massless equal-charge flavours give a massive
singlet and a compact massless relative field. A full description
uses both. A pion alone covers the band below the omitted
singlet at the specified boundaries. This survives zero global
gap. The massless flavour theory is consistent with
[Coleman's restriction on continuous symmetry breaking](https://doi.org/10.1007/BF01646487).
For another exact comparison see
[Bauerschmidt and Webb](https://doi.org/10.4171/JEMS/1329)
on sine-Gordon charge and gradient correlators at the free
fermion point. The target space, level and operators distinguish
these examples from an unmodified principal chiral action.

**Three dimensions.** A Maxwell field already has one transverse
polarization. A local dual of its field strength in the free
noncompact theory supplies a scalar derivative. It does not
supply the quark dictionary in a theory with matter. In a
parity-paired four-component convention the distinction between
one and two irreducible spinors affects the flavour group.
For example a proposed breaking in three-dimensional complex
colour with $2f$ irreducible flavours has the Grassmannian
$U(2f)/(U(f)\times U(f))$ at zero Chern–Simons level, under
the hypotheses of the [QCD$_3$ scenario](https://arxiv.org/abs/1706.08755).
The four-dimensional chiral target cannot simply be carried
over. A quartic scalar coupling has mass dimension one.
[Feldman and Osterwalder](https://doi.org/10.1016/0003-4916%2876%2990223-2)
construct weakly coupled scalar theory with a gap. This is a
bosonic existence example, with no assertion of the required
multiplet, current algebra or equality to QCD$_3$.

**Four dimensions.** Yang–Mills coupling is dimensionless.
There are two transverse polarizations per free gauge colour.
In the usual asymptotically free range the ultraviolet gauge
description and the low-energy chiral expansion go in opposite
directions of energy. A quartic scalar coupling is marginal by
engineering dimension. The rigorous Gaussian scaling theorem
of [Aizenman and Duminil-Copin](https://annals.math.princeton.edu/2021/194-1/p03)
has specific Ising-type and scalar $\phi^4$ hypotheses. It is
not a theorem excluding all $O(4)$ vectors, derivative actions,
topological terms or composite pion theories. Sections 4–7
instead test a particular gauge construction directly.

**Higher dimensions.** The gauge coupling has dimension $(4-D)/2$,
and the nonlinear pion interaction $1/F^2$ has dimension $2-D$.
Power counting alone supplies neither an interacting fixed
point nor a no-go theorem. A compactified theory with a tower
of additional states has different ultraviolet content from a
lower-dimensional theory retaining only zero modes.

### What changes at four in a fixed bosonic family?

For a comparison in which the infrared mass can be kept
**identical** in every dimension, consider the symmetric saddle
of the $O(N)$ vector model with quartic interaction
$\lambda_0(\phi^2)^2/(4N)$, $\lambda_0\ge0$. Tune the bare
mass so the propagator at the saddle is $(k^2+m^2)^{-1}$ with
the same $m>0$. In the convention where the tree singlet
coefficient is $2\lambda_0/N$, the chain of bubbles has coupling
$$
 \lambda_{\rm eff}(p)=\frac{1}{\lambda_0^{-1}+B_D(p;m)},\qquad
 B_D(p;m)=\int\frac{d^Dk}{(2\pi)^D}
       \frac1{(k^2+m^2)((k+p)^2+m^2)} .
 \tag{3}
$$
This is the leading large-$N$ expansion, with the factor $N$
stripped from the four-field amplitude. A closed vector index
provides $N$ and the interchange of the two lines gives the
factor $1/2$. Equivalently (3) is the inverse Hessian in the
auxiliary scalar channel. See the [large-$N$ review by Moshe
and Zinn-Justin](https://arxiv.org/abs/hep-th/0306133).
A strict-constraint saddle uses $\lambda_0^{-1}=0$ with its
own tuning. No finite-$N$ existence assertion follows from
the saddle calculation.

For $D<4$ a Feynman parameter gives
$$
 B_D(p;m)=\frac{\Gamma(2-D/2)}{(4\pi)^{D/2}}
       \int_0^1 [m^2+x(1-x)p^2]^{D/2-2}\,dx .
$$
At $p=0$ the answers for $D=1,2,3$ are $1/(4m^3)$,
$1/(4\pi m^2)$ and $1/(8\pi m)$ respectively. In $D=3$
at the constraint saddle the massless bubble is $1/(8|p|)$.
In $D=4$ a ball cutoff gives
$$
 B_4(0;m)=\frac{1}{16\pi^2}
       \left[\log(1+\Lambda^2/m^2)
                  -\frac{\Lambda^2}{\Lambda^2+m^2}\right].
 \tag{4}
$$
For $D>4$ the divergence at fixed momentum grows as
$\Lambda^{D-4}$. In (3) a nonnegative bare coupling cannot
cancel either divergence. The leading rescaled interaction
goes to zero despite keeping the mass positive. This is a
dimension-dependent ultraviolet failure of that proposed
interacting completion. It is independent of the existence
of the gap and leaves other completions open.

## 4. A four-dimensional answer for actual pseudoscalar fields

We use the exact statement of the
[six-flavour theorem at revision 53f81ca](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Plata/Massive.lean).
The following deductions are written arguments from that input.
They do not change the release or claim an independent verification
of its construction.

### What the input supplies

Fix **one** witness of
[TheoryAt](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Statement.lean)
and its selected phase. The theory has $SU(3)$ colour, six
positive distinct fitted masses and thirty nonzero off-diagonal
pseudoscalar labels $P_{ij}$. There is no assumption of an
isospin limit. The [real-time reconstruction](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Wightman.lean#L63-L162)
contains tempered fields, covariance, positive spectrum, locality
and a vacuum. Adjoint completion and the restriction in Section 1
therefore already give a **four-dimensional continuum pion
subtheory**. This is an existence answer if “pion theory” means
the theory of those densities. The release neither asks for
coloured fields on the physical Hilbert space nor supplies a
particle mass gap.

A further clause compares short-distance point correlations
on separated configurations to specified Wick polynomials.
It uses shrinking radii $r_k$ and moving linear isomorphisms
$X_{k,d}$ from the free symbols through filtration level $d$
to the actual fields at that level. Here $d$ is twice the
engineering weight, unrelated to spacetime dimension. We will
use the clauses
[Pair, Content and Comparison](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Physics.lean#L99-L244)
and the comparison in every phase. With $\widehat X_k u$ denoting
$X_{k,d}$ applied to the free projection of a label $u$,
$$
 \lim_k S_n(r_k x_1,\ldots,r_k x_n)
            [\widehat X_k u_1,\ldots,\widehat X_k u_n]
                 = W_n^{\rm free}(x_1,\ldots,x_n)[u_1,\ldots,u_n].
 \tag{5}
$$
The levels of different slots may differ. The right side uses
the [specified Wick rule](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Wick.lean).
It contains massless Dirac contractions and independent Maxwell
curvatures. The comparison is off collisions. We will neither
apply it at a moving collision nor claim convergence of general
real-time distributions under rescaling.

### Why these particular pion sources can be used

**Line lemma.** For each ordered $i\ne j$ and every $k$, the
comparison field of the level-six symbol $\bar q_i\gamma_5 q_j$
is a nonzero multiple of the released $P_{ij}$.

The [polynomial weights and flavour action](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Labels.lean#L44-L116)
give weight three to each undifferentiated spin letter.
The character $\bar u_i u_j$ of the independent flavour torus
requires at least two such letters. At level six the only
possibility is the undifferentiated bilinear with these flavours.
Colour invariance gives the unique identity contraction.
No derivative, gauge factor or additional fermion can occur.
The free slash relations start with derivatives and remove
none of these spin matrices.

Each of the four coordinate reflections has spin lift
$-i\gamma_a\gamma_5$ by
[Geometry](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Covers.lean#L107-L124).
Conjugation on spin matrices sends $\gamma_5$ to its negative
for each reflection. The simultaneous four-minus space is a
line. Multiplication by $\gamma_5$ turns it into the commutant
of the four lifts, which generate the irreducible four-dimensional
Dirac matrix algebra. The [field system](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Euclidean.lean#L51-L77)
passes these signed permutations and flavour characters through
the quotient. Although the actual density uses a level-eight
**isotropic** insertion, the Pair clause puts its nonzero image
in level six. Isotropy keeps the averaging prescription unchanged
by the four reflections. Equivariance and invertibility of
$X_{k,6}$ now identify the two lines. This proof would fail if
only proper scalar transformation and no reflection information
were available.

Write $\widehat P_{ij,k}$ for the comparison multiple with the
factor $i$ convention in $i\bar q_i\gamma_5 q_j$. The factor here
is the imaginary unit. Reflected adjoints exchange the ordered
pair. The choice of multiples in (5) need not be constant in $k$.
The ratios below cancel them, as well as a fixed positive mass
normalization of each density.

### Two checks using only pion moments

Let $C_{ij}(r)$ use $P_{ij}$ and its reflected partner at
distance $r$ along Euclidean time. Let $K_{ij}(r)$ be the
fourth cumulant in the alternating order on $0,r,2r,3r$ on
that line. With $c$ the colour multiplicity of the free
comparison we obtain
$$
  \boxed{\quad \lim_k\frac{C_{ij}(2r_k)}{C_{ij}(r_k)}
       =\frac1{64},\qquad
      \lim_k\frac{K_{ij}(r_k)}{C_{ij}(r_k)^2}
       =\frac1{54c}=\frac1{162} .\quad}
 \tag{6}
$$
Indeed $S(x)=v\not{x}/|x|^4$, $v=1/(2\pi^2)$, from
[the Green normalization](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Maxwell/PotentialKernel.lean#L17-L33).
At unit spacing the two-point value is $4cv^2$. The alternating
connected contraction has two four-cycles. Each has three unit
legs and one of length three. The orientation signs and the
fermion loop sign give $+4cv^4/27$ per cycle. The two
pseudoscalar pairs give the same result as the scalar check in
the earlier free-field comparison. Equation (5) applies term by
term to cumulants. The new step here is that the **actual**
off-diagonal density is on the required comparison line.

The first limit is inconsistent with a nonzero *finite* total
Källén–Lehmann weight for a scalar used linearly as this density.
In four dimensions $r^2 G_m(r)$ is bounded uniformly in
$m\ge0$ and tends to $1/(4\pi^2)$ at fixed mass. Integrating a
finite nonzero measure would give a ratio $1/4$. The second
limit also rules out a Gaussian field used linearly, even a
generalized free field with the correct two-point measure.
Neither test excludes a nonlinear or singularly renormalized
operator dictionary.

### A signed test of a particular pionic action

The following comparison is stronger than testing a Gaussian
ansatz, but its assumptions about the pion action are specific.
On the same two ordered flavours take
$$
       P_1=(P_{ij}+P_{ji})/\sqrt2,\qquad
       P_2=(P_{ij}-P_{ji})/(i\sqrt2),
$$
using the common factor $i$ convention. The two ordered
comparison multiples may be taken in this same combination.
Indeed charge conjugation in [the label convention](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Labels.lean#L137-L167)
exchanges the two pseudoscalars, since
$C\gamma_5^T C^{-1}=\gamma_5$. Both the isotropic quotient
and the comparison frames respect this exchange. Reflection
exchanges the ordered labels with adjunction of the coefficient.
Thus there is one common real factor on these two directions.
This statement concerns the label maps and requires no
flavour degeneracy of the vacuum.

In the comparison coordinates put the sources in the order
$1,2,1,2$ at times $0,1,2,3$ on the same spatial line.
The only surviving two-cycle product uses the two time-two
separations. For the six directed four-cycles the spin and
flavour traces give two copies each of
$-2c/27,-c/32,-c/864$ in units $v^4$. For example the
alternating Pauli trace is $-1/2$ with the $1/\sqrt2$ factors.
The cycle with the other ordering has $+1/2$ and the
time-direction signs change. Consequently the **unsubtracted**
four-point function divided by the product of the two like-field
correlations at unit distance is
$$
 \boxed{\quad \frac1{4096}-\frac{23}{1728c}
           =-\frac{1391}{331776}\qquad(c=3).\quad}
 \tag{6a}
$$
The same ratio follows for the actual fields in the limit
$r_k\downarrow0$ by (5). By continuity a small neighbourhood
of each separated point gives the same sign. The calculation
is also reproduced by the independent ordered spin traces in
the [standalone spin experiment](../four-dimensions/paper.md#keeping-a-physical-simplex-fixed).

Now give a compact $SU(2)$ pion field the Euclidean weight
$$
     \exp\left(\sum_{xy}J_{xy} n_x\cdot n_y
                        +\sum_x h_x\sigma_x\right),\qquad
     n=(\sigma,p_1,p_2,p_3)\in S^3,\quad J_{xy},h_x\ge0 .
$$
For any graph the raw $p_1 p_2 p_1 p_2$ correlation is
nonnegative. Expanding the weight in monomials gives only
nonnegative coefficients. Every one-site integral either
vanishes by a coordinate sign or integrates even powers.
This survives real multiplicative normalizations, independent
constant signs on the two fields, positive smearings and
limits on separated supports. A common rotation of the
transverse axes makes no difference. It also survives
multiplying a component by a nonnegative function of the
squared coordinates at its site. Hence this entire class of
direct coordinate identifications fails (6a). There is no
assumption about the mass gap on either side.

This rules out a particular **all-scale matching**. It does
not rule out existence of the spin theory at short distances,
its use as an infrared theory, or an operator map involving
derivatives or signed combinations. The six-flavour statement
does not supply a two-flavour specialization. We tested just
two observable directions in the actual six-flavour theory.

## 5. How much of the ultraviolet stress do pions see?

Choose a spatial off-diagonal stress $T_{12}$, with the time
axis distinct from both indices. Use two reflected centres a
unit time apart in the comparison coordinates. This is a
shear, avoiding trace subtractions. All norms in this section
are reflected norms at **positive** time. The stress vector
in the limit is the one specified by the release.

**Theorem (common scale).** Take (5) with fixed separated
configurations of the comparison pion fields, and with
$r_k^4 T_{12}$ for the physical shear. Form the reflected
Hilbert space of the limiting data and close the span of all
finite pion words there. For the limiting shear vector $t$ and
the projection $\Pi_P$ onto this span,
$$
      \frac{\|\Pi_P t\|^2}{\|t\|^2}=\frac9{17},\qquad
      \inf_w\frac{\|t-w\|^2}{\|t\|^2}=\frac8{17},
 \tag{7}
$$
where $w$ runs over finite linear combinations of those words.
The fractions describe a particular spectral norm. They carry
no interpretation as state counts.

### Identifying the shear and its norm

The stress orientation in the Content clause states convergence
of the coefficients of $r_k^4 T$ pulled back by $X_{k,8}$ and
put through the fixed frame $X_{0,8}$. The frame is finite
dimensional. We may therefore apply (5) in a fixed basis and
take the converging linear combinations in any finite list of
slots. Up to the common overall sign the result for the shear is
[the prescribed total stress](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Labels.lean#L162-L185)
$$
 \begin{split}
 t_g&=\sum_{A,\lambda}:F^A_{1\lambda}F^A_{2\lambda}:,\\
 t_q&=\tfrac14\sum_{j=1}^6(B^j_{12}+B^j_{21}),\\
 B^j_{ab}&=:\bar q_j\gamma_a\partial_b q_j
                    -(\partial_b\bar q_j)\gamma_a q_j:,\qquad
 t=\pm(t_q+t_g).
 \end{split}                                                     \tag{8}
$$
The Wick products in (8) are labels of the limiting system.
No product of interacting fields at coincident points has been
deduced from (5). The colour index of the curvature runs over
eight orthonormal directions.

The Maxwell covariance in the
[two-curl convention](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Maxwell/Curls.lean#L1-L23)
comes from the opposite-derivative matrix
$v(\delta_{ab}-4n_a n_b)$ of the free Green function, with $n$
the unit time direction. A spatial curl has covariance $2v$
with itself and a time-spatial curl $-2v$ in these coordinates.
Two values of $\lambda$ contribute to the shear norm in (8),
giving $8v^2$ per gauge colour. For the quark terms one Dirac
species of one colour gives for spatial indices
$$
 \langle B_{ia} B_{jb}\rangle
    =4v^2\big[10\delta_{ij}\delta_{ab}
           -2(\delta_{ia}\delta_{jb}+\delta_{ib}\delta_{ja})\big].
$$
For example split the barred and unbarred points symmetrically
at the two centres, by vectors $u$ and $w$. The vector two-point
trace before differentiation is
$-4v^2[2y_i y_j+\delta_{ij}(1-|y|^2)]/(1+|y|^2)^4$
with $y=(u+w)/2$ spatial. Differentiate by $-2\partial_{u_a}$
and $-2\partial_{w_b}$ at zero. The symmetrized shear of one
species and colour has norm squared $4v^2$. The full figures are
$$
       \|t_q\|^2=18\cdot4v^2,\qquad
       \|t_g\|^2=8\cdot8v^2,\qquad (t_q,t_g)=0 .
 \tag{9}
$$

Every Wick moment of $t_g$ with any pion word vanishes. The free
comparison factors into spin and Maxwell contractions, and the
single gluonic normal product has zero expectation. This proves
the upper bound $9/17$ on the squared projection even when
arbitrarily many pions are allowed after the limit.

### A pion construction attaining the bound

Use the normalized comparison fields $P_{ij}=i\bar q_i\gamma_5 q_j$
in this calculation. Let $u_\pm=(e_1\pm e_2)/\sqrt2$ and
$x_\pm=x\pm hu/2$ with $u$ either bisector. Put
$$
 \begin{split}
 A_{ij}(h,u)&=P_{ij}(x_+)P_{ji}(x_-)
                   +P_{ji}(x_+)P_{ij}(x_-),\\
 Q_h&=-\frac{h^2}{4v}
       \sum_{(i,j)}[A_{ij}(h,u_+)-A_{ij}(h,u_-)] .
 \end{split}                                                     \tag{10}
$$
Take three disjoint flavour pairs covering all six flavours.
The two directions cancel the double contraction exactly.
For a given flavour $j$ the single contractions in the
symmetrized pair give
$$
  \frac v{h^3}:
   \big(\bar q_j(x_+)\gamma_u q_j(x_-)
              -\bar q_j(x_-)\gamma_u q_j(x_+)\big):
      =-\frac v{h^2}\sum_{a,b}u_a u_b B^j_{ab}(x)+O(1).
$$
All remaining normal products have bounded reflected norm as
$h\downarrow0$, since their contractions cross the fixed time
distance. Taylor expansion in that norm is legitimate by the
smooth free cross-kernels. The difference of the two tensors
$u\otimes u$ has entries one in slots 12 and 21 and zero
otherwise. Thus $Q_h\to t_q$ in norm. This proves (7).
With only one ordered pair and its adjoint the analogous
fraction is $3/17$ of the same six-flavour total. The unobserved
four flavours are then an additional orthogonal factor.

One can check the limit without interchanging any derivatives
and interacting correlations. In the free reflected product let
$y=h^2$ and $c=3$. The finite-$h$ answer is
$$
 \begin{split}
  \frac{(Q_h,t_q)}{\|t_q\|^2}&=(1+y/4)^{-4},\\
  \frac{\|Q_h\|^2}{\|t_q\|^2}&=G_c(y),\\
  G_c(y)&=\tfrac14\left[\sum_{j=1}^3(1+y)^{-j}
                                   +(1+y/2)^{-4}\right]\\
   &\quad+\tfrac c2 y^2\left[1+(1+y)^{-6}-2(1+y/2)^{-6}\right].
 \end{split}                                                     \tag{11}
$$
To reproduce (11), take the two bisectors as the first two
spatial axes. The shear is then a quarter of the difference
of the two corresponding $B_{ii}$. For the mixed correlation
differentiate the two fermion triangles at the stress insertion.
For the norm, same-axis and opposite-axis choices give the
two four-cycles and the crossed double two-cycle of each
alternating pair. The last line of (11) is the double two-cycle.
The accompanying `shear.py` contracts the spin matrices and
checks the identities symbolically, including the reflection
line in Section 4.

| Pair size relative to centre separation $h$ | Squared overlap with total shear |
|---:|---:|
| $1$ | 0.05812119 |
| $1/2$ | 0.48656915 |
| $1/4$ | 0.52758449 |
| $1/8$ | 0.52929969 |
| $h\downarrow0$ | 0.52941176 |

The squared overlap is
$(9/17)(1+h^2/4)^{-8}/G_3(h^2)$.
Its first relative deficit from $9/17$ is $7h^4/8$.
The order of limits is essential. Choose $h>0$, pass to the common scaling limit, and then
decrease $h$. In particular any proposed equivalence requiring
the limiting **total** stress to lie in the cyclic space of
the limiting pion fields fails. The translation generator
restricted to that space can still be implemented by the
quark stress in the free comparison.

### Limits of the obstruction

Let $\Pi_k$ be a projection formed from the interacting pion
fields at resolution $r_k$. We have **not** proved that
$\limsup_k\|\Pi_k t_k\|^2/\|t_k\|^2\le9/17$ for arbitrary
$k$-dependent spaces. The common-limit result bounds every
fixed family with a nonsingular limiting Gram matrix. It also
bounds every vector approximable by such limiting words in
the limiting norm. Rapidly growing coefficients on nearly
null combinations, insertions approaching one another in the
comparison coordinates, or additional field labels can alter
the conclusion. These exceptions are physically consequential.
The next section gives a quantitative mechanism for the second
one.

## 6. A possible recovery of the missing shear in four dimensions

This section is **conditional**. Neither an interacting operator
product estimate uniform in two scales nor identification of
the renormalized quark and gluon shear operators with the
following perturbative scheme is included in (5).

Suppose we can choose a physically normalized singlet pair
combination as in (10), denoted by $B_s$, with separation $s$,
and quark and gauge shear operators $q(\nu),g(\nu)$ at
renormalization scale $\nu$. Fix the overall sign so
$T=q(\nu)+g(\nu)$. Use a Euclidean time distance $R$ between
reflected centres and scale the operators by $R^4$. Require
three estimates in this norm.

1. At $\nu=1/R$ the Gram matrix of $q,g$ tends to (9).
2. At $s\ll R$ the pair matches $q(1/s)$ with error tending
   to zero, after scalar subtractions, angular projection and
   the required density normalizations. In particular any
   coefficients of other dimension-four operators must be
   controlled. An identity of forward matrix elements alone
   is insufficient.
3. The physical two-operator evolution between $1/R$ and $1/s$
   has the following leading form, with integrably small
   remainders as specified below. In the convention
   $a_s=\alpha_s/(2\pi)$, $l=\log(\nu^2/\Lambda^2)$,
   $$
    \frac{d}{dl}\begin{pmatrix}q\\g\end{pmatrix} =
       a_s\begin{pmatrix}-A&B\\ A&-B\end{pmatrix}\begin{pmatrix}q\\g\end{pmatrix}
            +\text{remainder},
   \quad A=\frac43 C_F,\quad B=\frac{N_f}{3}.
   \tag{12}
   $$
   Use $C_F=(N_c^2-1)/(2N_c)$,
   $\beta_0=(11N_c-2N_f)/3$ and
   $a_s=2/(\beta_0 l)+O(\log l/l^2)$.
   A bounded $O(l^{-2})$ operator correction to the evolution
   matrix and other additive errors of norm $o(1)$ integrated
   over the indicated interval suffice. The one-loop
   coefficients follow from the physical block of
   [Panagopoulos, Panagopoulos and Spanoudes, Eqs. (99)–(102)](https://arxiv.org/pdf/2010.02062#page=31),
   ordering the quark row first and using the stated logarithm.
   Unphysical and equation-of-motion terms must decouple in
   the matrix elements being tested.

The left null vector expresses stress conservation. The right
null vector gives the fraction
$$
     p=\frac{B}{A+B}
       =\frac{N_cN_f}{N_cN_f+2(N_c^2-1)}
       =\frac9{17}\qquad(N_c=3,\ N_f=6).
 \tag{13}
$$
This agrees with (9) independently of the normalization $v$.
The orthogonal combination in that limiting metric is $q-pT$.
For fixed $\kappa>1$ put
$s=\Lambda^{-1}(R\Lambda)^\kappa$. The two logarithms have
ratio $\kappa$. Integrating (12) multiplies the nonconserved
combination by
$$
           z_\kappa=\kappa^{-\gamma},\qquad
           \gamma=2(A+B)/\beta_0=68/63.
$$
Indeed $d(q-pT)/dl=-(A+B)a_s(q-pT)$ at leading order.
The integral of the leading coefficients stays bounded at
fixed $\kappa$, while $\int_l^{\kappa l}(\log u)/u^2\,du\to0$.
Variation of constants gives the stated vanishing error.

Thus in the limiting reflected norm the scaled pair $b_\kappa$
has the following form, with $q,T$ now denoting the unit-distance
comparison vectors,
$$
        b_\kappa=pT+z_\kappa(q-pT),\qquad
        \frac{|(b_\kappa,T)|^2}{\|b_\kappa\|^2\|T\|^2}
             =\frac{9}{9+8\kappa^{-136/63}} .
 \tag{14}
$$
For $\kappa=2,4,8$ the predicted squared projections are
$0.83398,0.95732,0.99011$. At $\kappa=1$ the extrapolated
fraction is (7). Equation (14) assumes $s/R\to0$ and must
not be applied at the geometry $h=1$ of (11).

The sharper test needs two distinct exponents. The limiting
pair Gram entries in units of $\|T\|^2$ should be
$p^2+p(1-p)z_i z_j$. Then
$$
        \frac{z_1 b_{\kappa_2}-z_2 b_{\kappa_1}}
                  {p(z_1-z_2)}=T .
 \tag{15}
$$
Errors of norms $\epsilon_1,\epsilon_2$ in the two vector
matches cost at most
$(z_1\epsilon_2+z_2\epsilon_1)/(p|z_1-z_2|)$ in this combination.
The conclusion is specific to the proposed two-scale experiment.
Its limiting vectors need not be regular pion words of the first
scaling limit. The question of the full interacting stress at a
**fixed physical** distance is stronger still.

Dimension matters here. For fixed $s/R$ the integral of a
running coupling decreasing like $1/l$ tends to zero. A finite
ratio of the two logarithms instead permits order-one mixing.
In $D<4$, if the corresponding mixing is bounded by the
dimensionless weak-coupling power $C g_D^2 \nu^{D-4}$, its
integral from $1/R$ to infinity in $d\log\nu$ is at most
$C g_D^2 R^{4-D}/(4-D)$. The same logarithmic mechanism
then disappears. Such a bound is a stated hypothesis about
the operators. Two-dimensional Abelian bosonization solves a
different problem directly, without transverse Maxwell states.

![The two limits in Sections 5 and 6. The right panel depends on the additional matching and evolution estimates.](shear.png)

## 7. What has been proved and what would change the answer?

* **Existence for specified pion observables.** The continuum
  restriction in Section 1 applies to the actual six-flavour
  witness. The ratios in (6) and the projection in (7) are
  deductions from its separated comparison and stress clause.
  No infrared estimate enters. The deductions here are written
  arguments and have not been independently formalized.
* **Existence for an independent action.** A literal bounded
  pointwise nonlinear coordinate fails (1). Renormalized fields
  can evade that failure. A Gaussian coordinate used linearly
  cannot reproduce (6). A general non-Gaussian ultraviolet
  construction from pion variables with the required moments
  is still open. Integrating out quarks and gauge fields at
  fixed cutoff defines a source functional, but passes the
  continuum problem to its limiting moments.
* **Reverse implication.** Under an exact Dirac loop ansatz
  positivity constrains the number of copies. That is a
  statement about a realization of particular moments. In
  the six-flavour application it concerns the free comparison
  limit. The independent stress component in (7) already
  distinguishes this from reconstructing the full gauge theory.
  A field with quark quantum numbers in an enlarged algebra,
  a dynamical colour connection, and a physical quark mass
  pole would be separate conclusions.
* **A decisive next measurement.** On the same renormalized
  sequence form the Gram matrix of two spatially split pairs
  and a shear, with $s_i=\Lambda^{-1}(R\Lambda)^{\kappa_i}$
  and resolved cutoff $a\ll s_i$. Check (11) at fixed relative
  separation first. Then measure the norm defect of (15) with
  two logarithmic separations. A vanishing defect would recover
  one genuinely gauge-sensitive direction using pions. It
  would still leave completeness and long-time decay to prove.

The extra ultraviolet postulate and the gap postulate therefore
answer independent questions. With an exact, onto dictionary the
same spectrum is described in either language. It is the
dictionary and its range that carry this implication.
