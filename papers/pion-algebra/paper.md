---
title: "When do pion fields generate the neutral quark theory?"
subtitle: "Wilson fermions, a hidden gauge excitation and the role of the mass gap"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

Can measurements of the local pseudoscalar triplet, including arbitrary
products at different times, account for the whole zero-baryon spectrum?
For a spatial Wilson Hamiltonian with compact $U(1)$ or fundamental
$SU(c)$ links we give a constructive answer. In three spatial dimensions
two equal flavours suffice. In one or two spatial dimensions a symmetry
can hide entire states. A mass splitting, a singlet pseudoscalar, or the
full nonsinglet multiplet of three flavours gives completeness in the
corresponding models. The argument recovers oriented quark transport
and tests the independent gluonic degrees of freedom.

On one open square a mass splitting restores the first excitation to
the pion measurements. Its intensity in a suitable fixed product starts
quadratically in the splitting, while the full gap stays at least
$63/128$ in the chosen units. We also give a thermodynamic result at
**fixed lattice spacing**. For a clustering vacuum with unbroken
charge reversal the gap
seen by all pion histories bounds the gap of the local field space
within a factor two. This includes the equal doublet in two spatial
dimensions even though its pion fields see only one symmetry sector.
The equivalence concerns reconstruction from all pion histories.
It supplies neither a local nonlinear sigma action nor a continuum
QCD mass bound.

## 1. Which equivalence?

A pole in a pion correlator can survive the addition of an invisible
sector. Conversely, a field whose two-point function misses a state
can create it in a product. We ask about the *whole algebra* generated
by the microscopic pions. This is a question prior to fitting masses,
decay constants or a derivative expansion.

Let $\Omega$ be a ground vector of the specified physical sector,
$H$ its Hamiltonian with ground energy subtracted, and $\tau_t$ real
time evolution. Use all finite linear combinations of words
$$
     W=P_{x_1}^{a_1}(t_1)\cdots P_{x_r}^{a_r}(t_r),
     \qquad P_x^a(t)=\tau_t(P_x^a),
     \qquad r\ge0 .
$$
There is no bound on $r$ or the spatial extent, and no time ordering
restriction. The inner product of two formal histories is
$\langle\Omega,W_1^\dagger W_2\Omega\rangle$. Divide by null vectors
and complete. Time shifts and left multiplication give the dynamics
and fields on this space. Sending a history to $W\Omega$ is always
an isometry. The substantive question is **whether it is onto**.

We prove surjectivity in the cases below. In particular any separately
constructed pion model with a cyclic vacuum and the same moments,
including adjoints and times, is unitarily equivalent in this sector.
The argument supplies a way to calculate the moment data in a box
(Section 6). No assertion that a particular phenomenological pion
action has those moments is implicit. Indeed the three local
microscopic densities do not commute with one another at the same
site. Three canonical coordinate fields would already need a
nontrivial operator dictionary.

### Results at a glance

Here $d$ counts spatial directions. The gauge group can be $U(1)$
with equal unit charges, or $SU(c)$ in the defining representation,
$c\ge2$. The quark field has two Dirac components for $d=1$ and
four for $d=2,3$. Section 2 specifies the nonzero hopping, Wilson
term and on-site coefficient. The finite result includes arbitrarily
large boxes at fixed couplings.

| Microscopic fields used at every site | $1+1$ | $2+1$ | $3+1$ |
|---|---|---|---|
| Two equal flavours, triplet | Hidden sector | Hidden sector | Complete |
| Two unequal flavours, triplet | Complete | Complete | Complete |
| Equal doublet, triplet and singlet | Complete | Complete | Complete |
| $f\ge3$, all $f^2-1$ nonsinglets | Complete | Complete | Complete |

**Theorem 1 (box).** In the complete entries the histories of any
energy eigenvector span densely the physical space at half filling.
In the hidden cases there is a nonscalar unitary symmetry commuting
with every history. A vacuum chosen in one eigenspace misses the
other. On the square in Section 5 the missing state is the unique
first excitation. There is a common positive lower bound on the
physical gap on both sides of the change in visibility.

**Theorem 2 (large volume).** In the complete cases for $d=2,3$
the same generation holds in the neutral vacuum representation of
the infinite lattice under the local normality and occupation
conditions of Section 7. We give ground states satisfying those
conditions. No uniform spectral gap or clustering estimate enters.

In two spatial dimensions Theorem 3 identifies the visible sector
of the equal doublet. Under additional hypotheses Theorem 4 turns
the common exponential rate for pion histories into a gap test
even for charges they cannot create individually.

A useful distinction concerns the word “neutral”. We impose zero
*net quark number* relative to half filling, and allow all flavour
charges compatible with it. For $SU(c)$ this includes
baryon–antibaryon states and excludes a single baryon. For $U(1)$
with Gauss's law and no exterior flux it is the entire physical box.
For different electric charges the off-diagonal pions need not even
be local gauge invariants.

### Relation to existing constructions

We use the electric link dynamics of
[Kogut and Susskind](https://doi.org/10.1103/PhysRevD.11.395).
[Kijowski and Rudolph](https://arxiv.org/abs/hep-th/0412143)
describe a finite lattice observable algebra with gluonic and
hadronic generators, with a tree and residual colour action.
The triality sectors there and our restriction to fixed quark
number are different specifications. Here the initial list contains
only local pseudoscalars. Whether their time translates recover
transport, loop and electric information is the point of the proof.
For infinite lattices see the independent dynamics construction of
[Grundling and Rudolph](https://arxiv.org/abs/1512.06319).
We keep the spacing positive throughout.

## 2. A spatial Wilson regulator

Take the rectangular grid with at least two sites in each direction,
open ends, and no exterior flux. A periodic grid with side lengths
at least three also works. We require a simple graph and an edge
in each axis at every vertex. Put $L^2(G,dU)$ on each independent
link, with normalized Haar measure. $U_{xy}$ transports from $y$
to $x$ and $U_{yx}=U_{xy}^\dagger$. Put $c$ colours ($c=1$ for
$U(1)$) and $b$ spin-flavour modes per colour at each site. Use
canonical annihilators $q_x$ and the ordinary fermion Fock space.
Write $Q(A)=q^\dagger A q$, suppressing identities and sums. If
the entries are multiplication operators on the links,
$$
               [Q(A),Q(B)]=Q([A,B]).
               \tag{1}
$$
This holds before imposing Gauss's law. All operators used on
physical states are gauge invariant.

Use Pauli matrices $\rho_i$ on a two-component factor, then $f$
flavours, then a spin factor of dimension $s$. Thus $b=2fs$.
For $d=1$ take $s=1,\ s_1=-1$. For $d=2,3$ take $s=2$ and
the first $d$ matrices of $(\sigma_1,\sigma_3,\sigma_2)$. Put
$$
 \beta=\rho_1,\qquad \alpha_j=\rho_2\otimes s_j,\qquad
 \gamma_\chi=-\rho_2,\qquad i\beta\gamma_\chi=\rho_3 .
$$
Flavour identities have been suppressed. The $\alpha_j$ anticommute
for different axes and anticommute with $\beta$. With
$\gamma^0=\beta,\ \gamma^j=\beta\alpha_j$, $\gamma_\chi$ is the
usual chirality matrix in $1+1$ and $3+1$ with these orientations.
In $2+1$ the four-component representation is reducible.
Reflection of axis one acts by $\beta\otimes s_1$ on spinors,
so that the displayed density is odd. This choice matters for the
dimension comparison.

With $T^a$ a basis of traceless Hermitian flavour matrices the
sources and Hamiltonian are
$$
 \begin{split}
 P_x^a &= \bar q_x i\gamma_\chi T^a q_x
                  =q_x^\dagger\rho_3 T^a q_x,\\
 H &=\kappa\sum_e D_e + V(U)
      +\sum_x q_x^\dagger \beta M q_x+\sum_{\langle xy\rangle} h_{xy},\\
 h_{xy}&=-t\left[q_x^\dagger(r\beta+i\alpha_j)U_{xy}q_y
                            +{\rm h.c.}\right],\qquad y=x+\hat j .
 \end{split}                                                     \tag{2}
$$
Here $D_e=-\Delta_G$ is a bi-invariant nonnegative Laplacian,
$\kappa>0$, and $t,r$ are nonzero real numbers. $V$ is a real
bounded gauge-invariant multiplication potential in a finite box,
for example a sum of real plaquette traces with either sign.
For the hidden-sector statement require $V(\bar U)=V(U)$.
Take $M$ real diagonal with strictly positive mean. $M$ denotes the
**on-site** matrix including any diagonal Wilson shift. In particular
the usual massless bare Wilson choice need not have zero on-site
coefficient. We use “equal” and “split” for degeneracy of $M$.
This continuous-time Hamiltonian need not be the logarithm of an
isotropic Wilson transfer at finite temporal spacing.

Gauge transformations act on links by $U_{xy}\mapsto g_x U_{xy}g_y^{-1}$
and on quark columns by $g_x$. Use their invariant vectors. In
the Abelian case include the background $-b/2$ at each site, so
the matter charge is $n_x-b/2$. In the non-Abelian case restrict
to $\sum_x n_x=cb|\Lambda|/2$. The excitation energy always uses
the ground of the stated space. The kinetic energy has compact
resolvent in a box and (2) adds a bounded perturbation. Thus the
neutral ground and positive-time heat traces exist. This discreteness
alone says nothing about a gap uniform in the size of the box.

## 3. From local pions to oriented links

Take the von Neumann algebra generated by all the indicated time
translates. We work over the complex numbers, so non-Hermitian
matrix units are legitimate linear combinations. We will use only
the sources and their **first** time derivatives to obtain bounded
multiplication operators. For an on-site bilinear $B$ the
commutator $[H,B]$ is bounded and local. The difference quotients
of $\tau_t(B)$ converge strongly to $i[H,B]$ and have norms at
most $\|[H,B]\|$. This follows by integrating the bounded
commutator on the domain of the electric energy. No differentiation
of a rough link wavefunction is needed in this step.

### Extracting the separate terms

The brackets of the $P_x^a$ give every local flavour generator
$I_x^a=Q_x(T^a)$ by (1). For $f\ge3$ one may even start with
only the off-diagonal entries in both orientations. For distinct
$i,j,k$, bracketing the $ij$ and $jk$ pseudoscalars gives the
$ik$ vector density. Bracketing the $ki$ vector density with
the $ik$ pseudoscalar gives a diagonal difference. This observation
concerns the regulated operators at a common site and time.
Normalize
$\operatorname{tr} T^a T^b=\delta^{ab}/2$, and write
$$
  {\cal C}_x B=\frac{1}{C_f}\sum_a[I_x^a,[I_x^a,B]],
       \qquad C_f=(f^2-1)/(2f).
$$
A hop incident on $x$ has one fundamental or dual flavour index
there, and hence $\mathcal C_x h_{xy}=h_{xy}$. For $x\ne y$,
$\mathcal C_x\mathcal C_y H$ extracts just $h_{xy}$ if an edge exists,
and vanishes otherwise. This notation uses only a first commutator
with $H$, followed by bounded brackets. Subtracting these edge
contributions from $[H,I_x^a]$ and $[H,P_x^a]$ gives the on-site
mass brackets.

They give $Q_x(\beta)$ as well. In
$\sum_a[P_x^a,[P_x^a,Q_x(\beta M)]]$ the flavour coefficient of
$\beta$ is $\sum_a\{T^a,\{T^a,M\}\}$. Its trace is $4C_f\operatorname{tr}M$.
Average over the on-site flavour group generated by $I_x^a$ and
divide by the nonzero scalar. The average is a projection in a
finite matrix space and can equally be taken as a finite linear
combination of conjugations.

### The two-component and flavour factors

Write $B=\mathbb C^2\otimes\mathbb C^f$ for these two factors.
On $B$ we now have
$$
  1\otimes\mathfrak{sl}_f,\quad
  \rho_3\otimes\mathfrak{sl}_f,\quad
  \rho_2\otimes\mathfrak{sl}_f,\quad \rho_1\otimes 1 .
  \tag{3}
$$
The spin factor is still untouched. Bracketing the middle two
families produces $\rho_1\otimes\{T,T'\}$ up to a scalar. For
$f\ge3$ the anticommutators of traceless matrices span the full
matrix space. Indeed a third index gives $E_{ij}$ from
$E_{ik},E_{kj}$, and the diagonal pair sums span the diagonals.
For two split flavours the mass brackets with $I_x^a$ and further
flavour rotations give $\rho_1\otimes\mathfrak{sl}_2$. For the
extended equal doublet the bracket with $\rho_3\otimes1$, the
singlet pseudoscalar, does the same. In all three cases further
brackets give $\mathfrak{sl}(B)$.

For an equal doublet with only the triplet, (3) instead closes on
the ten-dimensional symplectic algebra
$$
  {\mathfrak k}=\{X:\theta X=-X\},\qquad
  \theta X=J X^T J^{-1},\qquad J=\rho_3\otimes i\tau_2 ,
  \tag{4}
$$
where $\tau_2$ is the second flavour Pauli matrix. Direct
substitution and the dimension give the equality. The same
ten generators are available for the split doublet. The map
$\theta$ is linear and reverses the order of multiplication.

### Separating orientations and resolving spin

For a path $p$ from $y$ to $x$ let
$Q_{xy}(X,p)=q_x^\dagger X U_p q_y$, where $X$ acts on internal
labels. Start on a single edge.

If $\mathfrak{sl}(B)$ is available, a traceless diagonal on $x$
with entries $(1,\ldots,1,1-\dim B)$ has disjoint weights on the
forward and reverse terms. Interpolate a polynomial in its adjoint
action to separate the two terms. Repeated brackets at the ends
then act by left and right matrix multiplication. These actions
span all linear maps on $\operatorname{End}(B)$, since products of
traceless matrices include the identity. The two base matrices
$\rho_1$ and $i\rho_2$ in (2) are independent. Thus when $s=2$ we
can extract **independently** $Q_{xy}(X\otimes S,xy)$ for arbitrary
$X$ and for $S=1,s_j$. For $s=1$ the one nonzero base matrix
already suffices.

Bracketing against a reverse term on the same edge with base
matrices $X,Y$ such that $YX=0$ gives a local $XY\otimes s_j$.
Products with $YX=0$ span the traceless matrices. For instance
they include every rank-one matrix $uv^T$ with $v^Tu=0$, and
these span the off-diagonals and diagonal differences. We obtain
$\mathfrak{sl}(B)\otimes s_j$ for every incident axis. Bracketing
terms on two distinct axes produces anticommutators of the base
matrices times the third Pauli matrix. Further brackets give the
remaining spin matrices including base identity. More explicitly
the first two axes give $\operatorname{End}(B)\otimes\sigma_2$,
then pairing this with either original axis fills the other.
This proves the full local $\mathfrak{sl}_b$.

Now suppose only (4) has been used, with $s=2$. In this case the
two orientations at first remain paired. The available edge
combinations are
$$
 Q_{xy}(X\otimes S,xy)-Q_{yx}(\theta X\otimes S,yx),
       \qquad X\in\operatorname{End}(B),\quad S=1,s_j .
 \tag{5}
$$
Indeed $\theta\rho_1=-\rho_1$ and $\theta(i\rho_2)=i\rho_2$.
The reverse block of (2) therefore has just the sign in (5).
Both spin factors in a pair are the **same**, including for the
imaginary Pauli matrix. The endpoint brackets again give left and
right matrix operations on $X$ and keep its indicated partner.
The associative envelope of (3) is the full base matrix algebra,
as one sees by multiplying by the flavour matrices. This proves
(5) even with the smaller Lie algebra.

Taking the same edge in reverse with $Y$ and spin identity gives,
when $YX=0$, just
$(XY-\theta(XY))\otimes S$ at $x$. In particular we have
$\mathfrak k\otimes s_j$ for every axis. For $j\ne k$,
$$
 [X\otimes s_j,Y\otimes s_k]=\{X,Y\}\otimes s_js_k .
 \tag{6}
$$
The anticommutators in $\mathfrak k$ span the six-dimensional
$\theta$-even space. A basis is the identity,
$\rho_2\otimes1,\rho_3\otimes1$ and
$\rho_1\otimes\tau_a$ for $a=1,2,3$. Each appears from (3).

* In three spatial dimensions $s_js_k$ is proportional to the
  remaining $s_l$. Thus both $\theta$ parities are available on
  **each** spin Pauli matrix. A same-axis bracket then gives
  $\mathfrak{sl}(B)\otimes1$. This gives $\mathfrak{sl}_8$.
* In two spatial dimensions the only new spin matrix is the
  antisymmetric $\sigma_2$. The local span obtained is precisely
  the symplectic algebra for $J\otimes1_s$. It has dimension
  $10\cdot3+6=36$. The two real axes in (5) permit all paired
  edges with the full transpose on spin as well, by subsequent
  brackets with this local algebra.

In the complete cases full local $\mathfrak{sl}_b$ separates
orientations and resolves arbitrary internal matrices on each edge
by the same diagonal interpolation argument. In particular we have
every directed entry, even for Wilson parameter $r=1$, when the
original hopping matrix is singular. No inverse of that matrix
has been taken.

### Extending a path

Index the site and internal mode jointly by $i,j,k$, leaving colour
contracted. For three distinct labels (1) gives
$$
 [Q_{ij}(p),Q_{jk}(p')]=Q_{ik}(pp').
 \tag{7}
$$
Every open transport with distinct end labels follows, including
walks with repetitions. For induction choose the penultimate label
different from the two ends, which is possible even on returning to
the same site. Local internal changes and backtracking are allowed.
Below we also use paths between two different internal labels at
the same site around a closed walk. All these operations are local
to a finite neighbourhood of a given walk.

## 4. Why this sees glue as well as mesons

We now prove the positive part of Theorem 1. Knowing the directed
links is not yet a proof of spectral completeness. The wavefunction
also depends on independent loop variables and their electric
excitations.

### A reference component

Choose a spanning tree and gauge its links to one. The independent
remaining holonomies $W=(W_1,\dots,W_l)$ have product Haar measure.
Indeed the tree variables can be integrated leaf by leaf, with
translations of the other link matrices preserving Haar measure.
The residual gauge action is simultaneous conjugation together
with one global colour rotation on matter. In the Abelian model
the background cancels the phase at half filling. This description
is just a unitary change of coordinates on the physical space.

Let $D=b|\Lambda|$ and $n=cD/2$. The matter fibre before residual
invariance is $\bigwedge^n(\mathbb C^D\otimes\mathbb C^c)$.
Take a reference vector $v$ with **all** colours filled in the
negative-$\beta$ labels and all others empty. It is a local gauge
singlet with the specified background. The projection $R=|v\rangle
\langle v|$ on matter alone is in the generated algebra, since it is
the minimum spectral projection of the sum of the $Q_x(\beta)$.
The constant-link vector with this matter component will be denoted
by $v$ too.

Take $j$ full and $i$ empty in $v$. With the tree paths suppressed,
(7) gives for every word $w$ in the $W_a$ and their inverses
$$
          R Q_{ji}(1) Q_{ij}(w) R=\operatorname{tr}_c w\, R .
          \tag{8}
$$
This is a contraction of one occupied colour index. In the
one-colour case it is just the loop itself. The traces separate
simultaneous conjugacy classes. To see it, equality of all traces
includes the Hilbert–Schmidt inner products of all matrix words.
Sending one tuple's words to the other's thus gives a well-defined
trace-preserving isomorphism of their finite-dimensional matrix
algebras with adjoints. On each simple summand the trace of a
minimal projection gives its multiplicity. Matching these
multiplicities implements the isomorphism by a unitary. A scalar
adjustment fixes its determinant for $SU(c)$. Stone–Weierstrass
now gives all continuous invariant functions and the bounded
measurable ones follow in the von Neumann closure.

### The reference is cyclic for the path multipliers

Here are the fibre checks, including boxes with too few loops for
generic holonomies to break the colour symmetry.

1. With at least two loops, almost every tuple generates the full
   colour matrix algebra. For $c>1$ diagonalize the first matrix,
   whose eigenvalues are almost surely distinct. The second almost
   surely has no zero entries in that basis. Sandwich it between
   eigenprojections to get all matrix units. The stabilizer is then
   just the centre, acting trivially on the physical fibre at $n$.
   Equation (7) gives arbitrary colour blocks between distinct
   labels. Their brackets give $\mathfrak{sl}_{cD}$, including
   the same-label off-diagonals via an intermediate label. Its
   action is irreducible on $\bigwedge^n$. In fact the elementary
   replacements of occupied by empty modes connect every
   occupation basis vector, and diagonals separate those vectors.
   This argument also applies for $c=1$ with any loop count.
2. With one loop and $c>1$, diagonalize it and order its distinct
   eigenvalues measurably. Invariance under its diagonal stabilizer
   requires $D/2$ occupied modes of each colour. The projections
   onto the individual colours are polynomials in that holonomy
   at this point. Independent $\mathfrak{sl}_D$ actions therefore
   reach the whole tensor product of these fixed-occupation
   spaces from $v$.
3. On a tree the global $SU(c)$ singlet space is the irreducible
   $GL(D)$ module of rectangular diagram $(c^{D/2})$. Indeed the
   exterior Cauchy identity pairs each diagram on the labels
   with its transpose on colour, once. Only the colour determinant
   power $(D/2)^c$ is trivial on $SU(c)$ at this degree. This
   is the usual [skew Howe decomposition](https://arxiv.org/abs/2111.12426).
   The tree transports give $\mathfrak{sl}_D$, and $v$ lies in
   this module.

For precision about the direct integral, take the countable family
of all path monomials $A$. If a physical vector is orthogonal to
all $A v$ multiplied by invariant continuous functions, its fibre
inner products with $A v$ vanish almost everywhere. Those inner
products are invariant, and the countable intersection still has
full measure. The fibre checks give zero. By (8) all these test
vectors come from the reference by path multipliers.

### Passing from a reference to any energy eigenvector

Let $X$ commute with the path multipliers and the time evolution
unitaries. It preserves $R\mathcal H$, the scalar invariant
functions times $v$. On this subspace (8) forces $X$ to multiply
by some bounded invariant function $u$. In detail, apply $X$ to
the constant and then commute it through indicators. Boundedness
gives the essential supremum bound. The cyclicity just proved
forces the same multiplication on the entire space.

All potential and fermion terms commute with scalar multiplication.
Since $X$ commutes with the time unitaries it preserves the
Hamiltonian domain. Apply $[H,X]=0$ to the constant reference in
the original link variables. We obtain
$$
                   \kappa\sum_e D_e u=0 .
$$
A function of zero Dirichlet energy on a product of connected
compact groups is constant. Thus the joint commutant is scalar.
The closed span of histories applied to any eigenvector reduces
all time-translated pions and the time unitaries. Its projection
commutes with the operators just used and is nonzero, hence is the
identity. This argument allows degenerate ground spaces. It does
not add $H$ to the allowed insertions.

### The missing symmetry in one and two spatial dimensions

For two equal flavours and $d\le2$ use the unitary transformation
$\mathcal R$ which pulls functions back by $U\mapsto\bar U$ and
sends the annihilator column to
$(J\otimes1_s)q^{\dagger\,T}$, leaving the colour labels in place.
It is linear on scalars. The finite CAR transformation is canonical
and unitarily implemented. It intertwines local gauge rotations
with their conjugates and reverses the quark number relative to
half filling. For $U(1)$ it reverses the subtracted local charge.
Its square on the fixed-number space is scalar since two applications
send $q$ to $-q$. Fix its phase to square to one there.

For a traceless local matrix it acts by minus (4), now transposing
spin as well. A forward hop becomes a reverse hop with that same
minus transpose, including inversion of the link. Since $s_1,s_2$
are real symmetric, all triplet sources and (2) are fixed at equal
masses. The third spin matrix in three dimensions changes sign
under transpose, exactly where (6) supplied the extra directions.
The symmetry sends $n_x-cb/2$ to its negative. For $SU(c)$ the
physical space contains different local occupations by transferring
a full colour determinant between sites. For $U(1)$ transport one
fermion with the flux on its path. Thus the charge difference is
a nonzero operator and $\mathcal R$ is nonscalar. All words commute
with it. This proves the obstruction for a vacuum of definite
$\mathcal R$ and completes the box classification.

## 5. A hidden first excitation at a strictly positive gap

Here is a quantitative case in which the first energy read from
**all** the pion histories can differ from the physical gap.
Use an open $2\times2$ square, $U(1)$, $d=2$, $f=2$, and the
parameters
$$
 \kappa=1/4,\quad D_e=-\partial_{\theta_e}^2,\quad
 V=-\tfrac12\cos\theta,\quad M=3\,1+\delta\tau_3,\quad
 |\delta|\le1/2,\quad r=1,\quad t=1/16384 ,
 \tag{9}
$$
where $e^{i\theta}$ is the oriented plaquette. The triplet is
defined in this same flavour basis for all $\delta$.

**Proposition.** Write $E_0<E_1<E_2$ for the bottom three levels,
counting multiplicity up to the second excitation. The first two
levels are simple and
$$
 E_1-E_0\ge \frac{63}{128},\qquad
 E_2-E_1>\frac{231}{3200}.
 \tag{10}
$$
At $\delta=0$ every triplet word has zero amplitude from the
ground to the first excitation. At $\delta\ne0$ the histories
are complete. There is a fixed finite word whose squared amplitude
on that line is $C\delta^2+O(|\delta|^3)$ with $C>0$.
There is also an explicit combination of densities and first
derivatives whose amplitude has magnitude greater than
$|\delta|/8$ for every nonzero $\delta$ in (9).

### Isolation without truncating the flux

Turn off hopping temporarily. Subtract the energy of the negative
$\beta$ filling $v$. The matter complement costs at least
$2(3-|\delta|)$ before adding the gauge terms. In $R$ Gauss's law
leaves one integer flux. The four equal link squares with
coefficient $1/4$ give the rotor
$$
             H_{\rm rot}=-\partial_\theta^2-b_0\cos\theta,
             \qquad b_0=1/2 .
$$
Use normalized Haar measure. Its ground has energy at most zero
by the constant trial vector. The first odd eigenvalue lies in
$[1-b_0,1]$ by the norm bound and the normalized sine trial.
The next odd eigenvalue is at least $4-b_0$. To place the second
even eigenvalue take $a=27/25$. In the orthonormal cosine basis
eliminate the constant and the entire tail of grades at least two
in $H_{\rm rot}-a$. The constant block is negative, the tail is
positive, and the remaining Schur entry is at least
$$
     1-a+\frac{b_0^2}{2a}
              -\frac{b_0^2}{4(4-b_0-a)}
            =\frac{3239}{326700}>0 .
$$
Thus there is exactly one even level at or below $a$. The matter
complement costs at least $5-b_0$. The ground and the first odd
line are therefore simple, separated from higher levels by the
displayed estimates. Their $\mathcal R$ signs at $\delta=0$ are
opposite, since the matter vector is common and link conjugation
reverses $\theta$.

With hopping restored the one-body hopping norm is at most
$2\cdot2t$ by degree and spin norm. There are exactly 16 occupied
modes. At each link configuration and therefore on the whole
physical space the perturbation norm is at most
$\eta=64t=1/256$. Min–max shifts each level by at most $\eta$,
giving (10). Simplicity throughout the hopping path preserves the
two opposite signs at $\delta=0$. Hence no measurable triplet
history sees the first line there. At any nonzero splitting
Theorem 1 applies. The gap stays positive in both cases.

### A signal with a calibrated power of the splitting

Use $\Theta X=(J\otimes1_s)X^T(J\otimes1_s)^{-1}$ and define for
distinct adjacent sites $x,y$ and either simple path $p$ from
$y$ to $x$
$$
 A^\pm(X,p)=Q_{xy}(X,p)\ \pm Q_{yx}(\Theta X,p^{-1}).
$$
We have $A^-(X,p)$ for every internal matrix $X$ by the
two-dimensional part of (5). Indeed the local symplectic algebra
has the full associative envelope and the real spin transpose
keeps the indicated pairing. Bracketing along the other three
edges multiplies the forward matrices and reverses the order on
the return path. These constructions use (3), which is available
uniformly in $\delta$.

Choose $X=|+\rangle\langle -|$ from a unit negative-$\beta$ mode
to a unit positive-$\beta$ mode, with the latter of flavour
$\tau_3=+1$. Put $B=\beta\tau_3$. The mass brackets with the
flavour generators give $\delta Q_x(B)$ without dividing by the
splitting. Since $\Theta B=B$ and $BX=X$,
$$
       [\delta Q_x(B),A^-(X,q)]=\delta A^+(X,q).
$$
Both orientations transfer from an occupied to an empty mode in
$v$ because $J$ interchanges the $\beta$ signs. The two orientations
have orthogonal endpoints in occupation space. Take paths with
$U_p^*U_q=e^{i\theta}$. Their contraction gives the operator identity
$$
 \boxed{\displaystyle
 \frac{1}{2i} R\, A^-(X,p)^\dagger
       [\delta Q_x(B), A^-(X,q)]\, R
      =\delta R\sin\theta .}                                  \tag{11}
$$
Here $R$ is a polynomial in the summed on-site mass matrix
$Q(\beta)$, independent of $\delta$. Every coefficient in
the construction on the left can be fixed independently of the
splitting when written in the measured fields and their derivatives.

For an amplitude bound first take zero hopping. Write $u$ for the
rotor ground, $w$ for its first odd vector and
$s=\sqrt2\sin\theta$. Choose positive overlaps with $1$ and $s$.
The norm of the ground outside the constant is at most $1/2$
by the free rotor equation and ground energy $\le0$. Thus
$$
     \langle s,\sin\theta\, u\rangle
             \ge \sqrt{3/8}-1/4
$$
by $2\sin^2\theta=1-\cos2\theta$. The odd tail of $w$ beyond
grade one has norm at most $(b_0/2)/(4-b_0-1)=1/10$ by its
eigenvalue equation. In vector distance this costs at most
$\sqrt2/10$. For a simple eigenvector with unperturbed separation
$g>\eta$, projecting the perturbed equation orthogonal to the
original line bounds the vector distance after rephasing by
$\sqrt2\,\eta/(g-\eta)$. Consequently the magnitude of the
matrix element of $R\sin\theta$ in (9) is at least
$$
 \sqrt{3/8}-\tfrac14-
 \sqrt2\left(\tfrac1{10}+\frac{\eta}{1/2-\eta}
                           +\frac{\eta}{2/25-\eta}\right)
                     >\tfrac18 .
 \tag{12}
$$
Equation (11) gives the promised linear signal.

Finally, one can dispense with ideal time derivatives for the
statement about the power of $\delta$. The simple eigenvectors
are analytic locally by bounded perturbation and a resolvent
contour around each line. At each fixed time the same is true
of the fields by the bounded mass perturbation. Replace each
first derivative in (11) by a finite difference of step $h$.
The differences are uniformly bounded for small $h,\delta$.
Their derivatives with respect to $\delta$ at zero converge
strongly to the differentiated commutators. Indeed Duhamel's
formula for a bounded on-site $A$ gives
$$
 \partial_\delta\tau_h^\delta(A)
     =i\int_0^h\tau_{h-s}^\delta
               ([\partial_\delta H,\tau_s^\delta(A)])\,ds .
$$
Divide by $h$ and use strong continuity. Thus the first derivative
of the measured amplitude approaches the nonzero coefficient in
(11)–(12). Some fixed small step works. At least one word in that
finite combination has a nonzero derivative and all have zero
constant term. This proves the claimed intensity law. It also
shows why completeness as a yes-or-no statement need not provide
a well-conditioned measurement.

## 6. Calculating the pionic theory and testing a gap

The history inner product can be specified by numbers computed
without resolving a single energy level. Here is one explicit
finite-box prescription. It is generally expensive and nonlocal.
It makes the difference between specifying a pion theory and
establishing its completeness especially sharp.

For a thermal circumference $T>0$ arrange the insertions in a
specified order with positive Euclidean separations. Insert
$\exp(z_j P_j)$ and differentiate once in each $z_j$ at zero.
Project onto the gauge invariants and occupancy $n$ as in Section 4.
Use a Dyson expansion about $H_E=\kappa\sum D_e$ in the bounded
part $V+Q(A)$ of (2). At each interaction point insert
$\exp(y V)\exp(y Q(A))$ and differentiate once at $y=0$, with
an overall minus sign per interaction point. Integrate over its
ordered time, interleaving with the probes.

Here are the scalar rules for each term.

1. Between successive points use on every link the Haar heat
   kernel for $\kappa D_e$. Integrate the link configurations at
   the points with normalized Haar measure. At the trace seam use
   a gauge rotation $g$ integrated with normalized product Haar
   measure. In the convention
   $(\mathcal U(g)\psi)(U)=\chi(g)\Gamma(R_g)\psi(g^{-1}\cdot U)$,
   the last heat kernel ends at $g^{-1}\cdot U_0$ when the trace
   starts at $U_0$. Here $R_g$ rotates the one-particle colours,
   $\Gamma$ denotes its exterior powers, and
   $\chi(g)=\prod_x g_x^{-b/2}$ in the Abelian case, one otherwise.
2. Keep the scalar factors $e^{yV}$. Replace **all** fermion
   indices by the single coefficient
   $$
       \chi(g)\,[z^n]\det\!\left(1+z R_g B_m\cdots B_1\right).
       \tag{13}
   $$
   In chronological order the $B_j$ are the one-particle matrices
   $e^{z_j \rho_3 T^{a_j}}$ acting at the indicated site and as
   identity elsewhere, or $e^{y_j A(U_j)}$ at interaction points.
   The auxiliary $z$ is separate from all insertion variables.
3. Divide by the same sum with no probes. The zero-temperature
   limit gives the vacuum moments for a simple ground and the
   normalized ground-space trace in case of degeneracy. A chosen
   vector in a degenerate space requires boundary data. For
   example use long heat intervals on either side of a boundary
   wavefunction and normalize by its own propagation. The limit
   selects the normalized ground projection when nonzero. The
   trace in (13) is then replaced by matrix elements of the
   exterior power, namely minors.

The determinant identity follows by summing the traces of the
exterior powers of the ordered product. For fixed $T$, the
absolute contribution after the indicated differentiations at
interaction order $l$ is bounded, before thermal normalization, by
$$
     \operatorname{Tr}_{n} e^{-T H_E}
     \left(\prod_j \|P_j\|\right)
     \frac{(T\|V+Q(A)\|)^l}{l!}.
$$
Indeed use trace Hölder with exponents $T/s_i$ on intervals of
length $s_i$ and operator norms on the other factors. The trace
bound can use the kinematic space at fixed occupancy. This gives
a tail bound on the ordered series, without an assertion of
sign-free sampling or uniform efficiency as $T$ grows.
For polynomial plaquette interactions each fixed differentiated
term can alternatively be evaluated by expanding the heat kernels
in characters and contracting Haar projectors onto invariant
tensors. At strictly positive intervals the character sums
converge absolutely. The ordered time integrals use the heat
trace bound above after contraction.

The resulting ordered moments continue from positive separations
to the right half-planes of the successive time differences by
the spectral theorem. Taking imaginary boundary values gives
every real-time word in its chosen operator order, including
nonmonotone times. The microscopic representation proves positivity
of the resulting word metric. This is a specification by a full
moment sequence. It uses no independently fitted pion parameters.
In particular computing just the determinant for the **two-point**
function would discard most of the data.

### The spectral consequence

Let $P_0$ be the projection onto the **entire** zero-energy space
in the neutral representation, and use $W$ from Section 1. In
each complete case a lower bound $\mu>0$ on the neutral excitation
spectrum is equivalent to
$$
 \langle W\Omega,(e^{-sH}-P_0)W\Omega\rangle
                \le C_W e^{-\mu s},\qquad s\ge0 ,
 \tag{14}
$$
for every word, with a common $\mu$ and arbitrary finite $C_W$.
One direction is spectral calculus. For the other, any nonzero
spectral projection into $(0,\mu)$ has a nonzero component of
some word by density. Some subinterval with upper end less than
$\mu$ then contradicts (14) by positivity. One may recover $P_0$
matrix elements by the large-$s$ limit even without a rate.

This is where a gap estimate would add information. It is unnecessary
for generating the theory. In a hidden case (14) tests the generated
space only. For non-Abelian colour even the complete neutral result
needs control of *all* nonzero baryon sectors for a claim about
the full field space. Section 10 gives a sufficient argument
in infinite volume. No gap bound for the pure Yang–Mills
measure enters this proof.

## 7. Fixed spacing at infinite volume

Density in every finite box by itself does not pass to the limit.
For instance (11) would require a factor $1/\delta$ to recover
the odd measurement as $\delta\to0$. We now fix **all** couplings
in a complete case with $d=2$ or $3$ on $\mathbb Z^d$. We prove
the generation statement directly in a limiting representation.

Take $V$ to be a sum of uniformly bounded, finite-range
gauge-invariant multiplication terms with bounded incidence,
including the Wilson magnetic term. Use the algebra of bounded
operators on finite collections of links and sites, with the
fermion grading for disjoint supports. All interactions are even.
A neutral local observable commutes with the site gauge group and
total quark number. Put
$$
   \mathcal H_{\rm n}=\overline{\{A\Omega:
                       A\ \text{local, neutral}\}} .
$$
Here and below “neutral” includes gauge invariance. Charged pairs
connected by an arbitrary finite path are allowed.

Let $\Omega$ give a locally normal, stationary physical state in
a representation of the kinematic algebra, with nonnegative
excitation generator on $\mathcal H_{\rm n}$. Local normality means
that restriction to each finite collection of links and modes is
represented by a density matrix. We may work in the cyclic
kinematic representation. Local normality then holds on its whole
space by first testing vectors obtained with local operators.
Gauss's law means the finite-support gauge transformations fix
$\Omega$, with the background included. Write $N_R$ for the
fermion number on a growing cube $R$, and $K_R=cb|R|$ for its
capacity. The occupation hypothesis is
$$
 \lim_{R\uparrow\mathbb Z^d}
 \omega\{N_R\le m\ \text{or}\ K_R-N_R\le m\}=0
                 \qquad\text{for each fixed }m .
 \tag{15}
$$
This holds, for example, if the number density concentrates at an
interior value. Section 8 proves it for a family of ground states
without assuming concentration.

The dynamics of (2) is meant as the limit on bounded local
operators, with strong continuity in locally normal representations.
The electric energy is a sum of commuting single-link terms. The
interaction-picture terms have finite range and uniformly bounded
norms. The usual finite-range comparison thus applies with unbounded
single-link energies, as in
[Nachtergaele and Sims](https://arxiv.org/abs/1410.8174).
In detail one takes strong integrals in finite volume. In the
commutator estimate the successive even interaction supports must
overlap along a path to the changed boundary. On a bounded-degree
lattice the tail is bounded for a fixed initial support by a
constant times $\sum_{l\ge {\rm dist}/r_0}(C|t|)^l/l!$, with
interaction range $r_0$. This gives norm convergence on local
operators uniformly on compact time intervals. In a locally normal
representation the finite-volume strong continuities then pass
to the limit. The bounded first commutators used in Section 3 are
local, and their integrated identities pass by the same convergence.
No norm continuity for arbitrary single-link operators is needed.

Denote the von Neumann algebra of the time-translated pions by
$\mathcal A_\pi$. We first work on the larger kinematic space.
The span of histories from $\Omega$ lies in $\mathcal H_{\rm n}$,
because finite-volume dynamics preserves neutrality. We will
construct every neutral local action on $\mathcal H_{\rm n}$
from $\mathcal A_\pi$. The three steps are multiplication,
electric energy and local integral kernels.

### 7.1. All neutral multiplication operators

By Section 3 every oriented path bilinear is in $\mathcal A_\pi$.
Consider a finite connected graph $S$ containing at least two
independent cycles, and set $K=cb|S|$, counting vertices. On a
fixed link configuration act on the fermion space of $S$. At
almost every configuration and each occupancy $0<n<K$, the path
matrices act irreducibly, **before** imposing Gauss's law. Indeed
tree rotation is a unitary change of the matter basis. The
two-loop argument of Section 4 gives $\mathfrak{sl}_K$ on the
one-body modes and irreducibility on each exterior power. For
$U(1)$ a tree is sufficient. The two extreme occupancies have
only trivial off-diagonal path actions.

We spell out why the matrix coefficients of this pointwise
statement can be chosen in the generated algebra. Average
conjugation by finitely many path unitaries, their inverses and
the identity with symmetric, strictly positive weights. One can
use the exponentials of small multiples of the Hermitian real and
imaginary parts of the elementary hoppings and within-site
transfers. Choose the multiples so their logarithms recover the
generators. Equation (7) then gives the full path algebra.
On each finite matrix block the iterated average converges to the
orthogonal projection in Hilbert–Schmidt norm onto the commutant.
Indeed eigenvalue one requires invariance under every conjugation,
and the identity weight excludes eigenvalue minus one. For
number-preserving inputs this gives the normalized trace $\tau_n$
times identity on each block. The iterates are norm contractions.
Bounded pointwise convergence gives strong convergence in the
local regular representation and hence under local normality.

In tree coordinates, for three different labels $i,j,k$, the
traces include
$$
 \begin{split}
 \tau_n(Q_{ji}(1)Q_{ij}(w))
     &=\frac{n(K-n)}{K(K-1)}\operatorname{tr}_c w,\\
 \tau_n(Q_{ij}(1)Q_{jk}(1)Q_{ki}(1))
     &=\frac{c\, n(K-n)(K-n-1)}{K(K-1)(K-2)} .
 \end{split}                                                     \tag{16}
$$
The second trace requires one specified occupied colour mode and
two empty ones of the same colour. The first with $w=1$ detects
the nonextreme blocks. On them the ratio of the second to the
first gives $(K-n-1)/(K-2)$. Thus the occupancy projections and
the scalar invariant functions of the links, restricted to these
blocks, belong to the algebra. For the latter use (8)'s trace
separation argument.

Any bounded neutral matrix multiplier on the nonextreme blocks is
now available. The path monomials span each matrix fibre there.
One can select a basis measurably by the first nonzero Gram
determinant in a fixed enumeration. The Hilbert–Schmidt Gram
entries and inner products with the desired multiplier are
gauge-invariant scalars. Invert on sets where the inverse and the
coefficients are bounded, use finitely many choices at a time,
and exhaust the good set. The resulting matrices equal the desired
multiplier on those sets and zero elsewhere, so the operator norms
stay bounded. Haar-null exceptional configurations remain null
by local normality.

Finally enlarge $S$ around the original multiplier. The projections
onto the excluded extreme occupancies tend strongly to zero by
(15). In fact a fixed local operator can change $N_S$ by at most
the capacity of its finite matter support. Apply (15) first to
such vectors and then use density. This proves the claim without
an inverse bound on typical Gram determinants.

### 7.2. Recovering a single electric vacuum projection

Fix an edge $e=xy$ and two labels, one at each endpoint. Set
$Q=Q_{ij}(e)$. We can form
$$
          Q(t)=e^{itD_e} Q e^{-itD_e}
$$
inside $\mathcal A_\pi$. To see this, remove the finitely many
bounded interaction terms touching the two sites or the link.
Each removed term belongs to the algebra by Section 7.1.
The interaction-picture cocycle for this bounded change belongs
to the same algebra by its strong Dyson series, since the algebra
is invariant under the original time translations. In finite
volume this change leaves just the free electric evolution of $Q$.
Passing to the limit gives the claim after rescaling time by
$\kappa$. This argument does not require $D_e$ itself to be an
initial observable.

Average $Q^\dagger Q(t)$ as in Section 7.1 on graphs containing
both endpoints but **omitting the link** $e$. In $d\ge2$ they
can be connected and have two independent cycles while their
vertex sets grow to the whole lattice. The averaging unitaries
do not act on this link. The operator is a finite sum of fermion
matrices times bounded operators on the single omitted link.
The same trace as in (16) gives, on the nonextreme blocks,
$$
  \frac{n(K-n)}{K(K-1)}
     \sum_{a,b} U_{ab}^* e^{itD_e} U_{ab} e^{-itD_e}.
$$
Here $U_{ab}$ means multiplication by an entry of $U_e$ and the
star is its scalar adjoint. Divide by the known positive factor
on each finite graph and by $c$. The resulting
$K_e(t)$, extended by zero on the extreme blocks, has norm at
most one by unitarity of $U$. Remove the blocks by (15).

The uncut $K_e(t)$ commutes with both left and right translations
on that link. On each Peter–Weyl sector it is a scalar. On constants
this scalar is $e^{it C_F}$, where $D_e U_{ab}=C_F U_{ab}$. Only
constants have these values for every rational $t$. Indeed for a
unit vector $f$ in an eigensector of eigenvalue $C$, the scalar
is the characteristic function of the positive spectral measure
of $D_e-C$ summed over $U_{ab} f$ and divided by $c$. If it is
$e^{it C_F}$, every $U_{ab}f$ has eigenvalue $C+C_F$ or vanishes.
The product rule for $D_e=-\sum_j L_j^2$ therefore gives
$$
              \sum_j (L_j U)(L_j f)=0 .
$$
Use invariant derivatives with $L_j U=T_j U$. The Lie matrices
$T_j$ of the defining representation are complex-linearly
independent, so $L_j f=0$ for every $j$. Connectedness proves
the assertion. Intersecting the countably many spectral
projections yields $P_e$, the projection onto the constant on link
$e$, in $\mathcal A_\pi$. This step supplies independent electric
information that would be absent with frozen link coordinates.

### 7.3. Local kernels on physical states

For clarity we give the last step including boundary colour.
Let $X$ be a bounded neutral local operator. Surround its support
by a cube of vertices $I$ and take $E$ to be **all** links
incident on $I$, including those ending just outside the cube.
Write $\partial$ for the exterior endpoints. Add a finite set
$A$ of auxiliary matter sites outside $I$. Treat $X$ as an operator
on the links $E$ and matter in $I\cup A$, extending by identity.
Write $P_I$ for the average over the gauge transformations at
$I$, including any background. It acts on just these variables,
and is identity on $\mathcal H_{\rm n}$. The operator $X$
commutes with it.

Use the block of total occupation $n$ on $I\cup A$. With
$K_I=cb|I|$ and $K_A=cb|A|$, first require
$$
                 K_I/2\le n\le K_I/2+K_A .
                 \tag{17}
$$
There exists a constant-link unit vector $r$ in this block fixed
by the interior gauge group. Fill the negative-$\beta$ labels on
$I$ and place the remainder on $A$. For bounded vector-valued
functions $u,v$ in the same block fixed by that group, the
multipliers $F_u(U_E)=u(U_E)r^\dagger$ satisfy
$$
              F_u\left(\prod_{e\in E}P_e\right)F_v^\dagger
                       =|u\rangle\langle v| .
                 \tag{18}
$$
In this formula $r$ on the left is the constant matter column.
Integration against the constant kernel proves the equality.
The bounded vectors are dense, by truncating their pointwise
norm. The remaining issue is that each $F_u$ need not be invariant
at the exterior sites.

Choose a connected finite exterior graph, disjoint from $E$,
joining $\partial\cup A$ and containing two independent cycles.
This is possible in the complement of a cube for $d\ge2$.
Use its links $W$ to choose a measurable system of colour bases
$h_z(W)$ at the exterior sites. Under any exterior gauge rotation
$g$ it obeys
$$
               h_z(g\cdot W)=g_z h_z(W)\,\zeta ,
                 \tag{19}
$$
with a **common** central factor $\zeta$. For $U(1)$ use tree
transport from a root. For $SU(c)$ diagonalize the first root
holonomy with ordered distinct eigenvalues, use the nonzero
entries in the first row of the second to fix relative eigenvector
phases, then set the determinant to one. The ambiguity is precisely
the centre. Transport this basis down the tree. The exceptional
set has Haar measure zero.

At each $W$, conjugate $F_u$ by the exterior gauge action of $h(W)$
on the target links and matter. This is still a multiplication
operator. It is now gauge invariant everywhere. Indeed (19)
cancels the exterior gauge change, and a common central exterior
rotation acts as a global rotation times an inverse interior one.
The global rotation is scalar on the fixed-number block and
$F_u$ commutes with the interior action. The transformed multiplier
thus belongs to $\mathcal A_\pi$ by Section 7.1. The $P_e$ in
(18) are invariant under these rotations and do not act on $W$.
We have constructed the conjugated rank-one operator at every
such $W$.

Take finite-rank compressions tending strongly to $P_I X P_I$
in this number block, using an orthonormal basis of bounded
interior-invariant vectors. Their norms are bounded by $\|X\|$.
The conjugated compressions converge strongly by bounded
convergence in the exterior coordinates and local normality.
The limit is independent of the exterior bases since $P_I X P_I$
commutes with the exterior action. Sum over the blocks (17).
Let $I\cup A$ exhaust growing cubes at fixed $I$. The discarded
blocks have fewer than $K_I/2$ particles or holes, so (15) removes
them strongly. We have obtained $P_I X P_I$ and hence the action of
$X$ on every neutral physical vector. In particular $X\Omega$
is in the closed span of pion histories. This proves Theorem 2.

## 8. Ground states and the occupation hypothesis

Here we give one way of realizing the hypotheses of Theorem 2.
Take translation-invariant couplings with a uniformly bounded
finite-range magnetic interaction, and periodic boxes growing in
all directions. For $SU(c)$ minimize over **all** physical quark
numbers at zero chemical potential. For $U(1)$ Gauss's law fixes
the number already. Average the ground state over translations
and, if needed, over net quark number rotations.

The constant-link reference at half filling is a physical trial
state of energy at most a constant times volume. All bounded terms
together have norm at most another constant times volume. Thus
each electric expectation is uniformly bounded by translation
invariance and positivity. Finite-region restrictions are compact
in trace norm along a subsequence. Indeed an electric energy cutoff
on that region is finite rank, the discarded probability is
$O(1/\text{cutoff})$, and the off-diagonal trace norm is bounded
by twice its square root. A diagonal subsequence gives a locally
normal state on the lattice. Local Gauss transformations still fix
its cyclic vector. Dynamics convergence passes stationarity.
For neutral local $X$ the finite-box functions
$\omega(X^\dagger\tau_t(X))$ have positive energy support.
Testing against Schwartz functions and passing to the limit gives
the same support on the neutral cyclic space. This constructs the
nonnegative generator needed above, without an estimate of its
smallest positive energy.

For $U(1)$, Gauss's law expresses $N_R-K_R/2$ as the flux through
the surface. Cauchy–Schwarz and the uniform electric expectation
bound its second moment by $C|\partial R|^2$. Chebyshev gives
(15).

For $SU(c)$ we give a separate argument, since the total quark
number is global. Some on-site eigenvalue $M_j$ is positive.
Let $D_x^\dagger$ fill all $c$ colours of a single negative-energy
mode of this flavour. The product in fixed colour order is a
gauge-invariant determinant of norm one. Write
$F_R=f(N_R/|R|)$, where $0\le f\le1$ equals one on $[0,\epsilon/2]$,
is linear down to zero at $\epsilon$ and vanishes thereafter.
Only hops through the surface contribute to
$$
         \|[H,F_R]\|\ \le\ C\frac{|\partial R|}{\epsilon |R|}.
                 \tag{20}
$$
Indeed a single such hop changes $N_R$ by one. Use the ground
inequality for $D_x^\dagger F_R$ and average over the interior
sites $R^-$ whose neighbours lie in $R$. These inequalities hold
in each sufficiently large box and involve bounded local
commutators, so pass to the limit. They give
$$
 0\le |R^-|^{-1}\sum_{x\in R^-}
       \operatorname{Re}\omega(F_R D_x[H,D_x^\dagger]F_R)
              + C\,\frac{|\partial R|}{\epsilon |R|}.
                 \tag{21}
$$
On the empty neighbourhood of $x$ the compression of
$D_x[H,D_x^\dagger]$ is $-cM_j$. A hopping term either annihilates
that configuration or leaves a particle outside the filled mode.
The operator has uniformly bounded norm and is supported at $x$
and its neighbours. With $p_x$ the nonempty-neighbourhood
projection, the error from replacing the local operator in (21)
by $-cM_j$ is at most
$C\|F_R\Omega\|\|p_x F_R\Omega\|$ for each site.
Use $\sum_{R^-} p_x\le (2d+1)N_R$ and the support of $f$. After
averaging, the error is bounded by
$C'\sqrt{\epsilon}\,\omega(F_R^2)$. Choose $\epsilon$ fixed
so this coefficient is less than $cM_j/2$. Equation (21) gives
$\omega(F_R^2)=O(|\partial R|/|R|)$. Removing all colours of
a positive-energy mode in a nearly full region gives the same
estimate for the hole count. This proves (15).

The last proof uses the freedom to compare with a state differing
by a baryon. It does not impose that comparison on a prescribed
canonical sequence. For a state obtained at fixed total quark
number, (15) itself suffices. The observable representation in the
theorem always uses **neutral** actions on the selected state,
even if the ground-state search included other sectors.

## 9. Exactly which states are hidden on a spatial square lattice?

For the equal doublet in $2+1$ dimensions the symmetry test has
a converse. The following strengthens the “hidden sector” entry
of the table. Use the same $\mathcal R$ as in Section 4, with
each magnetic term invariant under conjugation of the links.

**Theorem 3.** In a box with at least two independent cycles
(one suffices for $U(1)$), histories of an energy eigenvector of
definite $\mathcal R$ span its **entire** sign sector at half
filling. On the infinite square lattice, under the assumptions
of Theorem 2 with an $\mathcal R$-invariant state, the histories
span the $\mathcal R$-even neutral space. Thus in (9) at equal
masses the obstruction is exactly the missing sign sector.

The proof tracks the reversal of a path. We give the changes to
the multiplication and electric arguments explicitly because
pseudoreal colour behaves differently from complex colour.

### Paired transports and their fibres

Use a basis in which $J\otimes1_s$ is a signed permutation and
write $\hat i$ for the partner of label $i$. In tree gauge, with
$w$ any word in the holonomies, the one-body matrices available
include
$$
   L_{ij}(w)=E_{ij}\otimes w
               -\Theta(E_{ij})\otimes w^{-1},\qquad i\ne j.
 \tag{22}
$$
Here the transpose with $J\otimes1_s$ acts on all site and
internal labels blockwise in the sense of (4). We use the same
notation for the bilinear when taking exterior-power traces.
Equation (5) gives the initial edges after resolving spin as in
Section 3. The path-extension bracket for a product from $i$
through $j$ to $k$ gives the paired result when $i\ne k$ and
$j$ avoids $i,k,\hat i,\hat k$. This leaves a choice at each step
among the eight labels on a site.

For $U(1)$ or $c\ge3$ the generic holonomy representation of the
free group and its complex conjugate are inequivalent irreducibles.
Irreducibility follows as in Section 4. A nonreal trace of the
first generator excludes equivalence. The zero set of its
imaginary part has Haar measure zero since that function is real
analytic and not identically zero. The span of
$w\oplus\bar w$ is therefore the direct sum of the two full
matrix algebras. Indeed it is an adjoint-closed algebra with
scalar commutant on each block and no cross intertwiner, so
the finite-dimensional double commutant gives the assertion.
Transpose the second entry as a linear operation. At this
configuration (22) can now separate orientations, giving
$\mathfrak{sl}_K$ on the $K$ one-body modes as before. This
pointwise separation does **not** by itself separate a
configuration from its conjugate in the observable algebra.

For $SU(2)$ colour write $\epsilon=i\sigma_2$. Now
$w^{-1}=\epsilon w^T\epsilon^{-1}$. The one-body algebra is
orthogonal for the symmetric form with matrix
$(J\otimes1_s)\otimes\epsilon$ repeated at all sites. In fact it
is the whole complex orthogonal Lie algebra. Group a pair of
partner labels and their colours into one nondegenerate block.
Between any two different blocks (22) spans every off-block matrix
with its negative form-transpose, since the $w$ span all colour
matrices. In an orthonormal basis for the form, bracketing
rotations through an index in a different block gives all
within-block rotations too.

Here the link conjugation is the global colour rotation by
$\epsilon$. Composing $\mathcal R$ with the inverse **gauge
rotation** leaves a particle-hole map $\mathcal J$ acting only
on matter via the symmetric form just given. In an orthonormal unitary basis reducing this symmetric
unitary form to the identity it sends each occupied set to its
complement up to phase. It commutes with the rotations. On
$\bigwedge^n$ the rotation commutant is scalar unless $n=K/2$,
when it is spanned by $1$ and $\mathcal J$, phased to square
to one. Indeed diagonal sign changes with an even number of minus
signs distinguish all subsets except complementary pairs. Signed
permutations of determinant one are transitive at fixed size.
The diagonal of a commuting operator is therefore scalar, and
its possible complementary part becomes diagonal on multiplication
by $\mathcal J$. In the middle degree the generated associative
algebra is exactly the two full sign blocks. The normalized traces
on the two blocks coincide on products of fewer than $K/2$
bilinears. Such a product cannot take an occupied subset to its
complement, so its trace with $\mathcal J$ inserted vanishes.

### What the scalar coefficients distinguish

Apply the averaging of Section 7.1 using the paired generators.
Take three labels with all six labels and partners distinct, and
write $F_n=n(K-n)/(K(K-1))$. The scalar averages include
$$
 \begin{split}
 \tau_n(L_{ij}(1)^\dagger L_{ij}(w))
           &=2 F_n\operatorname{Re}\operatorname{tr}w,\\
 \tau_n(L_{ij}(w)L_{jk}(1)L_{ki}(1))
           &= F_n\left(\operatorname{Re}\operatorname{tr}w
                +i\frac{K-2n}{K-2}\operatorname{Im}\operatorname{tr}w\right).
 \end{split}                                                     \tag{23}
$$
The forward cycle gives the first term of the count in (16)
with $K-n-1$ choices for the last empty place. For the reverse
cycle the minus from exchanging two occupied modes cancels the
three orientation signs and the corresponding factor is $n-1$.
Mixed cycles have zero trace. The same averages hold in the
middle-degree sign blocks for two colours by the preceding
degree test.

At nonextreme filling these functions distinguish precisely the
orbits under gauge and
$(n,W)\mapsto(K-n,\bar W)$ on the generic set. The first at
identity gives the unordered occupancies. All real traces together
give the character of $W\oplus\bar W$ up to the factor two.
The trace-separation argument of (8) and irreducibility therefore
determine $W$ up to conjugation by a unitary and complex
conjugation. For complex type and unequal occupancies the last
term of (23) fixes which occupancy accompanies which tuple. For
two colours complex conjugation is already a gauge change.
These separating functions supply all bounded measurable invariant
scalar coefficients on the generic set. Indeed the countable trace
coordinates are a continuous injection there on the orbit space.
The generic set is a countable union of compact invariant subsets,
by imposing positive lower cutoffs on the eigenvalue separations,
the required matrix entries and, in complex type, the absolute
imaginary trace. On each compact quotient the coordinate map is a
homeomorphism to a compact image. Its inverse is therefore
measurable on their union.

The Gram construction in Section 7.1 now gives all neutral
**$\mathcal R$-invariant** multiplication operators away from
the extreme blocks. Take the Gram trace over the whole occupancy
block, including both signs in the two-colour middle degree.
It is an invariant scalar function under the paired identification.
The target at that degree must commute with $\mathcal J$, exactly
the matrix algebra available there. For a finite physical box
these statements can first be made in the kinematic space and
then restricted, since all generating operations commute with
the gauge group and number.

### Restoring electric information

In the finite box the total bounded part of (2) is among these
multipliers at half filling. In the algebra jointly generated by
the pion histories and the time unitaries one can remove it by
bounded perturbation. The spectral projection of the remaining
electric sum onto constants is then available. A constant matter
reference of each sign exists. For one take $v$, for the other
apply $Q_x(\rho_2\otimes1)$ to $v$ and normalize. This operator
is odd under $\mathcal R$ and connects the two $\beta$ eigenspaces.
For two bounded physical vectors of a common sign use the
reference of that sign in (18), now on the whole box. The two
multipliers are neutral and invariant under $\mathcal R$.
This gives every rank-one action in that sign space. The
history span of the initial eigenvector reduces the joint
algebra as in Section 4, proving the box assertion.

For the infinite lattice remove the local interactions as in
Section 7.2, using (15) to discard the extreme occupancies.
They are all $\mathcal R$-invariant. Instead of the oriented $Q$,
use its paired form on one edge in the electric calculation.
After averaging on graphs avoiding the link, the two diagonal
contractions give $cF_n$ times the sum of $K_e(t)$ and its version
with $U$ replaced by $\bar U$. Mixed contractions vanish. The
two-colour middle-degree trace again agrees because only two
bilinears occur. Divide by $2cF_n$. The resulting average of two
characteristic functions takes the constant-mode values for all
times only if both measures are concentrated at $C_F$. Hence
the same $P_e$ follows.

In (18) the exterior system of bases must now also respect
$\mathcal R$.

* For complex type split the exterior configurations into two
  sets by the sign of the imaginary trace of the first exterior
  holonomy. Their union has full measure. Construct the
  gauge-invariant multipliers as in (19) on the positive set
  and extend each to the negative set by $\mathcal R$. This
  gives allowed multipliers, since $\mathcal R^2$ acts trivially
  on number-preserving operators. In the sum of the resulting
  kernels the first set gives the desired $P_I X P_I$ restricted
  to (17), and the other its transform, which is the same when
  $X$ is invariant. The interval (17) is symmetric under
  particle-hole exchange.
* For two colours use $\mathcal J$, which commutes with the
  exterior gauge action and leaves link coordinates unchanged.
  Pair the two distinct occupancies $n$ and $K-n$ by adding the
  $\mathcal J$ transform of each multiplier in the other block.
  Cross terms in (18) vanish by number. At half filling use
  references of the two signs as in the finite proof, now with
  the auxiliary sites half filled too. Compress within each
  sign since the target commutes with $\mathcal J$.

Removing the occupation restrictions as in Section 7.3 gives
every invariant neutral action. Averaging a neutral local operator
with its transform projects its vacuum vector to the even sector.
This proves Theorem 3.

## 10. Detecting a gap even when a single state is invisible

A useful consequence of spectral additivity is that a missing
charge need not prevent a **gap test**. We give the argument
because the order of the limits and the symmetry of the vacuum
are important here. For the related relativistic background see
[Borchers, *On the Gap in the Spectrum of the Translations*](https://doi.org/10.1007/s00023-002-8609-6).
The proof below uses spatial separation of local fields. It
requires neither a particle pole nor a scattering construction.

In an infinite lattice write $\Delta_\pi$ for the infimum of
strictly positive spectral support in the space generated by
pion histories. Let $\Delta_{\rm loc}$ use the space generated
by all bounded local **gauge-invariant fields**, including fields
of nonzero global quark number for $SU(c)$. Use the full
zero-energy projection as in (14) and allow a zero infimum.
Suppose the following additional conditions hold.

1. The ground state is invariant under spatial translations
   and global quark number, has positive energy on the local
   field space, and clusters under large spatial translations
   of gauge-invariant local fields.
2. There is an unbroken charge reversal commuting with time
   evolution. In the complete cases it suffices to have a
   symmetry taking each local charge to its opposite. In the
   equal-doublet case of Theorem 3 use $\mathcal R$ itself.

For (2) with $V(\bar U)=V(U)$ and real diagonal masses the first
kind of charge reversal can be obtained by the particle-hole
rule of Section 4 with spinor matrix $\rho_3$ in $d=1,2$ and
$\rho_2\otimes i\sigma_2$ in $d=3$, acting trivially on flavour.
Indeed the conjugated transpose reverses $\beta$ and fixes each
$\alpha_j$. The Hamiltonian symmetry still requires a vacuum
choice. One can average ground states to impose symmetry, but an
average need not cluster.

**Theorem 4 (two-sided gap test).** In the complete cases of
Theorem 2 and the sign sector of Theorem 3, under these additional
hypotheses,
$$
             \boxed{\quad \tfrac12\Delta_\pi
                    \le \Delta_{\rm loc}\le\Delta_\pi .\quad}
             \tag{24}
$$
In the complete Abelian cases there are no other local charge
sectors, so equality holds without the additional hypotheses.

*Proof.* Write $\sigma_x$ for spatial translation and $\mu_A$ for
the energy measure of $A\Omega$. For a local gauge-invariant
operator $A$ of definite quark number and a partner $B$ of
opposite number, put $Y_x=A\sigma_x(B)$. At fixed real time $t$,
graded locality in the limit $|x|\to\infty$ and clustering give
$$
 \lim_{|x|\to\infty}
    \omega(Y_x^\dagger\tau_t(Y_x))=
       \omega(A^\dagger\tau_t(A))\,\omega(B^\dagger\tau_t(B)).
 \tag{25}
$$
Indeed passing the distant adjoint through two fields of the
same parity gives positive sign. For fixed $t$ approximate the
evolved fields in norm by local ones as in Section 7. The
identity of characteristic functions gives weak convergence of
the positive finite measures to $\mu_A*\mu_B$, with the masses
checked at $t=0$.

In the complete cases take $B$ to be the charge reverse of $A$.
The vector $Y_x\Omega$ is neutral, hence in the pion space by
Theorem 2. Also $\mu_B=\mu_A$. In the sign case, a neutral field
can first be resolved into its two $\mathcal R$ parities. Pair an
odd field with itself to obtain an even product. For a field of
nonzero number take $B=\mathcal R(A)$ and use
$(Y_x+\mathcal R(Y_x))/\sqrt2$. The cross correlations vanish in
the limit. Each factors as in (25) into expectations carrying twice
the original nonzero number and its opposite. The two diagonal
terms agree. Thus every missing type has a test in the pion
space whose limiting measure is $\mu_A*\mu_A$.

The closed set $\{0\}\cup[\Delta_\pi,\infty)$ contains those
limit supports. For each $E>0$ in the support of $\mu_A$, every
neighbourhood of $2E$ has positive convolution measure. Thus
$2E\ge\Delta_\pi$. Local fields decompose into finitely many
quark-number components and their images span densely by
definition. This proves the lower bound. The upper bound is
inclusion of the measured subspace. $\square$

A sufficient condition for the clustering used here is uniqueness
of the zero-energy vector up to scalars on the local field space.
For two local fields take a weak operator limit along a subnet
of translations to spatial infinity. The corresponding limiting
two-point function of time has positive frequency support in
one order and negative in the reversed order. Asymptotic graded
commutation relates them at every fixed time. Thus the representing
finite measures have support only at zero. With the stated
uniqueness the zero-energy matrix element factors through the
vacuum, and all subnets have this same limit. In the complete
case only clustering of the neutral products in (25) is needed.
There uniqueness on the neutral space suffices.

This argument also works for a continuum local field theory with
the specified bounded local fields, spacelike graded locality,
positive energy and the same density, symmetry and clustering
properties. In a Lorentz-invariant vacuum the bottom positive
energy over the whole momentum spectrum agrees with the mass
threshold, including a zero infimum from a massless shell. The
required density after cutoff removal remains open.

### Sharpness and the role of charge reversal

On an infinite lattice put two free fermion species of charges
$+1,-1$ with one-body energies
$$
   \varepsilon_\pm(k)=m+2J\sum_j(1-\cos k_j)\mp\nu,
   \qquad J,m>0,\quad 0\le\nu\le m .
$$
Use the empty Fock vacuum and compare all net-neutral observables
with the field space. At $\nu=0$ the two gaps are $2m$ and $m$.
Thus the factor two is sharp for the general charge argument.
Turning on $-\nu Q$ leaves **every** neutral vacuum moment
unchanged. At $\nu=m$ the positive-charge spectrum reaches zero
while the neutral threshold stays $2m$. The single zero of the
dispersion carries no normalizable zero mode in infinite volume.
Here charge reversal has been lost. The example explains precisely
why a conclusion about individual charged gaps from neutral
data needs input about their partners. It is an illustration of
the charge argument. It makes no phase prediction for (2).

Theorem 4 concerns the vacuum representation generated by local
fields. A sector requiring a boundary flux or an infinite dressing
is outside its assumptions. The separation in (25) is taken in
infinite space first. No analogue of (24) for an arbitrary finite
box follows from this argument.


## 11. Checks and limits of the result

The accompanying `check_algebra.py` works on a star of one edge
per spatial axis. Tree gauge sets its links to one. Starting
from the actual pion matrices and their first commutators with
the one-body matrix of (2), it computes Lie ranks modulo 65537
with $i=256$. A nonzero modular minor is a lower bound over
$\mathbb C$. The upper bounds are tracelessness and, in the
protected cases, (4) with spin included.

| $d$ | Flavours and inputs | Matrix size | Rank |
|---:|---|---:|---:|
| 1 | Equal doublet, triplet | 8 | 36 |
| 1 | Split doublet or extra singlet | 8 | 63 |
| 2 | Equal doublet, triplet | 24 | 300 |
| 2 | Split doublet or extra singlet | 24 | 575 |
| 3 | Equal doublet, triplet | 32 | 1023 |
| 1 | Equal triplet of flavours, octet | 12 | 143 |
| 2 | Equal triplet of flavours, octet | 36 | 1295 |

These are single-particle spin and flavour checks. Sections 4
and 7 address the independent gauge variables.
The script `check_square.py` uses rational arithmetic for the
bounds (10)–(12). A separate Fourier illustration at zero hopping
puts the first three rotor energies at $-0.113785$, $0.979256$
and $1.092825$. The proof uses the full rotor tail.

Three limits deserve special attention.

* At fixed spacing a dense algebra can require long words and
  very large coefficients. In (11) a uniform signal from that
  particular measurement costs a factor growing as $1/|\delta|$.
* Cutoff removal changes the question. The first derivatives
  and equal-site brackets used above can depend on contact terms
  or fail to have the same limits as renormalized smeared fields.
  A decisive test is to approximate a specified physical glue or
  singlet source by pion histories with error controlled uniformly
  along the same scaling trajectory. The proof does not establish
  this for four-dimensional QCD.
* An ordinary local pion Lagrangian is a separate proposal for the
  moments. Matching its low-momentum coefficients requires spectral
  and dynamical information. A positive mass gap alone would not
  produce those coefficients or eliminate the symmetry in Section 5.
  Conversely (14) is a way to **use** a proved equivalence to test
  a gap, with the same charge and volume qualifications.
