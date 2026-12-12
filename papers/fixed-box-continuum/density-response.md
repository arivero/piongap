---
title: "How a quark mass reveals a hidden neutral line"
subtitle: "A positive transition bound and three one-time sources in the open colour box"
date: 12 December 2026
---

## Abstract

At zero quark mass every single quark density misses one of the
two neutral states at twice the fundamental frequency of the open
one-flavour $SU(3)$ box. We calculate its response to a uniform
staggered mass. Its first density amplitude has derivative at least
$\sqrt2 L/(3\pi)$ in a fixed phase, throughout $0<gL\le15$.
Two vacuum density measurements determine the derivative independently.
The sign follows from spatial reflection positivity and a fixed
three-colour determinant in each external colour field. The energy
splitting of the two states has no linear term. In particular at
$gL=8$, two cosine densities and one nearest-neighbour hopping
current span the three excited neutral directions below $5\pi/(2L)$
after spectral projection, for all sufficiently small nonzero masses.
The normalized projection remains bounded away from zero as the mass
returns to zero through nonzero values.

## 1. The measurements

Use one spatial interval of length $L$, zero exterior flux and
colour singlets. The even chain has spacing $a=L/N$, hopping
$1/(2a)$, mass $(-1)^j m$ starting at site one, and electric
coefficient $g^2a/2$ with $\operatorname{tr} T^A T^B=\delta^{AB}/2$.
Take the spatial continuum limit first. Write $\omega=\pi/L$.
We consider the neutral sector. All energies in comparisons of
levels are relative to its ground energy.

On the doubled interval take signed orbitals
$s\in\mathbb Z+1/2$ with negative orbitals filled in the massless
free sea $|f\rangle$. Let
$$
 A_k=\sum_s:c_{s-k}^\dagger c_s: ,\qquad
 b_k=\frac{A_k}{\sqrt{3k}},\qquad
 R_k=\frac{A_k+A_{-k}}2=\frac{\sqrt{3k}}2(b_k+b_k^\dagger)
 \quad (k>0).
$$
Colour indices are summed. Colons refer to $|f\rangle$. $A_{-k}=
A_k^\dagger$ and $[b_j,b_k^\dagger]=\delta_{jk}$. The normalization
of $R_k$ is that of quark number, three per baryon.
Write $H_m$ for the physical Hamiltonian and $\Omega_m$ for a
normalized ground vector. Define
$$
 r_k(m)=\langle\Omega_m|R_k|\Omega_m\rangle,\qquad
 R_k^\circ=R_k-r_k(m) .
$$
Keep the **massless** subtraction when measuring $r_k$. If the
free sea at the running mass has already been subtracted, restore
$3m/(2\sqrt{m^2+(k\omega/2)^2})$ for each odd $k$.
Indeed only the two signed modes $\pm k/2$ form a mass block
connected by the cosine. This restoration affects the disconnected
one-point term and leaves the connected field unchanged.

At zero mass the [charge oscillator](https://github.com/arivero/piongap/blob/2bf06e3fea1bac57deb62c52188712821d3e8c63/papers/fixed-box-continuum/massless-charge-tower.md)
is independent of the interacting colour factor. With
$\Omega=\Omega_0$ set
$$
 |1\rangle=b_1^\dagger\Omega,\qquad
 X=b_2^\dagger\Omega,\qquad
 Y=(b_1^\dagger)^2\Omega/\sqrt2.
$$
The excitation energies are $\omega,2\omega,2\omega$.
The [colour gap estimate, §5](https://github.com/arivero/piongap/blob/2bf06e3fea1bac57deb62c52188712821d3e8c63/papers/fixed-box-continuum/charge-supercurrent.md#5-isolating-the-doublet-without-truncating-the-currents)
gives a simple colour vacuum with nonzero free sea overlap and
$\Delta_c>2\omega$ for $0<gL\le15$, with $\Delta_c>3\omega$ for
$7\le gL\le12$. In the first range the three displayed states
exhaust the first two neutral excitation energies.
Every $R_k\Omega$ is orthogonal to $Y$.

**Theorem.** For $0<gL\le15$ the two grade-two branches $X_m,Y_m$
are simple in separate symmetry sectors near mass zero. Their
energies are even in $m$. In real phases continuing those above,
write $a_k(m)=\langle Y_m|R_k|\Omega_m\rangle$. Then
$$
 \boxed{\displaystyle
 a_1'(0)=\frac{r_1'(0)-r_3'(0)}{3\sqrt2}
             \ \ge\ \frac{\sqrt2}{3\omega} .}
 \tag{1}
$$
In particular the unphased test for the inelastic weight is
$$
 |a_1(m)|^2=\frac{[r_1(m)-r_3(m)]^2}{18}
               +O((m/\omega)^4).
 \tag{2}
$$
Its quadratic coefficient in $m/\omega$ is at least $2/9$.
This resolves a transition that vanishes identically in the
massless theory. It does not determine the sign of a quadratic
energy splitting. For any odd $k>0$ put $y_k=k r_k'(0)$ and
$y_{-1}=-y_1$. The more general prediction is
$$
 a_k'(0)=\frac{k(2y_k-y_{k-2}-y_{k+2})}{3\sqrt2(4-k^2)} .
 \tag{3}
$$
Even $k$ cannot excite $Y_m$ from the ground state. All small-mass
statements are at fixed $g,L$ and the neighbourhood may depend on
both. Section 6 gives the three-source consequence and §7 discusses
the different degeneracy at $g=0$.

## 2. Symmetry and a differentiable family of forms

The massless free grade is $F=\sum_s s:c_s^\dagger c_s:$ and the
quark charge is $Q=A_0$. Multiplying $c_s^\dagger$ by
$(-1)^{s-1/2}$ implements $U=\exp(i\pi(F-Q/2))$.
Particle–hole conjugation $C$ sends $c_{s,i}\mapsto c_{-s,i}^\dagger$.
Both preserve the free sea up to phase and reverse the sign of the
mass coupling $-m\sum_s c_{-s}^\dagger c_s$. The first sends
$A_k$ to $(-1)^k A_k$, the second to $-A_k$. The colour currents
acquire the same mode sign under $U$, and their generators change
to $-(T^A)^{\mathsf T}$ under $C$. Thus both preserve the electric
form. The product $UC$ is a symmetry at fixed mass. In the neutral
sector take its square and the sea phase to be one. Relative to the
ground state, $X$ has negative $UC$ parity and $Y$ positive.
The two can split but cannot mix. Under $U$ both have the same sign
as the vacuum. These transformations carry over to the rotated
massive orbitals below, with $U$ and $C$ separately relating the
two signs of $m$.

### Why ordinary perturbation theory needs a qualification

The formal mass derivative creates a single quark–hole pair with
an infinite sum of squared amplitudes even on the free sea. We
need derivatives of matrix elements between
a finite set of states, without assuming the derivative maps those
states into Hilbert space.

Use the [fixed-box forms](https://github.com/arivero/piongap/blob/2bf06e3fea1bac57deb62c52188712821d3e8c63/papers/fixed-box-continuum/paper.md)
in the common excitation labels of the **massive** free sea. At
$s>0$ put $p_s=\omega s$, $E_s=(p_s^2+m^2)^{1/2}$ and use the
one-body rotation
$$
 W_{s,m}=\begin{pmatrix}\cos\theta_s&\sin\theta_s\\
                -\sin\theta_s&\cos\theta_s\end{pmatrix},
 \qquad \theta_s=\tfrac12\arctan(m/p_s).
$$
It diagonalizes $p_s\sigma_z-m\sigma_x$ in the ordered signed pair.
Here $F$ labels the same diagonal free grade at every mass.
Write $G=1+F$. In these coordinates the free excitation forms
are even and analytic, with common form norm $\|G^{1/2}\cdot\|$.
The difference $W_m-I$ is analytic in Hilbert–Schmidt norm near
zero, since the block differences are bounded by $C|m|/p_s$
in a common complex disk. In analytic continuations use the
transpose for the inverse of the real rotation.

For the colour current $J_k^A$ of the $k$th cosine the transformed
one-body matrix differs from the original by an analytic
Hilbert–Schmidt matrix of norm $O(|m|/\omega)$ uniformly in $k$.
Its colour trace is zero. Second quantization of the difference
has the same order as a map from $D(G^{1/2})$ to Hilbert space.
Indeed the number-preserving part is bounded by the one-body norm
times the excitation number, whose square is at most a constant
times $F$. Pair annihilation is bounded by the Hilbert–Schmidt
norm times the square root of the expected excitation number on
unit vectors, by Cauchy–Schwarz in the particle label. Pair
creation obeys the corresponding bound with the vacuum term
included by the pair commutator. The unrotated current in this
norm is $O(\sqrt k)$, from its $k$ crossing orbitals.
Consequently the change in the vacuum-subtracted electric squares
is real analytic as a sandwiched form by
$\sum k^{-2}\sqrt k<\infty$. The subtraction scales the same way
and is even by $U$. These statements give analyticity of the
Hamiltonian forms in the massive coordinates.

For a fixed $k$ the same argument applies to $R_k$, including the
explicit sea term in §1. A shifted form at $m=0$ is coercive on
$G$. Invert its sandwiched matrix and use a Neumann series for small
$m$, also on spectral contours around isolated levels. This gives
analytic projections into the form domain. Apply each projection to
the initial state and normalize, working separately at fixed $UC$
parity. The matrices can be taken real in the signed occupation
basis by the colour completeness relation. These choices give even
excitation energies and odd $a_k,r_k$ for odd $k$ by $U$.
The vector derivatives just obtained are in the rotating coordinates.

### A finite-shell derivative rule

For $J>0$ define on the massless Fock space
$$
 S_J=\sum_{0<s\le J}
       \frac{c_s^\dagger c_{-s}-c_{-s}^\dagger c_s}{2\omega s},
 \qquad V_J=-\sum_{|s|\le J}c_{-s}^\dagger c_s .
$$
Then $[\omega F,S_J]=-V_J$. The finite operator $S_J$ preserves
the free form domain and tends to a skew map $S$ from that domain
to Hilbert space by the Hilbert–Schmidt estimate. For massless
eigenvectors $i,j$ of energies $E_i,E_j$, differentiation in
the rotating coordinates gives
$$
 \dot H_{ij}=V_{ij}+(E_i-E_j)S_{ij},\qquad
 V_{ij}=\lim_{J\to\infty}\langle i|V_J|j\rangle .
 \tag{4}
$$
Indeed, the differentiated interaction is the form limit of
$[H_{\rm el},S_J]$ by the same uniform bounds, since truncating
the rotation derivative costs $O(J^{-1/2})$ in Hilbert–Schmidt
norm. On the finite-shell rotation this follows by differentiating
the current squares, including the zero derivative of the subtraction.
The free excitation derivative is zero. Using the full massless
eigenvalue equations on $S_J i,S_J j$ now gives (4).
For $R_k$ the derivative is the limit of $[R_k,S_J]$ including
the scalar contact from normal ordering.

In a derivative of $\langle i_m|R_k|j_m\rangle$ the $S$ terms
from the two states cancel this contact and the rest of the
observable commutator. Explicitly, the coefficient of state $i$
in the rotating derivative of $j$ for distinct energies is
$V_{ij}/(E_j-E_i)-S_{ij}$. The diagonal skew term vanishes in
real phases, and opposite parities do not mix. For the transitions
below $R_k$ acts on either external state by finite oscillator
raising and lowering, leaving the colour vector unchanged. Thus
only finitely many intermediate matrix elements of (4) are used.
This proves the usual first-order insertion rule for these
observables, in spite of the divergent norm of $V_J|f\rangle$.

## 3. Evaluating the only required mass insertions

Set $\vartheta=\omega x$, $0<x<L$, and use
$$
 \chi_i^\dagger(x)=(2L)^{-1/2}\sum_s c_{s,i}^\dagger e^{i\omega s x},
 \quad O(x)=\sum_i\chi_i^\dagger(x)\chi_i(-x),\quad
 h_x=2\sin\vartheta/\omega,\quad b_x=1/(2\pi i h_x).
$$
Define $S(\vartheta)=\langle O(x)\rangle_\Omega/b_x$, distinct
from the infinitesimal rotation $S$ in §2. The
[complementary-minor identity, Eqs. (6)–(7)](https://github.com/arivero/piongap/blob/2bf06e3fea1bac57deb62c52188712821d3e8c63/papers/fixed-box-continuum/complementary-minors.md#a-normal-ordered-bilocal)
gives the following action on the common oscillator after taking
the ground matrix element in the colour factor.
$$
 O(x)\ \longmapsto\ b_x S(\vartheta) E_+(\vartheta),\qquad
 E_\pm=\exp\left(\pm i\sum_{k>0}\alpha_k b_k^\dagger\right)
       \exp\left(\pm i\sum_{k>0}\alpha_k b_k\right),
 \quad
 \alpha_k=\frac{2\sin(k\vartheta)}{\sqrt{3k}} .
 \tag{5}
$$
This follows by commuting the total currents through $O$ and
fixing the remaining scalar on the oscillator vacuum.
The function $S(\vartheta)$ is real, since $C$ takes $O$ to
$-O^\dagger$ at separated folded points. Also $U$ takes $O(x)$
to $-O^\dagger(L-x)$ by antiperiodicity, so
$S(\pi-\vartheta)=S(\vartheta)$.
The relative vertex bound and the wall argument in
[§§4–5 of that calculation](https://github.com/arivero/piongap/blob/2bf06e3fea1bac57deb62c52188712821d3e8c63/papers/fixed-box-continuum/complementary-minors.md#4-continuum-domains-and-removal-of-the-cutoff)
give continuity with endpoint values three. Section 4 will show
the stronger pointwise inequality $S(\vartheta)\ge3$.

The mass form between finite common oscillator states over this
colour vector is
$$
 V\ \longmapsto\
 i\int_0^\pi \frac{S(\vartheta)}{4\pi\sin\vartheta}
                  (E_+-E_-)\,d\vartheta .
 \tag{6}
$$
On finite free grades this is the Fourier identity
$V=-\int_0^L(O+O^\dagger)\,dx$. The constant contractions cancel
and the cosine integral selects $s+t=0$ on the two signed labels.
To pass to the ground vector, use the massless regularity
$\Omega\in D(G^\gamma)$ for $2/3<\gamma<1$ proved in the
complementary-minor calculation, Eq. (11). The same holds after
adding a fixed number of fixed oscillator modes. The mass
matrix elements are continuous in that norm. Indeed writing
$p_s^{\rm ann}$ for the annihilator of a positive massless particle,
$$
 \sum_{s>0}\|p_s^{\rm ann} v\|
 \le \left(\sum_{s>0}s^{-2\gamma}\right)^{1/2}
                  \|F^\gamma v\|,
$$
per colour, since the sum of occupied $s^{2\gamma}$ is bounded by
$F^{2\gamma}$. In each vacuum pair term put this annihilator on
the appropriate bra or ket and bound the other fermion by one.
On the right of (6), the relative expectation converges uniformly
under finite colour grade approximation by the same vertex bound.
Each required odd common matrix element carries at least one sine,
which cancels the endpoint denominator. The colour approximants
can be taken invariant under $C$. This proves (6) in the sense
needed for (4).

### A cancellation between the two state derivatives

Write $|k\rangle=b_k^\dagger\Omega$, $u_k=\langle k|V|\Omega\rangle$.
Using (6) and differentiating the vacuum expectation gives
$$
 u_k=-\frac1{\pi\sqrt{3k}}\int_0^\pi
       S(\vartheta)\frac{\sin(k\vartheta)}{\sin\vartheta}\,d\vartheta,
 \qquad
 r_k'(0)=-\frac{\sqrt{3/k}}\omega u_k .
 \tag{7}
$$
For odd $k$ put $v_k=\langle Y|b_k V|\Omega\rangle$,
where this denotes the matrix element with bra
$(b_k^\dagger Y)^\dagger$. The normal-ordered vertex contributing
to $v_k$ has polynomial $(i\alpha_k)(i\alpha_1)^2/\sqrt2$.
This includes the multiplicity at $k=1$.
Commuting the creation mode through the same vertex gives
$$
 \langle Y|V|k\rangle=v_k+\delta_{k1}\sqrt2\,u_1 .
$$
There is a term from the derivative of $Y_m$ with denominator
$(2-k)\omega$, and the derivative of the vacuum has a term with
denominator $-(2+k)\omega$. At $k=1$ the vacuum derivative
also contributes $-\sqrt2\,u_1/\omega$ inside the common density
normalization. In full,
$$
 a_k'(0)=\frac{\sqrt{3k}}{2\omega}
 \left(\frac{v_k+\delta_{k1}\sqrt2 u_1}{2-k}
       -\frac{v_k}{2+k}-\delta_{k1}\sqrt2 u_1\right)
 =\frac{k\sqrt{3k}}{(4-k^2)\omega}v_k .
$$
Finally $4\sin^2\vartheta\sin(k\vartheta)=
2\sin(k\vartheta)-\sin((k-2)\vartheta)-\sin((k+2)\vartheta)$
gives
$$
 v_k=\frac{\omega}{3\sqrt{6k}}(2y_k-y_{k-2}-y_{k+2}).
$$
This proves (3), including the equality in (1). In particular
$$
 r_1'(0)-r_3'(0)=\frac4{3\pi\omega}
                  \int_0^\pi S(\vartheta)\sin^2\vartheta\,d\vartheta .
 \tag{8}
$$

## 4. A lower bound from reflection in space

The determinant of a matrix of chiral contractions is protected
even in an individual time-dependent colour background. To convert
this into a lower bound on its trace we need its sign. We give
the argument directly for the Hamiltonian of this interval.
For comparison, [Wipf and Dürr, Eq. (79)](https://arxiv.org/pdf/hep-th/9412018#page=22)
express a chiral condensate in a spherical Euclidean bag as a free
wall factor times an average of a colour trace. General treatments
of reflection positivity for fermions include
[Jaffe and Janssens, §II.5](https://arxiv.org/pdf/1607.07126#page=12).
The reflection used here takes $x$ to $-x$ on the doubled interval.
It leaves the Euclidean evolution coordinate unchanged.

### A free positive kernel

Put $z=\tau+ix$ and $d(z)=2\sinh(\omega z/2)/\omega$.
The free time-ordered contraction of $\chi_i^\dagger(z)$
with $\chi_j(w)$, or of $\chi_i(z)$ with $\chi_j^\dagger(w)$,
is $\delta_{ij}/(2\pi d(z-w))$ at distinct points. This follows
by summing the occupied or empty half-integers with the ordering
sign. Use the antilinear, order-reversing reflection
$$
 \Theta\chi_i^\dagger(z)=i\chi_i(\bar z),\qquad
 \Theta\chi_i(z)=i\chi_i^\dagger(\bar z).
$$
For $z=\tau+ix$, $w=\tau'+iy$ with $0<x,y<L$, the two diagonal
blocks of the kernel between a field and its reflected partner
are
$$
 \frac{i}{2\pi d(z-\bar w)}
 =\int_{\mathbb R}\frac{d\nu}{2\pi}
     \frac{e^{i\nu(\tau-\tau')-\nu(x+y)}}{1+e^{-2L\nu}} .
 \tag{9}
$$
The beta integral after setting $v=e^{-2L\nu}$ proves the equality.
The integrand is a positive kernel in the two points. The creation
and annihilation blocks have zero mixed kernel.

For a polynomial $P$ of fields in $0<x<L$ use the free
time-ordered vacuum expectation. Then
$$
 \langle\mathcal T P\,\Theta P\rangle_f\ge0.
 \tag{10}
$$
Indeed expand each half in Wick products. Internal contractions
are conjugate under reflection, since reversing the order of a
contracted pair cancels $i^2$. Products of equal degree across
the halves give exterior determinants of (9), with positive sign
because the reflected list is reversed. Different degrees do
not contract. This proves (10) initially at distinct Euclidean
times within each half, allowing the two reflected points to
have the same time because their spatial supports are disjoint.
For a traceless colour current the coincident internal contraction
is zero. Equivalently one may split the two fields in time,
contract the colour indices and take the limit between free heat
operators. The limit gives the sea-normal-ordered current by its
mode expansion.

### Colour pulses

Take any finite sequence of pulses at distinct times different
from zero, interspersed with free heat evolution. Each pulse is
$$
 e^{i\lambda J^T(f)},\qquad
 J^T(f)=\int_{-L}^L f(x):\chi^\dagger(x)T\chi(x):\,dx
$$
with $\lambda$ real, $T$ any traceless Hermitian colour generator
and $f$ any smooth real even periodic function. In particular
$f(x)=\cos(k\omega x)$ gives the cosine colour current of the
electric form. Different pulses can have different generators.
Write $Z$ for their free vacuum expectation in time order and
$M_{ij}$ for the same expectation with
$i\chi_i^\dagger(x)\chi_j(-x)$ inserted at time zero. We claim
$$
 Z\ge0,\qquad M\ge0 .
 \tag{11}
$$

First take $f$ vanishing on neighbourhoods of the reflection cuts
$0,L$. Then the positive and negative half currents commute, by
disjoint support including the derivative in the central term.
$\Theta$ takes the positive half current to minus the negative
one. Tracelessness excludes a scalar term and Hermiticity
accounts for the transposed colour indices. Thus each pulse is
the product of a positive-half unitary and its reflected partner.
Equation (10) applied to their time-ordered product gives the
first inequality, and inserting a linear combination of
$\chi_i^\dagger(x)$ in the positive half gives the second.

We detail the limiting steps for this application of (10).
Approximate each exponential by polynomials and first put the
successive factors in a power at slightly separated times. Remove
the internal point splitting of each traceless current while the
different factors still have distinct times.
Bring them together in the prescribed order, with the opposite
halves commuting at equality. For a fixed smooth smearing the
current preserves the intersection of the domains of all powers
of $1+F$. Its Fourier coefficients decay rapidly and an individual
mode has a polynomial energy bound and shifts grade by its index.
These facts justify the coalescence on that domain and between
free heat factors. At a single pulse diagonalize $T$ by a global
colour rotation. Each half current is then a sum of zero charges
and linear oscillator fields with square-summable coefficients.
On a free grade $u$ the norm of any product of $j$ such factors
with the same $T$ is bounded by
$C^j(1+u+j)^{j/2}$. The charges are bounded by $C\sqrt{1+u}$,
and the oscillator number increases by at most one per factor.
Summing the grade bound with $e^{-\delta u}$, $\delta>0$,
makes the exponential series absolutely convergent between heat
operators, also for the paired half series. For the test field
at time zero the heat on both sides makes the bilocal bounded.
Between free grades at most $u$, its normal part needs only
labels of magnitude at most $u$, giving a bound $C_x(1+u)$ by
the canonical anticommutators. This proves (11) for the
separated supports.

To remove the cut restriction, multiply $f$ by smooth even
functions vanishing near $0,L$ and approaching one in $H^{1/2}$
on the circle. Such cutoffs exist at this borderline exponent.
Around each cut use a half-disk extension of the *removed* part,
one at radius below $\epsilon^2$, zero above $\epsilon$, linear
in log radius in between. Its Dirichlet integral is
$O(1/|\log\epsilon|)$ and its $L^2$ norm tends to zero.
Smoothing the transitions and taking the trace proves the claim.
For the full pulse, convergence of $f$ in $H^{1/2}$ gives strong
convergence of the unitaries by the diagonal oscillator formula,
since the squared displacement norm is proportional to
$\sum_{k>0} k|\widehat f_k|^2$. The zero mode converges separately.
Only the **full** pulses need this limit. No sharp half-current
operator at a cut is required.

### The determinant in each background

Set $d_x=1/(2\pi h_x)$. We next show
$$
                       \det M=Z^3 d_x^3 .
 \tag{12}
$$
The transfer operators on either side of the insertion are products
of exponentials of number-conserving bilinears. The vacuum on each
side is a filled sea. The complementary-minor identity for two
Slater vectors gives
$$
 \det M= Z^2 i^3\,
 \langle\mathcal T\,D^+(x)D^-(-x)\,\text{pulses}\rangle_f ,
$$
where $D^+=\chi_1^\dagger\chi_2^\dagger\chi_3^\dagger$ and
$D^-=\chi_3\chi_2\chi_1$. In finite dimension, if the overlap
of the two occupied bases is invertible, divide the Slater matrix
element by the determinant of their overlap. The three insertions
then give the determinant of the three normalized one-body
contractions by the minor expansion. Multiplying back gives
the displayed polynomial identity, including singular overlaps
by continuity.

For the continuum argument one may first place $D^+$ and $D^-$
at times $+\eta$ and $-\eta$ within the pulse-free gap, and use
the same two times in the entries of $M$. The times of all fields
in each group agree. The finite Slater identity holds with
intervening free evolution, by conjugating the legs by that
one-body evolution in finite dimension. Truncate the one-body
orbital labels, normal ordering the pulses on the truncated sea.
The finite pulse unitaries converge strongly. In detail the
truncated generators converge on finite excitations by strong
one-body convergence and Hilbert–Schmidt convergence of the
crossing blocks. This is a core for the single smooth current
by its diagonal oscillator representation. The same strong
limit therefore holds for its unitary group. All point-field
products at positive time separation converge between the
adjacent free heat operators by their polynomial free grade
bounds. At a single point a product of three creators has no
internal contractions. These observations pass the Slater
identity to $\eta>0$. The one-body entries return continuously
to $M$ as $\eta\downarrow0$, by isolating the free contraction
at the distinct spatial points and taking the limit on the
remaining normal-ordered terms between heat factors.

To evaluate the determinant pair, let $P_0$ project onto the kernel
of $L_0^q=Q^2/6+\sum_{k>0}A_{-k}A_k/3$ on the ambient Fock space.
Each pulse preserves this subspace because the current carries
zero total charge and commutes with every $A_k$. Thus both
vectors immediately outside the inserted pair lie in $P_0$,
even when they are colour nonsinglets. In dimensionless determinant
modes, with $D^+_r$ lowering the grade by $r$, the
[mode identity, Eq. (5)](https://github.com/arivero/piongap/blob/2bf06e3fea1bac57deb62c52188712821d3e8c63/papers/fixed-box-continuum/baryon-resolution.md#3-the-target-mode-and-its-lattice-truncation)
gives
$$
 P_0 D^+_r D^-_s P_0
   =\mathbf1_{r>0}\delta_{r+s,0}\,(r^2-1/4)P_0/2 .
$$
Indeed $[L_0^q,D^\pm_r]=-rD^\pm_r$ because the modes commute
with the colour currents and the free grade splits into the
charge and colour grades. Positive indices annihilate the
kernel and the remaining coefficient follows by anticommutation.
These equalities on the free core extend between heat factors by
the polynomial mode bound from the same identity. The free grade
commutator moves the intervening heat past each mode with its
scalar exponential. Thus the contraction is exactly the free one
times $Z$, with **all** the original free propagation retained
in $Z$. The free determinant contraction is
$[2\pi d(2\eta+2ix)]^{-3}$. Its limit proves (12).

It follows from (11)–(12), including $Z=0$, that
$\operatorname{tr}M\ge 3Z d_x$ by the arithmetic–geometric mean.
This use of the colour determinant is essential. Positivity by
itself only gives a lower bound of zero.

### Returning to the interacting vacuum

Truncate the positive electric squares at a finite current index.
The subtracted sea constants are real scalars. Apply
[Kato's quadratic-form product formula, Theorem 18.2 in Simon](https://math.caltech.edu/SimonPapers/R62.pdf#page=63)
on the ambient neutral space, using successive two-form limits. More explicitly, divide the
free Hamiltonian equally among the finitely many squares, use a
symmetric free heat–square–free heat product for each part, and
then sum these parts recursively by the same formula. Each partial
sum is closed on the free form domain by the current estimates. This gives successive
strong limits of finite products. Each factor $e^{-tJ^2}$ with
$t>0$ is an average of $e^{i\lambda J}$ with a positive centred
Gaussian measure of variance $2t$. For each finite product we
may insert arbitrarily short free heat intervals between pulses
and then remove them by strong continuity. Only the full colour
sum needs to preserve singlets.

Prepare the free sea for time $T$ on either side of the
measurement with this interacting evolution and insert
$e^{-\epsilon F}O(x)e^{-\epsilon F}$ in the middle.
The two free heat factors keep the insertion bounded. For every
pulse configuration the numerator with the factor $i$ and
the denominator without the fields obey the trace inequality,
with **the same free heat intervals** in both. The inequality
therefore survives Gaussian averaging and the strong product
limit. Remove the current truncation by convergence of the
subtracted forms on singlets. Let $T\to\infty$. The free sea
overlaps the unique ground state by the colour bound in §1.
Consequently
$$
 i\langle\Omega|e^{-\epsilon F}O(x)e^{-\epsilon F}|\Omega\rangle
 \ \ge\ 3d_x
 \langle\Omega|e^{-2\epsilon F}|\Omega\rangle .
$$
The heat-removal result for the one-point form in (5) now yields
$S(\vartheta)\ge3$. Equation (8) gives $r_1'(0)-r_3'(0)\ge2/\omega$,
which completes the proof of (1). In particular this is a
positive bound at $gL=8$, without a measurement of the colour
one-point function.

## 5. A sum of signed cosine amplitudes

There is a separate normalization test that needs only the wall
limit. Along the positive odd integers,
$$
 y_k\longrightarrow 3/\omega .
$$
Indeed $(S(\vartheta)-3)/\sin\vartheta$ is integrable. To check
the rate at the endpoints, take $2/3<\alpha<\gamma<1$ and
truncate the ground vector in the relative factor to grade
$\le T$. The vertex bound at exponent $\alpha$ gives uniform
error $O(T^{\alpha-\gamma})$ on the expectation. The truncated
expectation is a trigonometric polynomial of degree at most $2T$
by the two normal-ordered exponentials. Its supremum on the whole
circle is bounded independently of $T$, by the same uniform
vertex estimate. The derivative is $O(T)$ by Bernstein's inequality.
At distance $d$ from an endpoint take $T$ of order $d^{-1/2}$.
This gives a positive Hölder power there. Now apply Fourier decay
to the subtracted part of (7). The integral of
$\sin(k\vartheta)/\sin\vartheta$ is $\pi$ for positive odd $k$.

For $k_j=2j-1$ the result is
$$
 \boxed{\displaystyle
 \lim_{N\to\infty}\sum_{j=1}^N
 \left(1-\frac{j-1}{N}\right)(4-k_j^2)\,a_{k_j}'(0)
     =\frac{\sqrt2}{\omega}.}
 \tag{13}
$$
In this formula $N$ counts harmonics on the continuum interval.
For odd $K$, the partial sum of
$k(2y_k-y_{k-2}-y_{k+2})$ up to $K$ telescopes to
$2y_K-K(y_{K+2}-y_K)$. The Cesàro mean of the last term vanishes
by a further summation by parts since $y_k$ converges. Equation
(3) proves (13). The common phase of $Y$ is fixed in §1.
A nonzero cosine derivative must therefore exist even without
the pointwise inequality of §4. The sum takes the derivative at
each fixed harmonic first. It gives no rate for interchanging
mass, harmonic and mesh limits.

## 6. Three sources at one time

Define the dimensionless hopping current and its difference with
the connected density by
$$
 J=\frac{[H_m,R_1]}{\omega},\qquad Z_m=J-R_1^\circ .
$$
We use a real anti-Hermitian convention for $J$.
At zero mass $J=(A_{-1}-A_1)/2$, and the same expression holds
in the original quark fields at any mass. It is the limit of
a local bond sum. In particular at zero mass $Z_0=-A_1$ annihilates
the vacuum.

### Mesh and domain check

For fixed $k$ use $f_{j,k}=\cos(\pi k j/(N+1))$ on the original
mesh and $R_{k,N}=\sum_j f_{j,k}(n_j-3/2)$.
This choice has exact sine shifts and the same continuum limit
as the original cell-centred cosine. The mass and electric
operators commute with every $n_j$. Thus
$$
 J_N=\frac1{2a\omega}\sum_{j=1}^{N-1}(f_{j+1,1}-f_{j,1})
       (c_j^\dagger c_{j+1}-c_{j+1}^\dagger c_j) .
 \tag{14}
$$
Insert the single link in each hop before fixing axial gauge.
The formula uses no time separation. The corresponding one-body
matrix is uniformly bounded because the difference of the weights
is $O(1/N)$. In signed orbitals it consists of shifts by one
weighted by the difference of signed free hopping energies divided
by $2\omega$ and with the usual endpoint reflection. On fixed
orbitals the matrix tends to the raising shift minus the lowering
shift divided by two. Its unrotated block across the sea has
only the one crossing. In massive coordinates the rotation
differences converge in Hilbert–Schmidt norm even on the expanding
mesh by $|\theta_s|\le C|m|L/s$. Therefore the crossing blocks
of the current converge in that norm, and its skew matrix has
zero scalar subtraction. The analogous assertions for $R_k$
follow from the fixed shifts and the sea term in §1.

These operators are bounded uniformly from the free form domain
to Hilbert space, by the estimates of §2. On finite free excitations
they converge by strong one-particle and Hilbert–Schmidt crossing
convergence. The [spectral convergence in free form norm, §5](https://github.com/arivero/piongap/blob/2bf06e3fea1bac57deb62c52188712821d3e8c63/papers/fixed-box-continuum/massive-determinant.md#5-spectral-inputs-and-a-limitation-of-expectation-bounds)
then passes their images on isolated low levels to the continuum.
Taking the limit of (14) between any two convergent levels proves
$$
 \langle i_m|J|j_m\rangle
    =\frac{E_i(m)-E_j(m)}\omega\langle i_m|R_1|j_m\rangle .
 \tag{15}
$$
For degenerate groups use converging bases along subsequences.
Equivalently this identity holds first in the distributional
commutator sense. Since $J\Omega_m$ has finite norm, completeness
also puts $R_1\Omega_m$ in the domain of $H_m$. Thus the use of
the commutator does not assume this extra domain property. In the
rotating coordinates $J$ is analytic on form vectors by the same
rotation estimate as $R_1$.

### A finite band and an angle

Take $7\le gL\le12$. For all sufficiently small $|m|$ the open
neutral excitation window $(0,5\omega/2)$ consists of precisely
the continuations of $|1\rangle,X,Y$. This follows from the
$3\omega$ colour bound and spectral continuity. Write $P_m$ for
its projection. Equation (15) and the mass-sign symmetry give
$$
 \begin{aligned}
 \langle 1_m|Z_m|\Omega_m\rangle&=O((m/\omega)^2),\\
 \langle X_m|Z_m|\Omega_m\rangle&=0,\\
 \langle Y_m|Z_m|\Omega_m\rangle&=m a_1'(0)+O((m/\omega)^3).
 \end{aligned}
$$
In the rotating coordinates set $z=\partial_m(Z_m\Omega_m)|_0$.
This Hilbert vector exists by analyticity and has
$\|z\|\ge a_1'(0)>0$. Thus the fraction of $Z_m\Omega_m$
on the formerly invisible line tends to
$$
                     \frac{|a_1'(0)|^2}{\|z\|^2}>0 .
 \tag{16}
$$
The unnormalized intensity vanishes quadratically. Unit normalization
of this source costs a factor growing as $1/|m|$.

In more detail let $\mathcal V_m$ be the span of
$R_1^\circ\Omega_m,R_2^\circ\Omega_m,Z_m\Omega_m$.
The first two normalized columns converge to $|1\rangle$ and $X$.
After a sign choice the third converges to $z/\|z\|$, orthogonal
to both by the preceding estimates. The projected columns tend
to the same first two vectors and $a_1'(0)Y/\|z\|$. Continuity
of these finite Gram matrices proves that $P_m\mathcal V_m$ is
the full three-dimensional band and
$$
 \lim_{m\to0,\ m\ne0}\ \min_{v\in\mathcal V_m,\ \|v\|=1}
                \|P_m v\|^2=\frac{|a_1'(0)|^2}{\|z\|^2}.
$$
The same minimum squared singular value controls projection
of the band onto the trial space. This is coverage by two density
profiles and a single bond current. For each fixed sufficiently
small nonzero mass the result passes to sufficiently fine lattices
by the image and spectral convergence just proved. No uniform mesh
threshold as $m\to0$ is implicit.

## 7. Free calibration and the extra state at zero coupling

For $g=0$ the function $S(\vartheta)$ is three. Equations (7)–(8)
give $r_k'(0)=3/(k\omega)$ for odd $k$. The predicted derivative
on the direction $Y$ is $\sqrt2/(3\omega)$. At exactly zero
coupling there is an additional colour singlet of free grade two.
The isolated-branch assertion for $Y_m$ requires positive coupling.
One can still project onto the whole free cluster and continue
the initial direction $Y$ by that projection. Its response is
independent of the choice of differentiable basis through $Y$
inside this cluster because the zero-mass $R_1\Omega$ has no
component there.

Here is a direct check. Write $p_s^\dagger,h_s^\dagger$ for
massive particle and hole creation with positive label $s$.
In the free rotating basis the connected $R_1$ acting on the
sea creates an adjacent pair of labels $s+1,s$ with coefficient
$\sin(\theta_s-\theta_{s+1})/2$, and the reversed pair with the
opposite coefficient. There is also the equal-shell pair
$1/2,1/2$ with coefficient $\cos(2\theta_{1/2})/2$. For the adjacent
pairs the derivative per colour is $1/(4\omega s(s+1))$.
The first pair of orientations, $s=1/2$, therefore gives total
squared derivative $2/(3\omega^2)$ in the grade-two cluster.
In $Y=A_{-1}^2\Omega/\sqrt{18}$ these two single-pair orientations
have coefficients $\pm1/\sqrt{18}$ per colour, by the fermion
commutator. The projection of the derivative onto $Y$ is
$6/(3\omega\sqrt{18})=\sqrt2/(3\omega)$ as claimed.
The rest of the response in this cluster cannot be assigned to $Y$.

In the same calculation $Z_m$ multiplies the adjacent-pair
derivative by $2s$ from (15), and the equal-shell coefficient
has zero derivative. Thus
$$
 \|z\|^2_{g=0}=\frac3{2\omega^2}\sum_{s=1/2,3/2,\ldots}
                  \frac1{(s+1)^2}
       =\frac3{2\omega^2}(\pi^2/2-4).
$$
The fraction of this derivative on the prescribed direction $Y$
is $4/[27(\pi^2/2-4)]=0.15848074\ldots$. Projection onto the
whole free grade gives three times that value. As $g\downarrow0$
after taking the small-mass derivative at positive coupling,
the ground vector and its derivative are continuous by the simple
free ground gap and analytic forms in $g^2,m$. The vector $Y$
is defined by the common oscillator over the continuous colour
ground vector. Thus (16) tends to the first of these two numbers.
The extra free state explains why including the full degenerate
cluster in the opposite order of limits changes the result.
