---
title: "How many sites does a baryon source need?"
subtitle: "A logarithmic spatial range for a one-time operator in the open colour chain"
date: 12 December 2026
---

## Result

In the open one-flavour $SU(3)$ chain, a source made by creating
three quarks on one site loses its entire bounded-energy fraction
when the lattice spacing goes to zero at fixed length. Arbitrary
spatial weights and a fixed number of neighbouring sites give the
same result. Yet in the massless theory a source built from three
quarks with **logarithmic** separation in site units creates a pure
baryon line in the limit. Its individual terms have physical diameter
$O(a\log(L/a))$. The centre of the source is summed over the box.

We prove the lower bound for all fixed-degree charge-one polynomials
and the construction for the interacting massless chain, at any fixed
$g,L$. In the construction an explicit filter controls contamination
by the reflected sine waves. We calculate the leading two-reflection weight and the limiting
fraction at the transition. The word length here means spatial diameter. The
number of fermion fields in the successful source stays three.

Use [the fixed-box Hamiltonian](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/papers/fixed-box-continuum/paper.md)
with even $N$, $a=L/N$, hopping $1/(2a)$, electric coefficient
$g^2a/2$, mass $m(-1)^x$ at $x=1,\ldots,N$, zero exterior flux and
colour singlets. Set $M=N+1$ and $\hbar=c=1$. The colour trace is
$\operatorname{tr}T^A T^B=\delta^{AB}/2$.
All statements about operators use the axial gauge on an interval.
To undo it, transport the fields within each term to one common site
along the unique paths. A colour determinant is then gauge invariant.
The operator is specified before applying any time evolution.

**Theorem 1 (necessary diameter).** Fix $m\ge0$, $g,L$ and a maximum
fermion degree $d_*$. Let $O_N$ raise baryon number by one. In axial
gauge assume it is a linear combination of words in quark creators
and annihilators of degree at most $d_*$, each with site diameter
at most $w$. The coefficients, including all centre weights, may depend
on the mesh. Allow any unit input $\psi_N$ in a fixed bounded neutral
energy window and let $P_N'$ project onto a fixed bounded charged
window. Energies have the common free-sea subtractions of the fixed-box
construction. For some $c_*>0$ depending on the degree, if
$w\le c_*\log M$ then
$$
 \sup_{O_N,\psi_N}\frac{\|P_N'O_N\psi_N\|^2}{\|O_N\psi_N\|^2}
 \longrightarrow0 .
 \tag{1}
$$
Omit zero images. In particular this covers every sublogarithmic
diameter. The statement concerns the quark polynomial class. Inserting
arbitrary functions of link electric fields can give nonlocal axial
gauge operators outside it.

**Theorem 2 (sufficient diameter).** At $m=0$ let $\Omega_N$ be any
unit neutral ground state. Write $e_N$ for its energy and
$\omega=\pi/L$. For $r=3/2,5/2$, there are explicit degree-three
sources $O_{N,r}$ of diameter $2D$ or less with
$$
 \|O_{N,r}\Omega_N\|^2\longrightarrow w_r,\qquad
 \|\mathbf1_{|H_N-e_N-r\omega|>\epsilon}
          O_{N,r}\Omega_N\|\longrightarrow0
 \quad(\epsilon>0),\qquad
 w_{3/2}=1,\quad w_{5/2}=3 .
 \tag{2}
$$
One choice is $D=\lceil\log M/(2\log\rho)\rceil$,
$\rho=3+\sqrt8$. The two statements determine the order of the
minimal diameter. We do not optimize its leading constant over all
polynomials. A line can have multiplicity. Equation (2) controls
the created vector, without identifying all vectors at its energy.

## Which part of the one-slice problem changes?

The [Navstokgap fixed-word calculation](https://github.com/arivero/navstokgap/blob/d071e313103b58ac4fccc560b10dda4c48c202cb/notes/dobrushin-uniqueness-wilson.md#fixed-microscopic-wilson-words-on-a-slice)
bounds the equal-time variance of sums of microscopic spatial
Wilson words from below. A separated-source estimate then forces
loss of bounded thermal energy-difference weight on its specified
four-dimensional pure-gauge schedules. Here the denominator is the
equal-time squared norm in a matter state and the numerator is an
actual spectral projection of the open chain. The comparable step
is a lower bound uniform in every coefficient vector. The filled sea
and Fermi statistics supply this bound. A filter growing with refinement
escapes it. The pure-gauge problem has no such sea, and the argument
below does not establish a Wilson slice construction there.

[Operator-algebraic approximations of conformal fields by lattice
fermions](https://arxiv.org/abs/2107.13834) provide background on
mode truncation and smearing. The limiting chiral algebra for one
fundamental of $SU(3)$ is already identified in
[Delmastro, Gomis and Yu, §5](https://arxiv.org/pdf/2108.02202#page=44).
Our question is the diameter needed for norm convergence of a charged
source in this specific open-chain regularization. Convergence of a
few matrix elements alone can miss an arbitrarily large norm at high
energies.

## 1. A lower bound on sine projections

Here is the key estimate behind (1). The positive orbitals of the
massless free hopping have sine indices $1\le j\le N/2$. Let $P$ be
their one-particle projection. For $d\ge3$ fixed and $W$ supported on
$\max_i x_i-\min_i x_i\le w$,
$$
 \|P^{\otimes d}W\|\ge e^{-C_d(w+1)}\|W\| .
 \tag{3}
$$
Throughout the proof one may assume $M\ge C'_d(w+1)$ with sufficiently
large fixed $C'_d$. The same bound holds with any legs projected
instead onto negative orbitals, by multiplying those variables by
$(-1)^x$. Finite colour indices are spectators.

### Restriction of a trigonometric polynomial

On a uniform angular grid, the mean square of a trigonometric
polynomial of degree $l$ on any arc of fixed positive length controls
its full mean square up to $\exp(C(l+1))$. The grid can be translated
and must contain at least $C'(l+1)$ points. To see this, take a
subarc shorter than $\pi$ and select $2l+1$ separated subintervals
of length and separation comparable to $1/(l+1)$. Choose a sample of
smallest modulus in each. Its value is bounded by the restricted
root mean square times $C\sqrt{l+1}$. After multiplying by $z^l$,
$z=e^{i\theta}$, interpolate at these points. The $j$th Lagrange
denominator has modulus at least
$(c/(l+1))^{2l}j!(2l-j)!$ for $0\le j\le2l$.
The numerator is at most $2^{2l}$ on the circle. This proves the
bound, also for the unnormalized restriction using the full grid
denominator. Iterate in each of a fixed number of variables.

### A straight strip on a periodic grid

Use the group $\mathbb Z/(2M)$ and unitary discrete Fourier transforms
with angles $\theta_j=\pi j/M$. Write $|x|_c$ for cyclic distance
to zero. For an array supported where $|x_j-x_1|_c\le w$ for
$j>1$, fix the total frequency $q=\sum_j\theta_j$ modulo $2\pi$.
The Fourier transform on that fibre is a polynomial of degree $w$
in each of $\theta_2,\ldots,\theta_d$ by collecting the offsets
$x_j-x_1$. For any fixed $\pi/d<\alpha<\pi/2$, the cube
$|\theta_i|\le\alpha$ contains a product of arcs of fixed length
on every fibre. Centre the independent angles at $q/d$ with
$-\pi\le q\le\pi$ and use radius less than
$(\alpha-\pi/d)/(d-1)$. Apply the restriction bound and sum over
$q$. This is where at least three legs matter. For two legs the
uniform interior can disappear.

### Removing reflected strips without a boundary assumption

Extend $W$ oddly in each coordinate to the periodic grid, with zeros
at $0,M$, and call the result $F$. Restricting its Fourier transform
to $|\theta_j|<\pi/2$ on all legs has the same norm fraction as the
original sine projection. A point of the extended support has, for
each $j>1$, either $|x_j-x_1|_c\le w$ or $|x_j+x_1|_c\le w$.

Choose $K=\lfloor\varepsilon M/(w+1)\rfloor$ with small fixed
$\varepsilon>0$ depending on $d,\alpha$, and use
$$
 H_K(t)=\left|K^{-1}\sum_{l=0}^{K-1}e^{i\pi lt/M}\right|^2,
 \qquad b(t)=\prod_{u=-w}^w(1-H_K(t-u)).
$$
The multiplier $b$ lies in $[0,1]$, vanishes for $|t|_c\le w$
and is at least $e^{-C(w+1)}$ on all other grid points. Indeed
$$
 1-H_K(v)\ge c\min\{1,(K|v|_c/M)^2\}.
$$
For $|v|_c\le 2M/K$ average $1-\cos(\pi(l-l')v/M)$ over pairs
with $K/8\le|l-l'|\le K/4$, taking $K$ large enough. Beyond this
range the geometric sum bounds $H_K$ by $1/4$. For the product
at a nonzero point of $b$, each positive distance occurs at most
twice. The product of the smallest distances thus gives a factorial
bound of the stated exponential order.

Multiply $F$ by $b_*=\prod_{j>1} b(x_j+x_1)$. Its frequency
bandwidth on each coordinate is at most $(d-1)(2w+1)(K-1)$ grid
steps. Choose $\varepsilon$ so this fits strictly inside the angular
margin $\pi/2-\alpha$. The low cube of $b_*F$ at $\alpha$ therefore
uses only the low cube of $F$ at $\pi/2$, with operator norm at most
one. The product is supported on the straight strip. By the preceding
fibre bound and the lower bound on $b$, the part of the **original**
$W$ with $w<x_1<M-w$ has norm at most $e^{C_d(w+1)}$ times the
measured low norm. Indeed all original coordinates are positive,
so every $x_1+x_j$ there lies strictly between $w$ and $2M-w$.

Subtract the odd extension of this controlled part, paying its norm.
The remainder lives in two corners, within $2w$ of the all-zero or
all-$M$ point in cyclic coordinates. Its transform is
$P_0(\theta)+(-1)^{\sum j_i}P_M(\theta)$ with degree at most $2w$
in each variable. Apply the arc bound on each fixed parity subgrid
of the frequency indices, where the sign is constant. These subgrids
cover the entire transform. This proves (3), including arbitrary
weights near either wall.

## 2. Passing from the free projection to every bounded-energy state

In the particle-hole basis of the free massive sea, label the paired
sine orbitals by $\pm s$, $s=1/2,3/2,\ldots$. The free energy of a
particle or hole in that shell is at least $c s/L$. Write $Q_K$ for
the subspace with no particles or holes above $K$. The uniform lower
bound of [the continuum construction, Eq. (8)](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/papers/fixed-box-continuum/paper.md#4-the-limiting-hamiltonian-and-its-spectrum)
implies $\|(1-Q_K)\psi\|\le C/\sqrt K$ for every unit vector in
the input or output window, using $Q_K$ also for its projection.
Constants in this section may depend on the fixed physical box,
couplings, windows and degree. The same proof at $m=0$ uses the
half-integer free spectrum.

Order the polynomials first by moving all quark creators to the left
using the canonical anticommutation relations, then by sorting within
the two lists. Use the resulting unique coefficients on the full
Fock space. Each surviving monomial of degree $d$ has $p$ creators
and $h$ annihilators with $p-h=3$, $p+h=d$. Write $a_d$ for the
Euclidean coefficient norm at this degree and normalize
$\sum a_d^2=1$. The degree-$d$ part has operator norm at most
$C(w+1)^C a_d$. Indeed in its anticommutator with its adjoint all
pairs on disjoint supports cancel by oddness. Each word has at most
$C(w+1)^C$ possible overlapping neighbours, and each summand without
its scalar coefficient has norm at most one. Bound the products of
coefficient magnitudes by the mean of their squares.

Between $Q_K$ states all high modes are in their reference sea.
Contracting them leaves at least three low fields. The low part of
each site field has norm at most $C\sqrt{K/M}$ by the normalized
sine functions, since both signed orbitals are retained per low
shell. There are at most $C M(w+1)^C$ words. Cauchy–Schwarz and
the two state tails therefore give
$$
 \|P_N'O_N\psi_N\|\le C(w+1)^C(K^{3/2}/M+K^{-1/2}).
 \tag{4}
$$
This tests the entire outgoing subspace by duality.

For a lower bound take $v=Q_K\psi_N$ and project the output onto
exactly $p$ particles and $h$ holes above $K$, leaving all lower
occupations unrestricted. Lower degrees give zero. At degree $d$
all fields must create high excitations. Thus the norm from that
degree is precisely $\|v\|$ times the projected coefficient norm.
To see the normalization, identify the two sorted lists with
orthonormal exterior products and include the two exterior spaces
isometrically in the tensor powers. Project onto positive high
orbitals on the creator legs and conjugate negative high orbitals
on the annihilator legs. Reordering the high factors past the low
state only contributes a common parity operator.

On an array supported as in (3), deleting the low orbitals on one leg
costs at most $C\sqrt{(w+1)K/M}$ in relative norm. With the other
coordinates fixed that leg has at most $2w+1$ possible sites, so
the restricted sine matrix gives the bound by its Frobenius norm.
The additional rotation of the high projections from mass zero to
mass $m$ costs $C mL/K$ by the two-by-two free Hamiltonian.
Telescope the tensor product difference, applying the changed leg
first and all other contractions afterwards. Put $K=\lfloor\sqrt M\rfloor$.
For $w\le c_*\log M$ with $c_*$ small enough these costs are at most
half the lower bound in (3), simultaneously for all the degrees.

Let $y=\|O_N v\|$. For each $d$, the high-excitation projection and
the operator norm estimate for higher degrees give
$$
 e^{-C(w+1)}a_d\le y+C(w+1)^C\sum_{j>d}a_j .
$$
Start at the largest degree and descend. There are only boundedly many
steps, so $1\le e^{C'(w+1)} y$. Returning from $v$ to $\psi_N$ costs
at most $C(w+1)^C M^{-1/4}$. Decrease $c_*$ again so that this error
and (4) are little-oh of $e^{-C'(w+1)}$. This proves (1). In
particular, adding a fixed number of quark-antiquark pairs cannot repair
an arbitrarily thin three-quark source.

## 3. The target mode and its lattice truncation

For the remainder put $m=0$. Signed sine labels are
$s=M/2-j$, $1\le j\le N$. Negative $s$ are filled in the free sea.
Write $c^\dagger_{s,a}$ for the creation operator of the signed
orbital, $a$ now a colour index in subscripts. Use
$$
 D_r=\sum_{s_1+s_2+s_3=r}
 c^\dagger_{s_1,1}c^\dagger_{s_2,2}c^\dagger_{s_3,3},
 \qquad s_i\in\mathbb Z+1/2.
$$
On finite excitations the sum is finite on each vector. The
[folded massless determinant calculation](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/lattice/staggered-hadrons/light-chain.md#a-baryon-source-with-exact-massless-residues)
shows that on every neutral ground vector $\Omega$,
$D_r\Omega$ has energy $e+r\omega$ and squared norm $w_r$ for the
two stated modes. It uses exact colour-charge separation and retains
the interacting colour ground state.

We need a bound also on vectors away from the ground. Let $A_k$ be
the total lowering shift by $k$, $A_{-k}=A_k^\dagger$, $A_0=Q$
the quark charge, and
$L_0^q=Q^2/6+\sum_{k>0} A_{-k}A_k/3$. For the full free grade $F$,
$0\le L_0^q\le F$ by orthogonal rotation of the three colour
oscillators. The mode identity is
$$
 \{D_r,D_r^\dagger\}
 =3L_0^q-rQ+(r^2-1/4)/2 .
 \tag{5}
$$
For clarity, use plane fields $\chi_a^+(z)=\sum_s c^\dagger_{s,a}
 z^{s-1/2}$ and their conjugates, with unit contraction $1/(z-w)$.
In the determinant times the reverse-order conjugate, Wick expansion
gives third-, second- and first-order poles with coefficients
$1,A,(\!:\!A^2\!:\!+\partial A)/2$. Indeed for each colour the first
regular terms of the one-colour product are its current and
$(:A_a^2:+\partial A_a)/2$, by point splitting. Pairwise products
give the cross terms of $:A^2:$. Taking the two mode residues with
powers $z^{-r+1/2},w^{r+1/2}$ yields (5). In particular $D_r$ is
bounded from the free form domain to the Hilbert space, with norm
controlled by $C_r\|(1+F)^{1/2}\psi\|$.

Restrict all labels to the mesh and multiply each leg by a scalar
$p_s$ of modulus at most one. The bound just proved remains uniform.
The restriction alone is compression under the sea embedding.
For the multipliers adjoin an identical free sea and rotate each
orbital into the two copies with amplitudes $p_s$ and
$\sqrt{1-|p_s|^2}$. These rotations preserve the two-copy free grade.
Compress back to the auxiliary vacuum. Since all three factors are
creators, every term involving the auxiliary copy drops out. The
argument also works when the multipliers depend on colour.

Let $F$ also denote the free grade on embedded finite states.
The mesh free energy and $\omega F$ are uniformly comparable.
Ground vectors along any subsequence have a further subsequence
converging in **free form norm** to a continuum ground vector.
Indeed norm resolvent convergence gives the Hilbert-space assertion.
For a fixed finite-core approximant $v$ to the limit $\Omega$, expand
the form of $H_N+b$ on $\Omega_N-v$, where $b$ makes the form
uniformly coercive on $1+F$. Use the eigenvalue equation for the
mixed term and convergence of the forms on $v$. The result tends to
the form of $H+b$ on $\Omega-v$, which can be made arbitrarily small.
Thus whenever $p_s\to1$ at each fixed label, the restricted, weighted
$D_r$ on $\Omega_N$ converges strongly to $D_r\Omega$ along this
subsequence, by the uniform bound and the finite-core calculation.
The accompanying spectral projection assertion follows by continuous
functional calculus with a bump equal to one at the target and zero
outside the desired window.

## 4. Building the mode out of short determinants

Take a Chebyshev polynomial of the first kind and set
$$
 p(k)=\frac{T_D(1+2\sin k)}{T_D(3)}
     =\sum_{l=-D}^D a_l e^{ilk},\quad
 k_s=\pi(1/2-s/M),\quad u_s=p(k_s),\quad v_s=p(-k_s).
$$
For all mesh labels $|u_s|\le1$, $|v_s|\le 2\rho^{-D}$ by
$T_D(3)=(\rho^D+\rho^{-D})/2$. For fixed $s$, $u_s\to1$ when
$D=O(\log M)$. Extend the site fields oddly through both ends, with
zeros at $0,M$ and period $2M$. For $x=0,\ldots,2M-1$ form
$$
 C_{x,a}^\dagger=i\sqrt{2M}\,e^{-i\pi x/2}\sum_{l=-D}^D a_l c^\dagger_{x+l,a},
 \qquad
 O_{N,r}=\frac1{2M}\sum_x e^{i\pi r x/M}
 C_{x,1}^\dagger C_{x,2}^\dagger C_{x,3}^\dagger .
 \tag{6}
$$
After folding, no term spans more than $2D$ bonds. Since the three
spatial profiles agree, the product is the normalized antisymmetric
colour contraction. The factor $i\sqrt{2M}$ cancels the sine
normalization and the $2i$ in the sine. Explicitly
$$
 C_{x,a}^\dagger=\sum_s
 [u_s e^{-i\pi sx/M}-(-1)^x v_s e^{i\pi sx/M}] c^\dagger_{s,a}.
$$
Call the second summand a reflected leg. For a set $J$ of reflected
legs the exact Fourier condition is
$$
 \sum_{i\notin J}s_i-\sum_{i\in J}s_i
       =r+|J|M\pmod {2M}.
 \tag{7}
$$
With $J$ empty and $M$ sufficiently large there is no wrap, and
the result is the weighted truncation of §3. We must control the
other seven terms in norm.

**A product bound.** For an arbitrary product of three leg multipliers
of suprema $b_i$, with (7) imposed, the operator norm is at most
$2M\prod_i b_i$. To see this, complete each signed list to the
$2M$ Fourier grid with zeros, reverse the labels on the reflected
legs and use the unitary Fourier transform separately on each colour.
With full unit multipliers the sum is $\sqrt{2M}$ times a sum of
$2M$ site determinants with unit phases, up to a common phase
convention. The site determinants anticommute across different sites
and each local anticommutator is a projection. Normalize each leg
by $b_i$, then use the auxiliary-copy compression of §3. No mode
count is lost to triangle inequalities in the spatial sum.

The product bound already proves (2) for
$D\ge(1+\epsilon)\log M/\log\rho$ of logarithmic order. The
following estimates give the smaller degree stated in Theorem 2
and identify the transition for this filter.

## 5. A free-energy tail for interacting eigenvectors

One reflected leg carries only one small multiplier. To control this
case at the smaller degree, use the decay of the high-grade part of
an interacting eigenvector. For normalized eigenvectors $\psi_N$
of uniformly bounded energy,
$$
 \|\mathbf1_{F>T}(1+F)^{1/2}\psi_N\|
 \le C T^{-1/4}\sqrt{\log(2T)},\qquad 2\le T\le M .
 \tag{8}
$$
This estimate uses the one-flavour massless fixed-box form, including
the vacuum subtraction. Here is a proof retaining the actual
mesh cosine before approximation.

Put $G_N=1+L H_{f,N}$ for the free excitation Hamiltonian. For $b$
large fixed, the bounded matrix
$B_N=G_N^{-1/2}(H_N+b)G_N^{-1/2}$ satisfies
$0<cI\le B_N\le CI$ by the fixed-box estimates. Truncate the
electric sum to $k\le K$ and replace
$\cos(\pi k(x-1/2)/N)$ by $\cos(\pi kx/M)$ in those currents and
their subtractions. The sandwiched operator error is at most
$$
 C\left(\sqrt{\log(2K)/K}+\sqrt{K/M}\right).
 \tag{9}
$$
Indeed the first term is the [uniform electric tail, Eq. (5)](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/papers/fixed-box-continuum/paper.md#3-the-ultraviolet-bound).
For the second, the one-particle difference has operator norm
$O(k/M)$ and Hilbert–Schmidt norm $O(k/\sqrt M)$.
Its sea-normal-ordered field times $G_N^{-1/2}$ has norm
$O(k/\sqrt M)$. For the number-preserving blocks use the excitation
number bound $n^2\le C G_N$. For a pair annihilator use
Cauchy–Schwarz in the particle index and the sum of squared row
norms, and for creation use its commutator with the annihilator.
The original current times $G_N^{-1/2}$ is $O(\sqrt k)$ by the
same estimates and the opposite-energy block bound in Eq. (2)
of that paper. Squaring in the form, including the free sea
expectation, and summing with coefficients $O(k^{-2})$ costs
$C\sum_{k\le K}1/\sqrt{Mk}$.

The replacement one-body cosine shifts sine indices by $\pm k$
with endpoint reflection. A reflected shift changes the index
by at most $k$. Its many-body current therefore changes $F$ by
at most $k$, and the new bounded matrix has grade bandwidth $2K$.
For $K=\lfloor\sqrt T\rfloor$ and $T$ large it still has spectrum
in $[c/2,2C]$. Its inverse differs from $B_N^{-1}$ by at most
a constant times (9). On this positive interval approximate the
inverse by a geometric polynomial in $1-z/(2C)$ of degree
$O(\log T)$ with error at most $1/T$. Its grade bandwidth is less
than $T/2$ for large $T$. Finally use
$$
 G_N^{1/2}\psi_N=(E_N+b) B_N^{-1}G_N^{-1/2}\psi_N .
$$
The part of the last vector above $T/2$ has norm $O(T^{-1/2})$,
and the remaining part cannot cross $T$ under the polynomial.
This proves (8), increasing the constant for bounded $T$.

## 6. The reflected terms

We give a more precise result than (2). Let $D\to\infty$ with
$D=O(\log M)$ and put
$$
 z_M=M\rho^{-2D}/\sqrt D,\qquad c_2=6\sqrt2/\pi^2.
$$
For either target $r$ the total image norm squared is
$$
 \|O_{N,r}\Omega_N\|^2
       =w_r+c_2 z_M^2+o(1+z_M^2).
 \tag{10}
$$
The reflected contribution in any fixed bounded energy window is
$o(1+z_M)$ in norm. Hence for $z_M\to z<\infty$ the fraction in
any fixed window containing $e+r\omega$ in its interior tends to
$w_r/(w_r+c_2 z^2)$, and for $z_M\to\infty$ it tends to zero.
The choice in Theorem 2 gives $z_M\le1/\sqrt D$.

**One or three reflections.** Three reflections cost
$O(M\rho^{-3D})=o(1+z_M)$ by the product bound.
For a single reflection separate the terms with any $s_i<-\delta M$
for a small fixed $\delta>0$. This partition can be made with a
bounded number of products of one-leg restrictions. A deep negative
creation needs an initial hole there. By (8) the initial norm
above that grade is $O(M^{-3/4}\sqrt{\log M})$, so the contribution
is $O(M^{1/4}\rho^{-D}\sqrt{\log M})=o(1+z_M)$.
If $s_i\ge-\delta M$ for all legs, (7) must read
$s_1+s_2-s_3=r+M$ after relabelling. The alternative $r-M$ is
too negative. Both $s_1,s_2$ must exceed $(1/2-\delta)M$.
On these legs $|u_s|\le2\rho^{-2D/3}$ if
$\operatorname{arcosh}(1+2\sin(\pi\delta))<\log(\rho)/3$.
Inserting these separate restrictions in the product bound gives
$O(M\rho^{-7D/3})=o(1+z_M)$.

**Two reflections.** Use the input $Q_K\Omega_N$ of §2 with
$K=\lfloor M^{1/4}\rfloor$. The cost of this replacement is
$O(M\rho^{-2D}/\sqrt K)=o(1+z_M)$. In each term with at least
one low index, fix the low indices and sum over the high ones.
All high creations that survive must be in positive orbitals.
Two high indices have at most $O(M)$ possible pairs by (7), with
orthogonal high outputs. One high index has at most one possibility.
With no high index there are at most $O(K^2)$ triples. Thus the
cost in norm of all terms touching low modes is
$$
 O((K\sqrt M+K^2)\rho^{-2D})=o(1+z_M).
$$
The remaining terms create three high particles on the undisturbed
high sea. Their output lies above free grade $K$. Its projection
onto any bounded interacting window has relative norm $O(K^{-1/2})$
by the same duality as in (4).

Only the positive high triples with $s_1=r+s_2+s_3$, or a permutation,
can occur. The three choices of the largest leg are disjoint.
The squared norm is the input norm squared, tending to one, times
the corresponding sum of squared coefficients. We may include all
positive labels in this sum at cost $O(K M\rho^{-4D})=o(z_M^2)$.
The unreflected vector converges along the subsequences of §3, so its
inner product with the remaining high contribution is $o(1+z_M)$.
It remains to evaluate
$$
 3\sum_{s,t>0\,;\ r+s+t<M/2}
      |u_{r+s+t}|^2 |v_s|^2 |v_t|^2 .
 \tag{11}
$$

**The coefficient.** Divide out $3/T_D(3)^4$ in (11). Write
$y=s/M$, $z=t/M$. The two reflected factors left are
$\cos^2(D\vartheta(y))\cos^2(D\vartheta(z))$,
$\vartheta(y)=\arccos(1-2\cos(\pi y))$ on $[0,1/2]$.
The unreflected factor is
$$
 \left(\frac{\cosh(D\,\operatorname{arcosh}(1+2\cos(\pi(y+z+r/M))))}
 {\cosh(D\log\rho)}\right)^2 .
$$
The mesh mean differs from the triangular integral at zero shift
by $O((1+D^2)/M)=o(1/D)$, using $|T_D'|\le D^2$ on $[-1,1]$
and the same bound up to a constant after division by $T_D(3)$ on
$[1,3]$. The latter follows from
$\sinh(Du)\le D\sinh(u)\cosh(Du)$.

Rescale $y=Y/\sqrt D$, $z=Z/\sqrt D$. The unreflected factor
converges to $\exp[-\pi^2(Y+Z)^2/\sqrt2]$ and is dominated by
$4\exp[-c(Y+Z)^2]$ for an absolute $c>0$, by the quadratic
maximum of $\operatorname{arcosh}(1+2\cos(\pi y))$ at zero.
On compact sets
$D\vartheta(Y/\sqrt D)=D\pi-\pi\sqrt{2D}\,Y+O(D^{-1/2})$.
Expanding the two cosine squares, the nonconstant terms go to zero
after integration by Fourier decay. The surviving factor is $1/4$.
The integral of the Gaussian on the positive quadrant is
$1/(\sqrt2\pi^2)$. Restoring $3/T_D(3)^4\sim48\rho^{-4D}$,
the mesh count $M^2$ and the Jacobian $D^{-1}$ gives $c_2 z_M^2$.
This proves (10).

### The lost fraction at the stated logarithmic degree

For $D=\lceil\log M/(2\log\rho)\rceil$, $z_M$ is between
$\rho^{-2}/\sqrt D$ and $1/\sqrt D$. In a fixed bounded window
containing the target in its interior, the fraction **outside**
the window is asymptotic to $c_2 z_M^2/w_r$. To justify the relative
error when the loss itself tends to zero, we still need a quantitative
bound on the unreflected vector. We provide it here.

Use $G=1+F$ on the common space. Write $I_N$ for the embeddings and
$P_N=I_N I_N^*$. Put $T=K=\lfloor\sqrt M\rfloor$ and let $P_{\le T}$
project onto grades at most $T$. For the massless Hamiltonians in the
same subtraction convention,
$$
 \|G^{-1/2}(H-I_N H_N I_N^*)P_{\le T}G^{-1/2}\|
       \le C M^{-1/4}\sqrt{\log M}.
 \tag{12}
$$
This is a form estimate, with output in the dual of the free form
domain. To prove it, truncate and make the replacements of (9).
The continuum tail has the same bound without the replacement cost.
For $k\le K$ the shifted current squares now agree on the low inputs,
since $T+2K<(M-1)/2$ for large $M$. A term on an unexcited deep
negative level cannot move a particle to an already filled level.
The pair creation indices and any mobile excitations stay within
the stated grades, and the subtractions agree. The coefficients
$a/(4N\sin^2(\pi k/(2N)))$ and $L/(\pi^2 k^2)$ differ by
$O_L(M^{-2})$ per mode. Their form cost is $O(K^2/M^2)$ since
the sandwiched square costs $O(k)$. The free energy relative
difference is $O(1/M+T^2/M^2)$ by the sine dispersion. This proves
(12). Applying $G$ instead of $G_N$ only changes the constants by
free comparability.

The discarded input of $I_N\Omega_N$ costs
$O(M^{-1/8}\sqrt{\log M})$ in free form norm by (8). Thus
$(H-e_N)I_N\Omega_N$ has this bound in the dual form norm using
(12) and the uniform form bound on the remainder. For large $N$,
$e_N$ approaches the fixed continuum ground cluster. On its orthogonal
complement the ratio $(E+b)/|E-e_N|$ is uniformly bounded, with $b$
as in §5. By the spectral theorem and form equivalence, the distance
to this cluster in free form norm is $O(M^{-1/8}\sqrt{\log M})$.
Choose a normalized projected ground vector $\Omega$ with this error.
There is no selection of a preferred limiting vacuum in this step.

On $F\le T$ a contributing signed triple has $|s_i|\le T+|r|$:
the occupied negative legs need holes of total grade at most $T$.
All multipliers there differ from one by $O(D(T+|r|)^2/M^2)$.
By telescoping and the dilation in §3 this is also a bound, up to a
constant, in free-form-to-Hilbert norm on the low input. Equation (8)
controls the remaining input. Hence the unreflected image differs from
$D_r\Omega$ by $O(M^{-1/8}\sqrt{\log M})$ in norm.

Finally use (12) in reverse on the continuum eigenvector $D_r\Omega$.
The continuum version of (8) follows from the same proof with exact
shifts, the continuum tail and no cosine error. The part outside
$P_N$ is above grade $(M-1)/2$. The restriction of $D_r\Omega$ has
mesh residual at $e+r\omega$ of order $M^{-1/8}\sqrt{\log M}$ in
dual form norm. The spectral theorem off the chosen window therefore
bounds the unreflected leakage in norm by the same order. All
discarded terms in §6 are $o(z_M)$ at this $D$, and the retained
high triple loses only a vanishing relative norm to the bounded window.
Squaring the outside norm and dividing by (10) gives the claim.

## 7. A finite check and the observable it tests

At $g=m=0$ only positive labels survive on the sea. One reflection
is impossible. Two give (11). Three require $s_1+s_2+s_3=M-r$,
disjoint from (11) since an overlap would require a leg $M/2$.
The target coefficients have $s_1+s_2+s_3=r$. At $r=3/2$ the
target weight is $|u_{1/2}|^6$.
The [calculation](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/baryon_filter.py)
evaluates these sums by convolution and checks them against expansion
of (6) in site space at both target grades for $N=8,10,16,24$ and
$D=0,\ldots,5$. The table gives fractions on the first free baryon,
rounded to the digits shown.

$$
\begin{array}{r|rrrr}
 N &D=1&D=2&D=3&D=4\\\hline
 64&0.23352&0.99876&0.9999993&1.00000\\
 1024&0.00113&0.73941&0.99980&0.9999999\\
 16384&0.0000044&0.01089&0.95118&0.99997\\
 262144&0.000000017&0.000043&0.07068&0.99159
\end{array}
$$

![Free-sea target fractions at fixed filter degree and the coefficient in the two-reflection integral. The right plot takes the mesh limit before varying the degree.](baryon-filter.png)

Run `OPENBLAS_NUM_THREADS=1 python3 baryon_filter.py` here with NumPy,
SciPy and Matplotlib. The floating-point checks illustrate the
mechanism. The inequalities above give the interacting limits.

The [interacting finite-mesh comparison](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/folded-baryon.md)
uses the whole signed-orbital truncation and the calibrated on-site
determinant as two endpoints. The filter fills the gap in spatial
range between them. The estimates hold at one time, in a fixed
physical box, and with fixed maximal field degree. They do not give
a nonzero-mass analogue of the pure line or any positive mass gap
uniform in volume. For example $3\omega/2$ itself vanishes as
$L\to\infty$.
