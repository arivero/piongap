---
title: "Complementary colour minors in a massless open box"
subtitle: "An exact relation between the bilinear and four-quark spectral measures"
date: 12 December 2026
---

## Abstract

One local chiral bilinear and the square of its conjugate in
two-dimensional one-flavour $SU(3)$ gauge theory excite the same
interacting colour degrees of freedom. Their quark-number oscillators
differ. We compute the difference at finite length $L$, including the
boundary term, for every gauge coupling. At the centre of the interval
the four-quark correlator is the bilinear correlator times
$\coth^2(\pi\tau/(2L))/(4L^2)$ at Euclidean separation $\tau>0$.
In energy space an atom of weight $Z$ in the bilinear measure
contributes $Z/(4L^2)$ at the same energy and $nZ/L^2$ at each
energy shifted up by $n\pi/L$. Contributions at coincident energies
add. We prove convergence from two-site staggered operators with an
explicit subtraction and a removable free energy cutoff. We give
the corresponding identity for any number of separated insertions.
An application to a possible massive supersymmetric deformation
requires additional matching assumptions.

## 1. The prediction

Take the massless continuum limit of the open colour-singlet chain
with zero exterior flux. Use $\operatorname{tr} T^A T^B=\delta^{AB}/2$,
hopping $1/(2a)$ and electric coefficient $g^2a/2$ at spacing
$a=L/N$. Put $\omega=\pi/L$. In the folded description the quark
creation field is
$$
 \chi_i^\dagger(x)=(2L)^{-1/2}\sum_{s\in\mathbb Z+1/2}
 c_{s,i}^\dagger e^{i\omega s x},\qquad i=1,2,3.
$$
The negative orbitals are filled in the free sea. The two chiral
components at a physical point $0<x<L$ are represented by $\chi(x)$
and $\chi(-x)$. We choose their relative phase by defining
$$
 B_i(x)=\chi_i^\dagger(x)\chi_i(-x),\quad
 O=\sum_i B_i,\qquad
 P=2\sum_{i<j}B_i B_j=O^2 .
 \tag{1}
$$
In this convention the staggered mass couples to $-(O+O^\dagger)$,
as checked in §6. The individual $B_i$ carry a basis choice in colour
space. Both sums in (1) are physical. Although the arguments on the
folded circle differ, these insertions are local on the original
interval. The square is formed with distinct colours **before**
any energy projection. Fermion antisymmetry removes the repeated
colour at a common point.

Let $\Omega$ be any normalized neutral ground vector of energy $e$.
For $\tau>0$ write
$$
 C[U,V](x,y;\tau)=\langle\Omega|
 U(x)e^{-\tau(H-e)} V(y)|\Omega\rangle,\qquad
 h_x=\frac{2\sin(\omega x)}{\omega},\quad
 d(z)=\frac{2\sinh(\omega z/2)}{\omega}.
$$
These are **full** correlators. Their definition as convergent spectral
sums is proved below.

**Theorem.** For all $g\ge0$, fixed $L>0$ and interior $x,y$,
$$
 C[P,P^\dagger](x,y;\tau)=\frac1{\pi^2}
 \left(\frac1{|d(\tau+i(x-y))|^2}+\frac1{h_xh_y}\right)
 C[O^\dagger,O](x,y;\tau).
 \tag{2}
$$
The pairing with $O^\dagger$ on the left matters. The corresponding
one-point identity in the phase of (1) is
$$
 \langle P(x)\rangle=\frac{i}{\pi h_x}\langle O^\dagger(x)\rangle .
 \tag{3}
$$
The four-quark operator has a different normalization from the square
of a bilinear with its one-point function removed. Subtracting the
disconnected parts from (2) leaves an extra term
$\langle O^\dagger(x)\rangle\langle O(y)\rangle/
(\pi^2|d(\tau+i(x-y))|^2)$ on the right, in addition to the stated
factor times the connected bilinear correlator.

At equal positions let $\nu_X$ be the measure of $X(x)\Omega$,
with its left insertion $X^\dagger$, and excitation energy as
variable. Write $T_a$ for translation of a measure *upwards* by
$a$. Then
$$
 \boxed{\displaystyle
 \nu_{P^\dagger}=\frac{\nu_O}{\pi^2h_x^2}
        +\frac1{L^2}\sum_{n\ge1}n\,T_{n\omega}\nu_O .}
 \tag{4}
$$
Indeed $|d(\tau)|^{-2}=\omega^2\sum_{n\ge1}n e^{-n\omega\tau}$.
The measures are locally finite with all positive-time Laplace
transforms finite, so Laplace uniqueness gives (4). The formula also
holds with both fields conjugated. By §5 these measures are nonzero.
They need not have finite total mass.

For example, at $x=L/2$ the factor in (2) reduces to
$\coth^2(\omega\tau/2)/(4L^2)$. In the bulk limit, if the walls
recede with $x-y$ fixed and finite correlators exist, the factor
becomes $1/(\pi^2[\tau^2+(x-y)^2])$. At fixed $L$ and long time
the wall term instead remains. This difference is present already
in the free theory.

### Background and scope

The factorization of a mass bilinear into colour and charge fields
is classical [Frishman and Sonnenschein, Eqs. (3.23)–(3.25)](https://arxiv.org/pdf/hep-th/9207017#page=28).
The open-boundary folding and chiral vertex products are established
methods [Fabrizio and Gogolin, Eqs. (4)–(9)](https://arxiv.org/pdf/cond-mat/9504011#page=5)
and [Chua et al., Eqs. (6.4)–(6.12)](https://arxiv.org/pdf/2006.03344#page=19).
For the gauge theory see the
[temporal Hamiltonian split of Delmastro, Gomis and Yu, Eqs. (4.45)–(4.47)](https://arxiv.org/pdf/2108.02202#page=30)
and the [one-flavour $U(1)_3$ example following (5.18)](https://arxiv.org/pdf/2108.02202#page=44).
We use the exact massless open-box Hamiltonian. This permits explicit
control of the complementary minors, arbitrary charge-oscillator
descendants, the wall contribution and the regulator. No assumption
about an infinite-volume colour gap enters (2)–(4).

## 2. The neutral oscillator space

For $k>0$ set
$$
 A_{k,i}=\sum_s :c_{s-k,i}^\dagger c_{s,i}: ,\qquad
 A_k=\sum_i A_{k,i},\qquad a_k^A=\sum_s :c_{s-k}^\dagger T^A c_s: .
$$
Negative indices are adjoints. The colons refer to the free sea.
The three oscillator algebras have
$[A_{k,i},A_{-l,j}]=k\delta_{kl}\delta_{ij}$ for $k,l>0$.
All the $a_k^A$ commute with $A_l$, including the central term
because $\operatorname{tr}T^A=0$. In a neutral singlet the three
individual charges vanish by the two Cartan constraints.
In this sector the oscillator monomials for each colour are complete
by the partition count at fixed free grade. The total oscillator
and its two orthogonal differences separate. Global colour
projection acts on the latter factor.

Here and below we use the
[continuum form of the interval](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/papers/fixed-box-continuum/paper.md)
with [massless charge separation](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/papers/fixed-box-continuum/massless-charge-tower.md).
The free grade and the Hamiltonian on the neutral singlets are
$$
 \begin{aligned}
 F&=L_0+C_0,\qquad L_0=\sum_{k>0} A_{-k}A_k/3,\\
 H&=\omega L_0+H_c,\qquad
 H_c/\omega=C_0+\lambda W,\quad \lambda=(gL)^2/\pi^3,\\
 W&=\sum_{k>0,A}\frac{(a_k^A+a_{-k}^A)^2/4-k/8}{k^2}.
 \end{aligned}
 \tag{5}
$$
The energy subtraction is common to all sectors. $C_0$ measures
free grade on the relative factor, $\mathcal K$ after taking
singlets. A ground vector has the form $|0\rangle\otimes v_0$,
with common oscillator vacuum $|0\rangle$ and colour ground
vector $v_0$. Colour degeneracy is allowed. The interaction can
change the relative factor substantially.

### A normal-ordered bilocal

For any real linear combination $X_k$ of the individual oscillators,
write
$$
 E_x(X)=\exp\left(2i\sum_{k>0}\frac{\sin(k\omega x)}k X_{-k}\right)
         \exp\left(2i\sum_{k>0}\frac{\sin(k\omega x)}k X_k\right).
$$
Interpret this first between finite free grades. The formula for one
colour on its zero-charge subspace is
$$
 B_i(x)=b_x E_x(A_i),\qquad
 b_x=\frac1{2\pi i h_x}.
 \tag{6}
$$
Indeed the vacuum contraction is
$(2L)^{-1}\sum_{s<0}e^{2i\omega sx}=1/(4iL\sin(\omega x))$
by the Abel limit. Each commutator with $A_{\pm k,i}$ is multiplication
by $\pm2i\sin(k\omega x)$, for both sides of (6). Commuting through
the oscillator monomials now proves equality. Thus the scalar term in
(6) is the wall contraction, with its sign fixed by the occupied
orbitals. Individual terms $B_i$ need only act in the ambient
zero-charge space before taking the invariant sum.

Put $R_{k,i}=A_k/3-A_{k,i}$ and define $Y_x=\sum_i E_x(R_i)$.
Complementing a pair of distinct colours by its missing colour gives
$$
 \begin{aligned}
 O^\dagger(x)&=-b_x E_x(-A/3)Y_x,\\
 P(x)&=2b_x^2 E_x(2A/3)Y_x .
 \end{aligned}
 \tag{7}
$$
In fact $A_j+A_l=2A/3+R_i$ when $i,j,l$ are distinct. Also
$-A_i=-A/3+R_i$. The relative and total modes commute, and different
colours in (1) have no mutual contraction. These are identities
of matrix elements with normal ordering completed before imposing
a cutoff. Since $O^\dagger$ is a singlet and its common-oscillator
vacuum matrix element is $-b_xY_x$, the latter maps singlets to
singlets in the sense of forms. The interacting colour operator in
the two lines of (7) is exactly the same.

## 3. Separated insertions and all spectral weights

For a pair of insertions of charge factors $E_x(p A/3)$ and
$E_y(q A/3)$, common-oscillator propagation for a time $t>0$
gives the contraction
$$
 \exp\left(-\frac{4pq}{3}\sum_{k\ge1}
    \frac{e^{-k\omega t}}k\sin(k\omega x)\sin(k\omega y)\right).
 \tag{8}
$$
The sign follows from the two factors $i$ and the commutator
$[A_k,A_{-k}]=3k$. Exponentials with more than two separated
insertions give the product over ordered pairs. Define
$$
 R(x,y;t)=\frac{|d(t+i(x+y))|^2}{|d(t+i(x-y))|^2}
        =1+\frac{h_xh_y}{|d(t+i(x-y))|^2}.
$$
The sum in (8) equals $\tfrac14\log R(x,y;t)$.
For (2), $(p,q)$ changes from $(-1,1)$ to $(2,-2)$.
The quotient of the two charge factors is $R$ and the quotient of
the scalar prefactors is $1/(\pi^2h_xh_y)$. The colour propagation
is unchanged. This proves (2) without dividing by any measured
correlator.

More generally, use $P^+=P$, $P^-=P^\dagger$, $O^+=O$,
$O^-=O^\dagger$ and $\sigma_i\in\{1,-1\}$. At strictly ordered
Euclidean times $t_1>\cdots>t_l$,
$$
 \left\langle\prod_i P^{\sigma_i}(x_i,t_i)\right\rangle
 =
 \prod_i\frac{\mathrm i\sigma_i}{\pi h_{x_i}}
 \prod_{i<j} R(x_i,x_j;t_i-t_j)^{-\sigma_i\sigma_j}
 \left\langle\prod_i O^{-\sigma_i}(x_i,t_i)\right\rangle .
 \tag{9}
$$
Here $\mathrm i$ is the imaginary unit. This also proves (3).
The result holds to every order in
the number of insertions, nonperturbatively in $g$. It says nothing
about the contact terms in integrated products at coincident points.

For a bounded preliminary regulator put $X_\epsilon=
e^{-\epsilon F}X e^{-\epsilon F}$ for each already formed insertion.
In (9) replace $t_i-t_j$ inside $R$ by
$t_i-t_j+2(j-i)\epsilon/\omega$ and use the heated fields on
both sides. This identity is exact for every $\epsilon>0$.
Only the common oscillator has been commuted through the physical
propagator. On the relative factor one must retain the interleaved
free heat operators, in the same order on both sides. This regulator
is free imaginary-time evolution. It differs both from interacting
time evolution and from smoothing the gauge field by gradient flow.
The next sections remove it.

## 4. Continuum domains and removal of the cutoff

The operators at a point need not create Hilbert vectors without
damping. We prove that all separated matrix elements above have a
well-defined limit. Constants may depend on $g,L$ and the interior
positions. Spatial estimates are uniform on compact subintervals.

### Growth of the relative vertex

Between relative grades at most $T$, only oscillator frequencies
$k\le T$ occur in a normal-ordered vertex. For $R_i$ their level
is $2/3$. The finite exponential is a unitary displacement times
the scalar
$$
 \exp\left(\frac43\sum_{k\le T}\frac{\sin^2(k\omega x)}k\right)
 \le C_x(1+T)^{2/3}.
$$
The inequality follows by writing $2\sin^2 u=1-\cos(2u)$ and
summing the cosine by parts. The same calculation gives exponent
$p^2/3$ for $E_x(pA/3)$. Thus the full compression of $O$ or
$P$ between free grades at most $T$ has norm at most
$C_x(1+T)$ or $C_x(1+T)^2$, respectively.

For $2/3<\alpha<1$, dyadic decomposition in the two free colour
grades gives
$$
 |Y_x[v,w]|\le C_{x,\alpha}
 \|(1+C_0)^\alpha v\|\,\|(1+C_0)^\alpha w\| .
 \tag{10}
$$
Indeed, the block between scales $2^j$ and $2^k$ has norm at most
$C_x 2^{2\max(j,k)/3}$, which is summable after multiplying by
$2^{-\alpha(j+k)}$. The bound also holds with either grade cut
independently, or with free heat on each side.

### The interacting eigenvectors have the required regularity

Here is a short argument in the conventions of (5). For a normalized
singlet put $h=\langle C_0\rangle$. With $a=a_k^A$,
$N_{kA}=\|a\psi\|^2$, the current algebra gives
$$
 [a,a^\dagger]=k/2,\qquad
 \sum_{k,A}N_{kA}=2h .
$$
For the second identity the free colour stress is
$C_m=\tfrac14\sum_{n,A}:a_{m-n}^A a_n^A:$, and the zero-mode
term at $m=0$ vanishes on singlets. This follows by contracting
the three free fermions with
$\sum_A T^A_{ij}T^A_{kl}=(\delta_{il}\delta_{jk}
-\delta_{ij}\delta_{kl}/3)/2$ as in
[the current calculation, §2](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/charge-supercurrent.md).

The absolute expectation of one summand of $W$ is bounded by
$$
 \frac{N_{kA}+\sqrt{N_{kA}(N_{kA}+k/2)}}{2k^2}
 \le \frac{N_{kA}}{k^2}+\frac{\sqrt{N_{kA}}}{\sqrt8\,k^{3/2}} .
$$
Consequently the tail above $K$ costs at most
$C(h/K^2+\sqrt h/K)$ by Cauchy–Schwarz. This is a sandwiched
norm bound $C/K$ relative to $G=1+C_0$. Keeping a finite set of
positive current squares less the sea constants ensures that, for
a large fixed $b$, the bounded form matrix
$$
 B=G^{-1/2}(H_c+b)G^{-1/2}
$$
has $cI\le B\le CI$ for some $c>0$. We claim
$$
 \|\mathbf1_{C_0>T}G^{1/2}(H_c+b)^{-1}\|\le C(1+T)^{-1/2}.
 \tag{11}
$$
In $G^{1/2}(H_c+b)^{-1}=B^{-1}G^{-1/2}$ replace $B$ by its
current truncation at $K=\lfloor\sqrt T\rfloor$. For large $T$
this costs $O(T^{-1/2})$ on the inverse. Each current shifts
free grade by its signed index, so the truncation has bandwidth
$2K$. On $[c/2,2C]$ a degree $O(\log T)$ geometric polynomial
in $1-z/(2C)$ approximates $1/z$ to $1/T$. Its bandwidth is
less than $T/2$. Only the input above $T/2$ can reach $T$, at
cost $O(T^{-1/2})$ from $G^{-1/2}$. This proves (11).

In particular $G^\alpha(H_c+b)^{-1}$ is bounded for every
$\alpha<1$ by summing dyadic tails. The same proof holds on all
neutral charge grades with $C_0$ replaced by $F$ and $H_c$ by $H$.
It follows from (10) that matrices of the relative field between
interacting colour eigenvectors grow at most polynomially in their
energies. In a product eigenbasis of (5), the common oscillator
bounds add only polynomial factors in the two charge grades.
These estimates hold uniformly for $e^{-\epsilon F}$ and for
sharp cutoffs $\Pi_T=\mathbf1_{F\le T}$ on both sides of each
insertion. For the latter, fix the two external charge grades and
cut the relative grades at the two remaining budgets.

Coercivity and the free partition count imply a finite heat trace
at every positive time. Hence every spectral sum at strictly
separated times converges absolutely and the regulators may be
removed by dominated convergence. This proves (2)–(4) and (9)
for the continuum point insertions. It also specifies their
spectral measures when a single energy has several independent
eigenvectors.

## 5. A nonzero signal at every coupling

The relative field could in principle annihilate the chosen colour
ground state, making the comparison empty. We rule this out. The
following free heat asymptotic holds for every $v$ in the domain
in (10), with $s>0$ dimensionless.
$$
 \lim_{s\downarrow0}s^{4/3}
 \|e^{-sC_0/2}Y_x v\|^2
   =3(2\sin(\omega x))^{4/3}\|v\|^2 .
 \tag{12}
$$
The same result holds for $Y_x^\dagger$. Work first with a finite
relative grade vector in the sector of zero individual charges.
Separate its finitely many occupied oscillator frequencies from
the higher vacuum frequencies. For a single summand in $Y_x$
the full vacuum factor in the squared norm is
$$
 \exp\left(\frac83\sum_{k>0}\frac{e^{-ks}\sin^2(k\omega x)}k\right)
 =\left(\frac{|1-e^{-s+2i\omega x}|}{1-e^{-s}}\right)^{4/3}.
$$
Removing finitely many modes divides out their vacuum factors.
On those modes the heated norm tends to the same factors times
$\|v\|^2$ by the unitary displacement formula. For different
summands the relative level is $-1/3$ instead of $2/3$. Their
high-frequency factor is the inverse square root of the diagonal
factor, so these cross terms vanish in the scaled limit.

To extend the limit, use a dyadic output block of size $2^j$.
The bound used for (10), summed over the input blocks only, gives
output norm at most $C2^{2j/3}\|G^\alpha v\|$. Thus
$s^{2/3}e^{-sC_0/2}Y_x$ is uniformly bounded from this domain
to the Hilbert space for $0<s\le1$. Density proves (12).

For completeness, nonzero free matrix elements here imply nonzero
interacting ones. Every finite-grade colour singlet lies in
$D(H_c)$. Above its grade, the $k$th subtracted square acts by
$(a_{-k}^A)^2/4$ before division by $k^2$, of norm $O(k)$
by (1) of the current calculation. For one input grade the
different output grades are orthogonal, so the tail converges in
norm. The spectral expansion of any such test vector therefore
converges in the graph norm of $H_c$, hence in $D(G^\alpha)$
by (11). If all colour energy matrix elements from $v_0$ vanished,
(10) would give zero against every finite grade, contradicting
(12). The common oscillator vacuum matrix element in (7) is
nonzero as a scalar multiplier. This proves that the two measures
in (4) are nonzero.

### Low lines and a wall prediction with no fitted amplitude

When the colour ground state is simple, denote the next colour
excitation energy by $\Delta_c$. At $n\omega<\Delta_c$ only
the common oscillator can be excited. Write $a_{p,n}(x)$ for
the coefficient of $q^n$ in
$$
 \exp\left(\frac{4p^2}{3}\sum_{k\ge1}
             \frac{\sin^2(k\omega x)}k q^k\right).
$$
Equation (8) gives the total residue at each such line,
including all its degeneracies.
$$
 \nu_O(\{n\omega\})=a_{1,n}(x)|\langle O\rangle|^2,\qquad
 \nu_{P^\dagger}(\{n\omega\})=a_{2,n}(x)|\langle P\rangle|^2.
$$
At the centre the first three positive coefficients are
$(4/3,8/9,68/81)$ and $(16/3,128/9,2192/81)$ respectively.
The [colour isolation bound, §5](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/charge-supercurrent.md#5-isolating-the-doublet-without-truncating-the-currents)
allows the first line for $0\le gL\le15$, the second for
$0<gL\le15$ and the third for $7\le gL\le12$.

Now let $x\downarrow0$ **after** taking the continuum limit.
The bound in (10) can be taken uniform up to the wall for $Y_x$.
Indeed $\sum_{k\le T}\cos(2k\theta)/k$ is bounded below uniformly.
Replace the sharp sum by the one damped by $e^{-k/T}$, with bounded
absolute error by direct summation. The damped sum is
$-\log|1-e^{-1/T+2i\theta}|\ge-\log2$. On every pair of finite
grades $Y_x\to3I$ by its exponential formula, so (10) gives
$\langle O\rangle/b_x\to3$ and $\langle P\rangle/b_x^2\to6$.
For each fixed $n>0$, $a_{p,n}(x)\sim4p^2 n(\omega x)^2/3$,
since terms involving at least two oscillators cost $O(x^4)$.
Combining the two limits gives
$$
 \lim_{x\downarrow0}\nu_O(\{n\omega\})=\frac{3n}{4L^2},\qquad
 \lim_{x\downarrow0} h_x^2\nu_{P^\dagger}(\{n\omega\})
       =\frac{3n}{\pi^2L^2},\qquad n\omega<\Delta_c .
$$
These limits also hold at the other wall. They concern the
inelastic residues of the fields of (1). Measuring at a fixed
number of lattice spacings from a wall takes a different limit.

## 6. A two-site realization on the original mesh

Let $M=N+1$ and $a_*=L/M$. The latter specifies the sine-wave
coordinates and external-field normalization. The Hamiltonian still
uses $a=L/N$. At a bond $(n,n+1)$ use $x_n=(n+1/2)a_*$.
Transport $c_n$ to $n+1$ with the one link and call the result $o$.
Set $e'=c_{n+1}$ and define orthogonal three-colour orbitals
$$
 l=(e'+i o)/\sqrt2,\qquad r=(e'-i o)/\sqrt2,\qquad
 X_i=\frac{(-1)^n}{2a_*}l_i^\dagger r_i,\qquad X=\sum_i X_i.
$$
Only invariant sums will be used. The required operators are
$$
 \begin{aligned}
 d_n&=-\frac{i(-1)^n}{4L}\csc\frac{\pi}{2M},\\
 O_N&=X+3d_n,\\
 P_N&=X^2+4d_n X+6d_n^2 .
 \end{aligned}
 \tag{13}
$$
In particular $P_N$ is formed as
$2\sum_{i<j}(X_i+d_n)(X_j+d_n)$. Replacing it by $O_N^2$
would add an unwanted bilinear and a scalar. The expressions
in $X$ are gauge invariant on the original bond.

### Sign and subtraction

In axial gauge the occupied sine indices are $j>M/2$, and the
per-colour occupations on all sites equal $1/2$. Summing
$2\sin(\pi jn/M)\sin(\pi j(n+1)/M)/M$ over those indices gives
$$
 \langle c_{n+1,i}^\dagger c_{n,i}\rangle_f
 =\frac{(-1)^n\csc(\omega x_n)-\csc(\pi/(2M))}{2M}.
$$
Thus $\langle X_i\rangle_f=b_{x_n}-d_n$. The subtraction in
(13) restores the wall contraction exactly at every mesh, while
removing the alternating cutoff term. It uses no interacting
expectation value. On bonds starting at odd sites
$-2a_*(O_N+O_N^\dagger)=n_{n+1}-n_n$, with $n_j$ the summed site
occupation. These bonds give the staggered mass term.

To see the field limit, restrict $\chi$ to the mesh labels
$s=M/2-j$ and call it $\chi_N$. The exact sine expansion is
$$
 c_n=i\sqrt{a_*}\left[
 (-i)^n\chi_N(-na_*)-i^n\chi_N(na_*)\right] .
$$
On low labels $l/\sqrt{2a_*}$ approaches $i^n\chi(x_n)$ and
$r/\sqrt{2a_*}$ approaches $(-i)^n\chi(-x_n)$, proving the phase
and factor in $X_i$. Normal ordering with respect to the free sea
leaves $X_i+d_n=:X_i:+b_{x_n}$. There are no contractions between
different colours. This proves convergence of (13) on fixed free
grades, including the scalar and lower-degree terms in $P_N$.

### A simultaneous limit for a physical measurement

Use $\Pi_T=\mathbf1_{F\le T}$ on both sides of each already formed
operator (13). On the mesh $F$ counts absolute signed labels of
particles and holes relative to the free sea. This projection
commutes with global colour. To implement it before axial gauge
fixing, parallel transport the orbitals to a common point along
the unique paths. The two-site insertions are local. The **grade
projection is a separate, spatially extended filter**. It is also
different from a cutoff on the interacting energy.

For any fixed number $l$ of insertions at strictly ordered times,
choose the nearest interior bonds to fixed positions and
$$
 T=T_N=\max\{T_0,\lfloor M^{1/(16l)}\rfloor\},\qquad T_0\ge3\ \text{fixed}.
 \tag{14}
$$
The fixed minimum keeps the first three grades available once
$M>4T_0$. Convergence can be slow. The power alone would reach
grade two at $M=2^{32}$ for a two-point function. At finite mesh vary
$T_0$ to test colour truncation, keeping $T<M/4$.
With the projected probes the original mesh correlators converge
to (9), in the following sense. For any sequence of neutral ground
vectors one can use normalized continuum ground vectors at distance
$o(1)$ from the embedded ones. The comparison holds in those vectors,
and thus along every subsequence on which the ground vectors
converge. If the continuum vacuum is unique the ordinary limit
follows. In all cases the difference between the two sides of the
test tends to zero without selecting a subsequence.

We give error bounds to justify this particular removal schedule.
Embed the mesh by its signed particle and hole labels. For
$1\le T<M/4$ all free states of grade at most $T$ are present.
In a fermion-normal-ordered matrix element between those states
every excitation label must have magnitude at most $T$. Only
the explicitly retained sea contractions escape this statement.
On the truncated orbitals one field of (1) has norm $O(\sqrt{1+T})$
by the canonical anticommutators. Moving the coordinate by
$O(a_*)$ costs $O((1+T)^{3/2}/M)$, by the square sum of the
Fourier coefficient differences. These estimates apply separately
to particle and hole parts, so also to the normal products.
For either operator and its conjugate,
$$
 \begin{aligned}
 \|\Pi_T X_{\rm source}\Pi_T\|&\le C(1+T)^2,\\
 \|\Pi_T(X_{{\rm source},N}-X_{\rm source})\Pi_T\|
            &\le C(1+T)^3/M .
 \end{aligned}
 \tag{15}
$$
Here $X_{\rm source}$ denotes $O$ or $P$. The second bound uses
the exact restoration of $b_{x_n}$ and its smoothness away from
the endpoints.

We also need a rate for propagation. Write $G_f=1+F$, and choose
$b$ so $H+b$ and $H_N+b$ are uniformly positive and coercive on
this free form norm. Let $I_N$ denote the mesh embedding.
On the neutral singlets,
$$
 \big\|I_N(H_N+b)^{-1}I_N^*-(H+b)^{-1}\big\|
 \le C M^{-1/4}\sqrt{\log(2M)} .
 \tag{16}
$$
Here is a derivation specialized to the massless case. Put
$U=K=\lfloor\sqrt M\rfloor$. On inputs of free grade at most
$U$ compare the forms, measuring the output in the dual free
form norm. The continuum current tail above $K$ costs $O(1/K)$
as in §4. The mesh tail costs $O(\sqrt{\log(2K)/K})$ by
[the uniform ultraviolet estimate, Eq. (5)](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/papers/fixed-box-continuum/paper.md#3-the-ultraviolet-bound).
Its massless proof uses $LE_{N,s}\ge c|s|$.

In the first $K$ mesh currents replace the cosine
$\cos(\pi k(n-1/2)/N)$ by $\cos(\pi kn/M)$ and change the
sea subtraction with it. The one-body difference has norm
$O(k/M)$ and Hilbert–Schmidt norm $O(k/\sqrt M)$.
The associated field times $G_f^{-1/2}$ has norm $O(k/\sqrt M)$.
Indeed the number-preserving part costs the one-body norm times
excitation number, whose square is bounded by $CF$. For pair
annihilation use Cauchy–Schwarz in the particle label and the
squared row norms, and for creation use the pair commutator.
The original current times $G_f^{-1/2}$ has norm $O(\sqrt k)$
by [Eqs. (2)–(4) there](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/papers/fixed-box-continuum/paper.md#2-a-uniform-estimate-on-pairs-created-out-of-the-sea).
The change of the squares and their subtractions, summed with
weights $O(k^{-2})$, therefore costs $O(\sqrt{K/M})$.

The replacement shifts the sine index by $\pm k$. No occupied
excitation or new particle–hole pair can reach a sine endpoint
during either of the two shifts because $U+2K<M/2-1$ for large
$M$. The shifted squares with their sea subtractions agree with
the continuum ones on these inputs. The electric weights differ
by $O(M^{-2})$ per mode by Taylor expansion of the discrete
Laplacian, costing $O(K^2/M^2)$ in total. The relative free
energy error is $O(1/M+U^2/M^2)$ from the sine dispersion.
Together these bounds give $O(M^{-1/4}\sqrt{\log(2M)})$ in the
sandwiched comparison on $\Pi_U$ inputs.

For a unit forcing $f$ put $v=(H+b)^{-1}f$. By the full-space
version of (11), discarding $(1-\Pi_U)v$ costs $O(U^{-1/2})$
in free form norm. Testing the mesh equation for $I_N^*\Pi_U v$
against arbitrary mesh form vectors therefore leaves a residual
in dual norm bounded by the right side of (16). Coercivity bounds
the free form norm of the solution error by this residual times a
constant. This proves (16).

The same rate holds for heat propagation at each fixed positive
time. On the common resolvent spectral interval use a smooth
compactly supported extension of $z\mapsto e^{-t/z}$ for $z>0$,
zero at and below zero. Fourier inversion and the Duhamel bound
$\|e^{isA}-e^{isB}\|\le |s|\|A-B\|$ for bounded self-adjoint
matrices or operators give this claim. The ground cluster projection
also has the same rate by a contour around the isolated top
resolvent eigenvalue. The projection of a unit mesh ground vector
onto the continuum ground space, followed by normalization, has
that error. The energy shift in the propagator has the same
estimate by the largest resolvent eigenvalue.

Telescope the $l$ insertions, the propagators and the two state
vectors. At common $T$ the comparison with the continuum projected
correlator costs at most
$$
 C_l\left[(1+T)^{2l}M^{-1/4}\sqrt{\log(2M)}
                +(1+T)^{2l+1}/M\right].
$$
Both terms tend to zero in (14). Section 4 removes the remaining
continuum projections. This proves a measurement prescription in the
original mesh, with a specified order of the field products and
projections. We have not proved convergence for the completely
unfiltered two-site insertion at a point in the interacting theory.
At $g=0$ the projection can be omitted. Wick contract between
different times after restoring the same-time contractions by (13).
Each propagating label then has a uniform summable bound
$C e^{-c|s|\tau/L}$ at separation $\tau>0$ from the sine
dispersion. The low-label argument above and dominated convergence
give the same answer.

## 7. Independent normalization and the massive alternative

### A vacuum check and two residues

For $g=0$ the relative factor is in its free vacuum. Direct
contractions of the individual colours give
$$
 C[O^\dagger,O]=\frac{3(R+2)}{4\pi^2h_xh_y},\qquad
 C[P,P^\dagger]=\frac{12(R^2+2R)}{16\pi^4 h_x^2h_y^2}.
$$
In the second expression three pairs of minors coincide in colour,
with two cross-contractions each, and six share one colour.
Both the bulk singularity and the wall term agree with (2).
For example at the centre the first free inelastic weights are
$3/(4L^2)$ and $3/(4L^4)$.

The same microscopic normalization can be read from a local
supercurrent test. Use unit-contraction fields $\ell_i,r_i$ on
the plane, given by $\sqrt{2\pi}$ times the canonical chiral
fields in the phase of (1). For this paragraph
$O=\sum_i\ell_i^\dagger r_i/(2\pi)$. Write $D_L^+=
\ell_1^\dagger\ell_2^\dagger\ell_3^\dagger$ and
$D_R^-=r_3r_2r_1$. Let $D\star X$ mean the coefficient of the
simple pole as that chiral current approaches $X$ in the indicated
order. Then
$$
 D_L^+\star(D_R^-\star O^\dagger)=
 \frac1{2\pi}\sum_{j<k}\ell_j^\dagger\ell_k^\dagger r_k r_j
 =\pi P .
 \tag{17}
$$
In the term with missing colour $i$ the first contraction crosses
$i-1$ fermions, the second crosses $3-i$ after moving $\ell_i$
past the remaining pair. The product of signs is positive.
Reversing the odd ordering changes the sign. For the currents
$G=\sqrt{2/3}D$ of the
[charge algebra](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/charge-supercurrent.md)
the coefficient in (17) becomes $2\pi/3$. In particular the
coefficient is fixed by the same current that maps the density
oscillation to a baryon. The calculation uses local contractions
at the two distinct folded arguments in the interior. It tests a
descendant insertion. The mixed supercharge anticommutator that
generates time translation is a different test.

### A second deformation with a measurable coefficient

The following statements concern a proposed continuum scaling
experiment. The preceding theorems use $m=0$ and zero four-fermion
coupling. To apply them to the proposals assume a bulk limit, a
decoupled gapped colour sector, and regular matching at the scale
$g$. Write $\beta=\sqrt{4\pi/3}$ for the frequency of the quark mass
operator and normalize $V_n=\exp(i n\beta\Phi)$ by short-distance
coefficient one in the charge CFT. Its dimension is $n^2/3$.
If $O$ has leading amplitude $A g^{2/3}$ on $V_1$, $A>0$ up to
phase, (2) fixes the magnitude of the amplitude of $P$ on $V_2$
to $A g^{2/3}/\pi$ under the same identification. In particular
the unknown vacuum matrix element of the interacting colour
operator cancels between these amplitudes.

Keep $m=0$ and perturb by $\kappa(P+P^\dagger)$, with $\kappa$
the dimensionless coefficient **in this operator normalization**
at the matching scale. Suppose the charge radius is the
supersymmetric one, the first harmonic is forbidden, and the leading
effective perturbation after a field shift is
$-\mu_2(V_2+V_{-2})$, $\mu_2\sim A|\kappa|g^{2/3}/\pi$.
Then the canonical squared frequency is $16\pi/3$. In the conventions
of [Lukyanov and Zamolodchikov, Eqs. (5), (6), (10) and (12)](https://arxiv.org/pdf/hep-th/9611238#page=4)
the squared frequency is $2/3$ and $\xi=2$. The kink mass is predicted
to satisfy
$$
 \frac{M_K}{g}\sim\frac4\pi
 \left(\frac{\Gamma(1/3)}{\Gamma(2/3)} A|\kappa|\right)^{3/2}.
 \tag{18}
$$
The adjacent minima differ by $\pi/\beta$, so the original baryon
charge per kink is $1/2$. There are no breathers at this coupling.
A single such kink needs different vacua at the ends. An integer
baryon sector with ordinary ends cannot be identified with the
one-kink sector. One can instead measure the two-kink threshold
in the bulk, controlling wall states separately.

A direct comparison eliminates $A$. Denote the ordinary quark-mass
ray at $\kappa=0$ by $x=m/g\downarrow0$, with baryon mass $M_B$.
If the [one-flavour mass matching](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/lattice/staggered-hadrons/light-chain.md#the-bulk-comparator-and-the-absolute-scale)
holds with the same $A$, put
$$
 C_B=\lim_{x\downarrow0}\frac{M_B}{g x^{3/5}},\qquad
 C_K=\lim_{|\kappa|\downarrow0}\frac{M_K}{g|\kappa|^{3/2}} .
$$
Then the prediction for the **two separate rays** is
$$
 \frac{C_K}{C_B^{5/2}}=
 \frac4\pi\left(\frac{\Gamma(1/3)}{\Gamma(2/3)}\right)^{3/2}
 \left[
 \frac{2\Gamma(1/10)}{\sqrt\pi\,\Gamma(3/5)}
 \left(\frac{\pi\Gamma(5/6)}{\Gamma(1/6)}\right)^{3/5}
 \right]^{-5/2}
 =0.0499420139\ldots .
 \tag{19}
$$
A rescaling of the four-fermion source would change this number.
The massless measurement (4) fixes the relative operator convention
before either massive experiment.

The coefficient assumes regular matching to the supersymmetric ray. For the microscopic quartic, the [free ultraviolet current calculation](charge-descent.md#the-microscopic-quartic-gives-a-distinguishable-current) finds a nonderivative term at first order. Emergence after eliminating the colour sector requires a separate match.

### A conservation test and its limits

In the charge CFT write $V_{p,q}=\exp[i(pX_L+qX_R)/\sqrt3]$,
where $X_L(z)X_L(w)\sim-\log(z-w)$, and likewise on the right.
Thus $V_n=V_{n,n}$ and $G_L^+=\sqrt{2/3}V_{3,0}$.
With the doubled perturbation one finds
$$
 G_L^+(z)V_{-2,-2}(w,\bar w)
 \sim\sqrt{2/3}\left[
 \frac{V_{1,-2}}{(z-w)^2}+\frac{3\partial V_{1,-2}}{z-w}\right].
$$
In the Euclidean action convention above, with
$\bar\partial(1/z)=\pi\delta^{(2)}(z)$, the double pole contributes
minus one derivative. The first-order equation is therefore
$\bar\partial G_L^+=2\pi\mu_2\sqrt{2/3}\,\partial V_{1,-2}$.
The current can be completed by the second component. In the
pure vertex perturbation no higher analytic local violation is
allowed by the weights. At order $j$ the putative coefficient of
$\mu_2^j$ would have weights $(3/2-j/3,1-j/3)$. For $j=2,3$ these
are $(5/6,1/3)$ and $(1/2,0)$, absent from the vertex products
with integer labels and nonnegative integer descendant levels.
For larger $j$ the right weight is negative. This is a local
conformal-perturbation check in the charge theory. Compare the
supersymmetric sine-Gordon construction of
[Warner, Eqs. (5.1)–(5.7)](https://arxiv.org/pdf/hep-th/9506064#page=13)
and the locality discussion of
[Fendley and Intriligator, §4.1](https://arxiv.org/pdf/hep-th/9111014#page=8).
The ordinary mass term instead gives a simple pole proportional
to $V_{2,-1}$ with no local derivative primitive. Charge-sector
conservation in the doubled theory does not imply a translation
identity on the massive microscopic colour sector.

### A lattice experiment and a marginal coupling

A local trial Hamiltonian term is $a_*\kappa_0\sum_n(P_N+P_N^\dagger)$
on **all** bonds with (13) and no grade projection in the action.
Writing $D=n_{n+1}-n_n$, $K_b=e'^\dagger o+o^\dagger e'$ and
$c_M=\csc(\pi/(2M))$, its summand before multiplication by
$a_*\kappa_0$ is
$$
 P_N+P_N^\dagger
  =\frac{D^2-K_b^2}{8a_*^2}
    -\frac{c_M K_b}{2La_*}-\frac{3c_M^2}{4L^2}.
$$
The subtraction visibly changes the hopping. Bulk one-site
translation changes the sign of the first harmonic and preserves
this interaction. In continuum chiral language the axial rotation
which sends $O$ to $-O$ permits $P$. The walls need separate
control, as the one-point terms already demonstrate.

There is an independent short-distance issue. Denote by $j_L,j_R$
the canonical quark currents and by $j_L^A,j_R^A$ their colour
counterparts. In the free ultraviolet theory the scalar marginal
part of the product is
$$
 P(z)P^\dagger(0)\big|_{\rm marginal,scalar}
 =-\frac1{\pi^2|z|^2}
   \left(\tfrac43 j_L j_R+2\sum_A j_L^A j_R^A\right).
 \tag{20}
$$
To verify this, use the complementary pair basis
$\tfrac12\epsilon_{ijk}\ell_j^\dagger\ell_k^\dagger$ and its
right-moving conjugate in (17). The single contractions of the left
pair with its adjoint give
$\delta_{ij}\sum_l:\ell_l^\dagger\ell_l:
-:\ell_j^\dagger\ell_i:$ divided by $z$. The right pair gives the
negative transpose with $r$ in place of $\ell$, divided by $\bar z$.
Multiply, sum over $i,j$ and use the colour completeness relation.
The two factors $2/(2\pi)^2$ of the minors and the conversion of
two unit-contraction currents to canonical ones give $1/\pi^2$.
Thus short-distance matching can generate logarithmic current
couplings at second order. This ultraviolet calculation differs
from perturbing the already matched charge CFT by an operator of
dimension $4/3$.

The quark current product moves the charge radius
[Delmastro and Gomis, §3.5](https://arxiv.org/pdf/2211.09036#page=38).
A lattice control uses the product of $l^\dagger l-3/2$ and
$r^\dagger r-3/2$ summed on the bonds with coefficient
$\rho_0/(4a_*)$, allowing for lower-degree subtractions.
The corresponding colour products can be controlled independently.
Fix the charge velocity from the neutral oscillator and check the
baryon-to-oscillator energy ratio $3/2$ in a scaling window
$g^{-1}\ll L\ll M_K^{-1}$ after accounting for boundary charge.
Test (4) first at zero deformation. Then track the radius,
the first harmonic, the normalization of the response to $\kappa_0$
and the kink boundary conditions before using (19).
For an approximately tuned constant dimension $4/3+\delta$,
the mass exponent changes from $3/2$ to $3/2+9\delta/4+O(\delta^2)$.
Even a vanishing drift with $\delta\log(1/|\kappa|)\to c$ can
multiply the limiting coefficient by $e^{-9c/4}$. To retain (19)
one needs $\delta=o(1/\log(1/|\kappa|))$ or corresponding integrated
control of a running dimension as well as amplitude matching.
The fixed-box theorem gives no continuum trajectory for the new
bare couplings and no equality between $\kappa_0$ and $\kappa$.
