---
title: "A baryon supercurrent and an isolated doublet in the open colour chain"
subtitle: "Massless one-flavour SU(3) in a continuum interval"
date: 12 December 2026
---

## Abstract

At baryon chemical potential $\mu_B=\pi/(2L)$ the first density
oscillation and the lowest baryon in a massless open box have the same
excitation energy $\pi/L$. A local chiral three-quark determinant,
integrated with a specified phase, maps one normalized state to the
other with squared matrix element $\pi/L$ and zero leakage. We prove
that these are the **only** first excited states for $gL\le15$.
An estimate on the interacting colour sector puts its first excitation
above $2\pi/L$ for $0<gL\le15$ and above $3\pi/L$ for $7\le gL\le12$. The determinant generates
one $\mathcal N=2$, $c=1$ algebra at every coupling. Its two ordered variations
produce the full grand-canonical time derivative on the low band,
and on all pure charge observables. A separate electric-energy
correlator has a nonzero derivative and zero response to these same
variations. This distinguishes the exact pairing from supersymmetry
of the full Hamiltonian.

## 1. What is being tested

A local odd operator could have a small commutator and very little
spectral weight on the desired pair. This happens at some of the
[finite-chain crossings](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/lattice/staggered-hadrons/susy-crossing.md).
Here the construction fixes the current before testing the transition.
The two tests are its matrix element in both directions and the
translation it generates on independent observables.

The underlying supersymmetric conformal theory is known.
[Delmastro, Gomis and Yu, Eqs. (4.45)–(4.47)](https://arxiv.org/pdf/2108.02202#page=30)
separate the gauge and coset stress tensors in the temporal
Hamiltonian. They explicitly identify one fundamental flavour at
three colours with the $U(1)_3$ supersymmetric minimal model and
point to the cubic invariant
[between (5.18) and (5.19)](https://arxiv.org/pdf/2108.02202#page=44).
[Delmastro and Gomis, footnote 5](https://arxiv.org/pdf/2211.09036#page=5)
discuss the coset chiral algebra at any gauge coupling. They return
to the protected cubic in [§2.3](https://arxiv.org/pdf/2211.09036#page=26).
For the $c=1$ algebra and the shift of the conformal weights under
spectral flow see [Huijse, Eqs. (3)–(9)](https://arxiv.org/pdf/1102.1700#page=5)
and [Eq. (27)](https://arxiv.org/pdf/1102.1700#page=14).
We work out the physical Hilbert space, current normalization, ordered
levels and independent translation checks for the open interval.
There is just one folded chiral algebra. The construction uses no
adjoint fermion.

## 2. Operators of the interval

Take the spatial continuum limit at fixed $L$ with zero exterior
flux, $\operatorname{tr} T^A T^B=\delta^{AB}/2$ and electric coefficient
$g^2a/2$ at lattice spacing $a$. Set the quark mass to zero.
Use the [fixed-box form, §§1–4](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/papers/fixed-box-continuum/paper.md)
and [its massless extension](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/papers/fixed-box-continuum/massless-charge-tower.md).
The signed orbitals are $s\in\mathbb Z+1/2$. Negative orbitals of all
three colours are filled in the free sea $|f\rangle$. Colons on
fermions subtract contractions in that sea. Write
$$
 \omega=\pi/L,\quad \lambda=(gL)^2/\pi^3,\qquad
 A_n=\sum_s :c_{s-n}^\dagger c_s: ,\quad
 a_n^A=\sum_s :c_{s-n}^\dagger T^A c_s: .
$$
Here $c_s$ is a column of three quark annihilators and $n$ is an
integer. The physical space has $a_0^A=0$, with quark number
$A_0=3B$. Use all integer baryon sectors. On the finite excitation
core the canonical anticommutators give
$$
 [A_m,A_n]=3m\delta_{m+n,0},\qquad [A_m,a_n^A]=0,
$$
$$
 [a_m^A,a_n^B]=if^{ABC}a_{m+n}^C+
      \tfrac m2\delta^{AB}\delta_{m+n,0}.
 \tag{1}
$$
Indeed, the trace over the $m$ modes crossing zero for $m>0$
gives the central term. In particular
$J_k^A=(a_k^A+a_{-k}^A)/2$ for $k>0$ has sea variance $k/8$.
The Hamiltonian with free sea energy and sea electric expectation
subtracted is
$$
 H/\omega=L_0^f+\lambda W,\quad
 L_0^f=\sum_s s:c_s^\dagger c_s: ,\quad
 W=\sum_{k>0,A}\frac{(J_k^A)^2-k/8}{k^2}.
 \tag{2}
$$
The sum denotes the limit of subtracted forms. The folded modes
encode the two ends of the interval. They introduce no independent
periodic gauge degree of freedom.

### The two stress tensors

Write $L_m^f=\sum_s(s-m/2):c_{s-m}^\dagger c_s:$.
The two commuting contributions are
$$
 L_m=\tfrac16\sum_n:A_{m-n}A_n: ,\qquad
 C_m=\tfrac14\sum_{n,A}:a_{m-n}^A a_n^A: ,\qquad
 L_m^f=L_m+C_m .
 \tag{3}
$$
Positive current modes are ordered to the right. To verify the
coefficient in $C_m$, use plane fermions with contraction
$\psi_i(z)\psi_j^\dagger(w)\sim\delta_{ij}/(z-w)$.
For instance $\psi_i^\dagger(z)=\sum_s c^\dagger_{s,i}z^{s-1/2}$.
A single contraction in the regular part of the product of two
quark-number currents gives
$2T_f=:\partial\psi^\dagger\psi-\psi^\dagger\partial\psi:$.
Call the fully fermion-normal-ordered quartic term $F$, so that
$:AA:=2T_f+F$. In the colour sum the single contractions instead
give $(4/3)2T_f$. The completeness relation
$$
 \sum_A T^A_{ij}T^A_{kl}
 =\tfrac12(\delta_{il}\delta_{jk}-\delta_{ij}\delta_{kl}/3)
$$
gives $-2F/3$ for the quartic term because the exchanged fermions
supply a minus sign. Thus $\sum_A:a^Aa^A:=4T_f-2:AA:/3$,
which proves (3). Equivalently these are the level-one $SU(3)$
and level-three quark-number Sugawara tensors.

The free stress tensor has central charge three and the single
oscillator stress tensor $L_m$ has central charge one by (1).
The colour stress tensor therefore has central charge two, with
$$
 [C_m,a_n^A]=-n a_{m+n}^A,\qquad
 [C_m,C_n]=(m-n)C_{m+n}+\tfrac16(m^3-m)\delta_{m+n,0}.
 \tag{4}
$$
For instance the first bracket follows from $L_m^f$ and
$[L_m,a_n^A]=0$. On a singlet the term with the colour zero
modes in $C_0$ vanishes. For a normalized vector in this space,
$$
 h=\langle C_0\rangle,\qquad
 \sum_{k>0,A}\|a_k^A\psi\|^2=2h .
 \tag{5}
$$
In expressions such as (5) the individual colour currents can take
a singlet outside the singlet space.

### Which charge modules occur

In the neutral sector split off the Fock oscillator of the $A_n$.
For each colour with fixed integer charge, the shifted sea and the
polynomials in its raising currents span by partition counting.
Indeed the ordered displacements of the occupied levels at fixed
charge give a partition, and the independent normalized oscillator
monomials attain this count at every grade. Rotate the three
oscillators at each frequency to their sum and two differences.
The singlet projection commutes with the sum oscillator. Denote by
$\mathcal K$ the neutral singlet subspace killed by all $A_k$, $k>0$.
Its free grade is $C_0$. Colour currents commute with the sum
oscillator, and their contracted squares preserve $\mathcal K$.

The shift $U_b$ of all occupied orbital labels by $b$ crosses
finitely many sea modes. It implements a unitary between the neutral
and baryon-$b$ singlet spaces. It leaves all $a_n^A$ and $A_{n\ne0}$
unchanged and
$$
 U_b^\dagger A_0 U_b=A_0+3b,\qquad
 U_b^\dagger L_0^f U_b=L_0^f+b A_0+3b^2/2 .
$$
The sea term per colour is the sum of the first $|b|$ positive
half-integers. This is the [massless charge shift](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/lattice/staggered-hadrons/light-chain.md).
Consequently the physical space and Hamiltonian are
$$
 \mathcal H=\left(\bigoplus_{b\in\mathbb Z}\mathcal F_b\right)
                 \otimes\mathcal K,\qquad
 H=\omega L_0+H_c,\qquad H_c=\omega(C_0+\lambda W),
 \tag{6}
$$
where $\mathcal F_b$ is a single oscillator Fock space with
$L_0=3b^2/2+\sum_{k>0} A_{-k}A_k/3$. Thus the colour multiplicity
space is the same at every $b$.

The equalities first hold on the product of the graded cores.
For clarity, the form bound below also gives closure directly.
On $\mathcal K$ the form of $W$ is continuous in the $C_0$ form
norm and satisfies $W\ge-\epsilon C_0-c_\epsilon$ for every
$\epsilon>0$. Each free grade is finite dimensional. The form sum is
closed, bounded below and has compact resolvent. Closing the product
form gives (6), and its heat trace is finite at any positive time
by comparison with a positive multiple of the free excitation form
minus a constant. These facts allow arbitrary fixed $gL$.

## 3. The normalized chiral determinant

On the plane take
$$
 D^+(z)=\psi_1^\dagger(z)\psi_2^\dagger(z)\psi_3^\dagger(z),
 \qquad D^-(z)=\psi_3(z)\psi_2(z)\psi_1(z).
$$
Use $D^\pm(z)=\sum_r D_r^\pm z^{-r-3/2}$, so
$(D_r^+)^\dagger=D_{-r}^-$ and $r\in\mathbb Z+1/2$.
The colour-current action on the three indices is the trace
of the generator and hence zero. There is only a single contraction
with each current. In particular all these modes commute with the
colour currents. Their action is the identity on the common colour
factor in (6), as can be seen explicitly from
$$
 z^{3/2}D^+(z)=
 \exp\left(\sum_{k>0}\frac{z^k}{k}A_{-k}\right)
 U_1 z^{A_0+3/2}
 \exp\left(-\sum_{k>0}\frac{z^{-k}}{k}A_k\right).
 \tag{7}
$$
The equality holds coefficient by coefficient on finite excitations
in the physical space. To fix its phase, choose $U_1|f\rangle$
to be the filled $s=1/2$ triple in the displayed order and iterate
the shift. On a shifted sea the leading term fills the next triple.
Commuting the lowering currents through the product fixes the first
exponential by (1). After removing it the vector is killed by the
lowering currents of each individual colour and is fixed by the
leading coefficient. All relative raising modes commute through
both sides. These modes and the common raising modes generate the
space at equal individual charges, as required by the two Cartan
constraints. The common raising commutators fix the last exponential.
This proves (7) before projection onto the singlets of that space.

Set
$$
 J_n=A_n/3,\qquad G_r^\pm=\sqrt{2/3}\,D_r^\pm .
$$
$J_0=B$ in this convention. The product of opposite determinants has
a third-order pole with coefficient one. After the pole is factored
out, the first two Taylor coefficients from (7) are $A$ and
$(:AA:+\partial A)/2$. The same-sign products are regular.
Writing $T$ for the tensor with modes $L_n$, we obtain
$$
 G^+(z)G^-(w)\sim
 \frac{2/3}{(z-w)^3}+\frac{2J(w)}{(z-w)^2}
       +\frac{2T(w)+\partial J(w)}{z-w}.
$$
Together with (1) and (3), the mode algebra is
$$
 \begin{aligned}
 [J_m,J_n]&=\tfrac m3\delta_{m+n,0},&
 [L_m,J_n]&=-nJ_{m+n},\\
 [L_m,G_r^\pm]&=(m/2-r)G_{m+r}^\pm,&
 [J_m,G_r^\pm]&=\pm G_{m+r}^\pm,\\
 \{G_r^+,G_s^-\}&=2L_{r+s}+(r-s)J_{r+s}
       +\tfrac13(r^2-1/4)\delta_{r+s,0},&
 \{G_r^\pm,G_s^\pm\}&=0 .
 \end{aligned}
 \tag{8}
$$
The $L_m$ obey the Virasoro bracket with $c=1$.
This is the $\mathcal N=2$ Neveu–Schwarz algebra on the folded interval. In
particular $[H,G_r^\pm]=-\omega r G_r^\pm$. Its half-integer
modes all change the energy of the untwisted box. They remain exact
operators at large coupling because they act on the first factor
of (6). For operator identities one can now take a common invariant
core of finite charge grades tensored with finite sums of eigenvectors
of $H_c$. The adjoint and norm identities in (8) extend each fixed
odd mode by closure on its natural domain.

## 4. A conserved charge at a specified chemical potential

Put $K_u=H-\omega u B$ and $u\in\mathbb Z+1/2$. This couples to
baryon number. The corresponding chemical potential per quark is
$\omega u/3$. With a canonical fermion field on the doubled interval,
$$
 \chi_a^\dagger(y)=\frac1{\sqrt{2L}}\sum_s c_{s,a}^\dagger e^{i\omega s y},
 \qquad D_{\rm phys}(y)=\chi_1^\dagger(y)\chi_2^\dagger(y)\chi_3^\dagger(y),
$$
the nilpotent charge is
$$
 \mathcal Q_u=\sqrt{2\pi/3}\int_0^{2L}
             e^{-i\omega u y}D_{\rm phys}(y)\,dy
       =\sqrt{\omega/2}\,G^+_{-u}.
 \tag{9}
$$
This formula defines the spatial distribution by its modes. Both
the determinant and the phase are antiperiodic, making the integrand
periodic. In real time generated by $K_u$, the integrand $j$ satisfies
$\partial_t j=\partial_y j$ in the distributional sense by (8).
Equivalently, on the original interval the two reflected parts
give the density and flux of one conserved current, with no net
flux at either endpoint. At $u=0$ the determinant is still chiral
but the formal integral has an endpoint term in finite-grade matrix elements. An unsmeared constant spatial test at this twist does not give a vector on the vacuum. Its half-integer Fourier coefficients decay only as the inverse grade, while the determinant weights grow quadratically.

Directly from (8),
$$
 [K_u,\mathcal Q_u]=0,\qquad
 \{\mathcal Q_u,\mathcal Q_u^\dagger\}
 =\omega\left(L_0-uB+\frac{u^2-1/4}{6}\right).
 \tag{10}
$$
These are block identities on the finite-dimensional energy
eigenspaces of $K_u$. In particular the closure of the charge
preserves the spectral decomposition.

The precise sense of the Ramond description is the spectral flow
$$
 L_n^{(\eta)}=L_n+\eta J_n+\eta^2\delta_{n0}/6,\quad
 J_n^{(\eta)}=J_n+\eta\delta_{n0}/3,\quad
 G_r^{\pm(\eta)}=G_{r\pm\eta}^\pm .
$$
Substitution verifies (8). With $\eta=-u$, the flowed supercurrents
have integer modes, and (10) is
$\omega(L_0^{(-u)}-1/24)$. The chemical potential realizes this
Ramond zero-mode algebra for the charge factor, on the original
space of states. It leaves the spatial boundary condition of the
quarks unchanged. In particular $J_0^{(-u)}=B-u/3$ differs from
the measured baryon number. Conjugation by $U_b$ in the sense
$U_b^\dagger(\cdot)U_b$ implements $\eta=3b$. Only those flows
preserve the integer charge lattice as a set. No half-unit shift of
the microscopic sea has been assumed.

### The transition and its strength

Set $u=1/2$, abbreviate $K=K_{1/2}$ and $\mathcal Q=\mathcal Q_{1/2}$.
Choose a normalized colour ground vector with eigenvalue $E_c$,
and let $\Omega$ be its neutral oscillator vacuum. The lowest
grand-canonical energy is $E_c$, since the charge excitation numbers
are
$$
 n+(3b^2-b)/2,\qquad n=0,1,2,\ldots .
$$
Only $n=b=0$ gives zero. The charge contribution one occurs exactly
for $(n,b)=(1,0),(0,1)$. Put
$$
 |M\rangle=A_{-1}\Omega/\sqrt3,\qquad |B_+\rangle=U_1\Omega .
$$
At zero chemical potential their excitation energies are $\omega$
and $3\omega/2$. At $\mu_B=\omega/2$ both have excitation $\omega$.
Equation (7) gives $D^+_{-1/2}\Omega=0$ and
$D^+_{-3/2}\Omega=|B_+\rangle$. Hence
$[A_{-1},D^+_{-1/2}]=3D^+_{-3/2}$ gives
$$
 \mathcal Q|M\rangle=-\sqrt\omega\,|B_+\rangle,\qquad
 \mathcal Q^\dagger|B_+\rangle=-\sqrt\omega\,|M\rangle .
 \tag{11}
$$
The second identity follows from the adjoint matrix element and
the norm bound in (10). Also $\mathcal Q|B_+\rangle=0$ and
$\mathcal Q^\dagger|M\rangle=0$. This fixes
both transition strengths with the same current. In the two-direction
test of the crossings study the pair fraction is one and both energy
defects are zero for $K$. With $H$ the mismatch in either direction
is $\omega/2$.

Equations (9)–(11) hold over every colour ground direction at every
coupling. To identify the **first** excitation of the full system
one needs a bound on the other factor. For comparison, the first
vacuum-to-baryon crossing occurs at $u=3/2$. There (9) sends
$\Omega$ to $\sqrt{\omega/3}\,|B_+\rangle$ and the constant
in (10) is $\omega/3$. These two ground states are paired.

### A signed trace

At $u=1/2$, all excited charge grades have boson–fermion cancellation
by (10). With parity relative to the neutral sea, $(-1)^F=(-1)^B$.
For any $\tau>0$ this gives
$$
 \operatorname{Tr}_{\mathcal H}(-1)^B e^{-\tau K}
 =\operatorname{Tr}_{\mathcal K} e^{-\tau H_c}.
 \tag{12}
$$
Indeed, for $q=e^{-\omega\tau}$ the ratio of the two sides equals
$\sum_b(-1)^b q^{(3b^2-b)/2}/\prod_{k\ge1}(1-q^k)=1$,
Euler's pentagonal identity. The trace on the right varies with
time. This test on the full spectrum recovers the colour
multiplicities, including their excitation energies.

## 5. Isolating the doublet without truncating the currents

**Theorem.** For $0\le gL\le15$ the ground state of $H_c$ is unique,
and its first excitation has gap $\Delta_c\ge2\omega$ with strict
inequality at positive coupling. On $7\le gL\le12$ the stronger
bound $\Delta_c>3\omega$ holds.
Consequently the neutral density line is the first excitation
of $H$, the $B=\pm1$ ground states are next, and (11) gives the
complete first excited space of $K$. On the spectral subspace of
$K-E_c$ strictly below $\Delta_c$,
$$
 \{\mathcal Q,\mathcal Q^\dagger\}=K-E_c.
 \tag{13}
$$

We prove a variational bound in the neutral multiplicity space
$\mathcal K$. Write $P_j$ for free colour grade $j$,
i.e. $C_0=j$, in the common oscillator vacuum, temporarily
allowing all global colour representations there. Grade zero is
the free sea. At grade one the nine neutral particle–hole states
are a singlet and an adjoint. Removing $A_{-1}|f\rangle$ leaves
one adjoint, so $\mathcal K$ has no singlet at grade one.

### Bounds for the whole electric form

For each $k,A$ put $a=a_k^A$, $N=\|a\psi\|^2$ on a normalized
finite-grade singlet. Equation (1) gives $\|a^\dagger\psi\|^2=N+k/2$.
The corresponding expectation in (2) is
$$
 \frac{N+\operatorname{Re}\langle a^\dagger\psi,a\psi\rangle}{2k^2}
 \ \ge\ -\frac{\sqrt{N(N+k/2)}-N}{2k^2}.
 \tag{14}
$$
For $t>0$ define
$$
 d_k=(\sqrt{1+tk^2}-\sqrt t\,k)^2,\qquad
 D(t)=\sum_{k\ge1}d_k/k.
$$
For any $v\ge0$ and $d>0$,
$$
 \frac{\sqrt{v(v+d)}-v}{2k^2}\le tv+\frac{d}{4k^2}d_k.
 \tag{15}
$$
To see this maximize the left side minus $tv$.
Writing $a_*=1+2tk^2$, the maximum is
$d(a_*-\sqrt{a_*^2-1})/(4k^2)$. In (14) take $d=k/2$.
After summing over eight colours, (5) gives
$\langle W\rangle\ge-2th-D(t)$.
For the upper bound apply the same inequality to the cross term
to get
$$
 \langle W\rangle\le\sum_{k,A}N_{kA}/k^2+2th+D(t).
$$
For either sign the tail above $k=M$ is therefore bounded in
absolute value by
$(2/(M+1)^2+2t)h+\sum_{k>M}d_k/k$.
The last sum is at most $1/(8tM^2)$ by rationalizing the square
root difference and integrating $k^{-3}$. Taking $t=1/M$ shows
form convergence. Each fixed finite set of currents has a relative
form bound, and the negative bound can be made arbitrarily small
relative to $C_0$. This suffices for (6) at every $\lambda\ge0$.

### A lower bound by free grade

Let $F(\lambda)$ be the infimum of $\langle C_0+\lambda W\rangle$
over normalized vectors in $\mathcal K$ perpendicular to the free sea
$f$. By the min–max principle $E_{c,1}/\omega\ge F(\lambda)$ for the
second eigenvalue counted with multiplicity. For the lower bound we
may first use finite-grade vectors. Put $\psi_j=P_j\psi$,
$p_j=\|\psi_j\|^2$ and
$$
 N_{k,j}=\sum_A\|a_k^A\psi_j\|^2,\qquad
 \sum_k N_{k,j}=2j p_j .
$$
Here $j\ge2$ by the absence of the grade-one singlet.
$N_{k,j}=0$ for $k\ge j$, since at equality the output would
have to be an adjoint at grade zero.

We use a different Young inequality at each grade. The only cross
term from $a_{-k}^A\psi_j$ in (14) is with $a_k^A\psi_{j+2k}$.
Summed over $A$, its absolute value before the prefactor is at most
$$
 \sqrt{(N_{k,j}+4k p_j)N_{k,j+2k}}
 \le \tfrac12\left[d_{k,j}(N_{k,j}+4k p_j)
                   +N_{k,j+2k}/d_{k,j}\right].
$$
The $4k$ comes from eight central terms $k/2$. For positive weights
$d_{k,j}$ define
$$
 D_j=\sum_{k\ge1}d_{k,j}/k,\qquad
 b_{k,j}=\frac{2-d_{k,j}-\iota_{k,j}}{4k^2},\qquad
 \iota_{k,j}=\begin{cases}
  1/d_{k,j-2k}, & j-2k\ge2,\\
  0, & j-2k<2 .
 \end{cases}
$$
In particular there is no incoming cost from the free sea.
Regroup the cross terms at their two grades. For any
$z_j\le b_{k,j}$ for $1\le k<j$ this gives
$$
 \langle W\rangle\ge
 \sum_{j\ge2}\left(\sum_{k<j} b_{k,j}N_{k,j}-D_jp_j\right),
 \qquad
 F(\lambda)\ge\inf_{j\ge2}\{j+\lambda(2j z_j-D_j)\}.
 \tag{16}
$$
The inequality with $F$ follows by form density and holds for
$\lambda\ge0$.

Here are two rational bounds, with the construction of the
weights given explicitly so that no eigenvalue calculation is needed.
$$
 F(5/2)\ge2.01,\qquad F(7.26)\ge-3.08 .
 \tag{17}
$$
For each pair $(\lambda,R)$ in (17), set $J=64$, $t=1/25$ and use
the stationary $d_k$ in (15) whenever $j+2k>J$.
For $j>J$ all outgoing and incoming weights that occur are
stationary. Since $d_k+1/d_k=2+4tk^2$, we may take $z_j=-t$.
The bound for this whole tail is
$(J+1)(1-2\lambda t)-\lambda D(t)>R$.

For $j=J,J-1,\ldots,2$ all $d_{k,j}$ have already been assigned.
Use superscript $+$ for an upper bound and round upwards to multiples
of $10^{-7}$, denoted by $[\ ]_+$. Take
$$
 D_j^+=\sum_{k=1}^J d_{k,j}^+/k+\frac{1}{8tJ^2},\qquad
 z_j=\left[\frac{(R-j)/\lambda+D_j^+}{2j}\right]_+ .
$$
For each $k<j$ compute $a=2-d_{k,j}^+-4k^2z_j$.
When $j-2k<2$ check $a\ge0$. Otherwise check $a>0$ and set
$d_{k,j-2k}=d_{k,j-2k}^+=[1/a]_+$. These tests ensure both
$b_{k,j}\ge z_j$ and $j+\lambda(2j z_j-D_j)\ge R$.
For stationary weights use $d_k=25/(\sqrt{25+k^2}+k)^2$, round
the root down to the same grid and the resulting quotient up.
The [rational verifier](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/color_bounds.py)
checks all these inequalities. No terms in $W$ have been discarded.

### An upper bound from eight current pairs

Put $X_l=\sum_A(a_l^A)^2$ for nonzero integer $l$ and
$w_k=X_{-k} f$ for $k>0$. These vectors are singlets in the common
oscillator vacuum, at distinct grades $2k$. We use the trial vector
$$
 v=f-\sum_{k=1}^8 x_k w_k,\qquad
 (1/x_k)_{k=1}^8=(9,18,40,75,135,225,360,540).
$$
The coefficients only specify a variational upper bound.
Write $v_k=\|w_k\|^2=4k(k+3)$ and
$n_{m,k}=\sum_A\|a_m^A w_k\|^2$. The needed entries are
$$
 n_{m,k}=\begin{cases}
 36m+24k(k-m),&0<m<k,\\
 4k(k+3)^2,&m=k,\\
 36(2k-m),&k<m<2k,\\
 0,&m\ge 2k ,
 \end{cases}
$$
$$
 W[w_k,f]=\frac{v_k}{4k^2},\qquad
 W[w_k,w_k]=\sum_{m=1}^{2k-1}\frac{n_{m,k}}{2m^2},\qquad
 W[w_k,w_i]=-6\frac{i^2+3\min(i,k-i)}{(k-i)^2}\quad(0<i<k).
 \tag{18}
$$

To derive the entries, commute the current through a pair using
(1) and $\sum_{B,C}f^{ABC}f^{DBC}=3\delta^{AD}$.
With $\mathrm i=\sqrt{-1}$,
$$
 [a_m^A,X_{-k}]=
 3a_{m-2k}^A+2\mathrm i\sum_{B,C}f^{ABC}a_{-k}^B a_{m-k}^C
       +m\delta_{mk}a_{-k}^A .
$$
Thus $a_k^A w_k=(k+3)a_{-k}^A f$ and for $m>k$ one gets
$3a_{m-2k}^A f$. This proves the norm and the last three cases for
$n_{m,k}$. For $m<k$ put $r=k-m$. Pair the displayed commutator
on $f$ with $a_m^A w_k$ and sum over $A$. The first term contributes
$36m$, since $a_{-m}^A$ commutes with $a_{m-2k}^A$ and
$a_{2k-m}^A w_k=3a_{-m}^A f$. In the second term commute
$a_{-m}^A$ past $a_{-k}^B$ on the ket. Before the factor two, the
reordered product gives $12r(k+3)$ and the commutator gives $-36r$,
using $a_k^B w_k$ and $a_{k+m}^C w_k$ respectively.
This gives the first case.

Only $X_{-(k-i)}/(4(k-i)^2)$ connects the two different grades.
Writing $l=k-i$ and $s_+=\max(s,0)$, we have
$$
 \langle w_k,X_{-l}w_i\rangle
 =\sum_A\langle a_{-k}^A f,\,
   ([a_k^A,X_{-l}]+X_{-l}a_k^A)w_i\rangle
 =36(i-l)_+-24i(i+3)+36(i-l)_+ .
$$
The first contribution uses $a_k^A w_i=3a_{l-i}^A f$ after
commuting two modes of the same colour. The second uses
$a_i^C w_i=(i+3)a_{-i}^C f$ and
$\sum_{A,B,C}(f^{ABC})^2=24$. In the last term
$X_l a_{-k}^A f=3a_{l-i}^A f$ follows directly from (1).
This yields (18). All entries are form pairings.

The normalized trial energy $q(\lambda)$ is affine.
The same rational verifier computes it from (18) and checks
$$
 E_c/\omega\le\min\{0,q(\lambda)\},\qquad
 q(5/2)<0,\qquad q(7.26)<-5.087 .
 \tag{19}
$$
Here zero is the sea trial. As an infimum of affine functions
$F$ is concave, with $F(0)=2$ since $w_1$ is a grade-two singlet.
On $0<\lambda\le5/2$ interpolate (17) from zero coupling to get
$F(\lambda)>2$. On $5/2\le\lambda\le7.26$, interpolate (17)
against the single line $2+q(\lambda)$ to get
$F(\lambda)>2+q(\lambda)$. Since $15^2/\pi^3<7.26$, the
min–max principle proves uniqueness of the colour ground state
and $\Delta_c>2\omega$ for $0<gL\le15$. At $g=0$ the colour
gap is exactly $2\omega$. In particular the entire second charge
grade of $K-E_c$ is free of colour excitations throughout the
positive-coupling range.

**More of the charge tower.** In units of $\omega$ the same verifier
gives the following additional inequalities. It uses
$3.14159<\pi<3.14160$ to enclose the corresponding couplings.
$$
 \begin{array}{c|rrrr}
 \lambda&1.58&4.65&2.064&2.065\\\hline
 F(\lambda)\ \text{at least}&2.75&0.15&2.56&2.56\\
 F(\lambda)-q(\lambda)\ \text{greater than}&3.016&3.022&3.237&3.238
 \end{array}
$$
Concavity of $F-q$ proves $\Delta_c>3\omega$ for $7\le gL\le12$,
and $\Delta_c>3.237\omega$ at $gL=8$. In particular the first two
levels in $B=1$ at zero chemical potential are then the simple
$3\omega/2$ and $5\omega/2$ lines above $E_c$. This identifies
the continuum targets of the
[finite-mesh measurement](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/folded-baryon.md).
The bound is relative to the box frequency, and the proof covers
a bounded interval of $gL$.

### A second transition with no additional coefficients

At $u=1/2$ and $0<gL\le15$, the entire second excitation of $K$
lies in the charge factor. Its neutral states and odd states are
$$
 X=A_{-2}\Omega/\sqrt6,\quad Y=A_{-1}^2\Omega/(3\sqrt2),
 \qquad B_-=U_{-1}\Omega,\quad
 B'_+=A_{-1}U_1\Omega/\sqrt3 .
$$
Each has unit norm. In this basis (7) and the commutator used in
(11) give
$$
 \mathcal Q B_-=\sqrt{\omega/2}(X+\sqrt3\,Y),\quad
 \mathcal Q X=-\sqrt{3\omega/2}\, B'_+,\quad
 \mathcal Q Y=\sqrt{\omega/2}\,B'_+ .
$$
For example the coefficient of $z^{1/2}$ in (7) acting on $B_-$ is
$(A_{-2}+A_{-1}^2)\Omega/2$. Thus the two orthogonal neutral
combinations have opposite charged partners. The linear density sees
$X$ and misses $Y$. Measuring both charged directions tests the
two-dimensional neutral space, with ratios $1:3$ and $3:1$ of squared
amplitudes fixed by the same odd current. At $g=0$ these identities
continue to hold in the charge subspace, which shares its energy
with a colour excitation.

## 6. Translation with two independent spectators

[DualSM's current hypothesis](https://github.com/arivero/dualsm/blob/c084cd667c4334e32b3e3c155f97aed751f79abc/papers/paper-3-emergent-susy-lattice/SUMMARY.md#which-theories-can-support-a-supercurrent)
uses the fact that a local fermionic singlet made of quarks and
gluons in a three-colour theory has odd baryon number. An unbroken
unitary charge conjugation reversing $B$ would force a **unique**
same-chirality supercharge to be neutral if it acted on that
one-dimensional charge space. Here $G^+$ and $G^-$ carry opposite
baryon numbers in the same chiral algebra. The particle–hole
involution $c_{s,a}\mapsto c^\dagger_{-s,a}$ preserves the sea and
sends the colour generators to $-(T^A)^{\mathsf T}$. It exchanges
these currents up to phase and sends $K_u$ to $K_{-u}$. At nonzero
$u$ it relates different Hamiltonians. Neither the uniqueness nor
the fixed-chemical-potential symmetry assumption of that exclusion
applies. In particular this example gives no four-dimensional
supercharge.

The [two-probe detector](https://github.com/arivero/dualsm/blob/c084cd667c4334e32b3e3c155f97aed751f79abc/papers/paper-3-emergent-susy-lattice/FERMION-WARD.md#two-ordered-insertions-and-a-second-spectator)
asks whether the same two ordered variations generate translations
on independent probes. The Hamiltonian version here uses the
grand-canonical Euclidean derivative. Write $[\ ,\ ]_{\rm gr}$
for the graded commutator. For a probe $Y$ the two ordered
actions, with the inner variation included, sum to
$$
 \begin{aligned}
 \mathcal R(Y)
 &= [\mathcal Q,[\mathcal Q^\dagger,Y]_{\rm gr}]_{\rm gr}
   +[\mathcal Q^\dagger,[\mathcal Q,Y]_{\rm gr}]_{\rm gr}\\
 &= [K-H_c,Y].
 \end{aligned}
 \tag{20}
$$
This identity follows by expanding the brackets. A product of two
unsubtracted insertions would include other terms. Put
$Y(\tau)=e^{\tau K}Y e^{-\tau K}$ and, for $\tau>0$, set
$$
 C_Y(\tau)=\langle Y^\dagger(\tau)Y(0)\rangle_{\rm conn},\qquad
 \mathcal T_Y(\tau)=
 \frac{\langle\mathcal R(Y^\dagger)(\tau)Y(0)\rangle_{\rm conn}}
      {\partial_\tau C_Y(\tau)} .
$$
Use the same $\Omega$ and (9) in every channel. For the physical
cosine density $R_1=(A_1+A_{-1})/2$ and the leading baryon mode,
$$
 C_{R_1}(\tau)=\tfrac34 e^{-\omega\tau},\qquad
 C_{D^+_{-3/2}}(\tau)=e^{-\omega\tau},\qquad
 \mathcal T_{R_1}=\mathcal T_{D^+_{-3/2}}=1 .
$$
These are direct positive checks on a bilinear and on an odd
operator. For either charge probe the individual state created
from the vacuum lies in the isolated band when $gL\le15$.

For an independent gauge-invariant spectator use the electric
form $W$, namely the spatially integrated electric energy with
coupling and units stripped off and the sea expectation removed.
Both odd variations vanish on $W$. Its translation response is
nevertheless nonzero for every $gL\le15$. To see this let $v_j$
be the normalized colour eigenvectors, $v_0$ the colour component
of $\Omega$, and $E_{c,0}=E_c$. Then
$$
 C_W(\tau)=\sum_{j>0} e^{-\tau(E_{c,j}-E_c)}
                  |W[v_j,v_0]|^2 .
$$
The form bounds in §5 imply convergence with any number of time
derivatives at $\tau>0$. Indeed $W[\cdot,v_0]$ is continuous in the
form norm, so its squared coefficients are summable with inverse
shifted energy weight. One can equivalently use finite spectral
cutoffs in the colour factor in (20) and then remove them at
separated times.

If every coefficient vanished, $W[\cdot,v_0]$ would be proportional
to the vector functional of $v_0$. Equation (6) would then make
$v_0$ a free grade eigenvector. The lower bound on the entire
subspace perpendicular to $|f\rangle$ gives $F(\lambda)>E_c/\omega$
throughout the stated range. Thus $v_0$ has nonzero free sea overlap and
would have to equal the free sea up to phase. This contradicts
$W[w_1,f]=4$ in (18). Consequently
$$
 \partial_\tau C_W(\tau)<0,\qquad \mathcal T_W(\tau)=0 .
$$
The failure on this spectator holds even at nonzero gauge coupling.
The low band alone has no inelastic electric response. On that band
(13) supplies the entire translation of projected observables.
On the full space the colour energy is missing from (20).

## 7. A boundary of the result at positive mass

The exact proof uses the massless separation of currents. A bulk
test of the same generator in the light-mass scaling theory is
possible without equating a lattice insertion with a conformal
vertex. Assume the
[one-flavour sine-Gordon limit](https://github.com/arivero/piongap/blob/d652ddf0146bf11c2996b83d4e0ddc726a2f8ccb/lattice/staggered-hadrons/light-chain.md#the-bulk-comparator-and-the-absolute-scale).
Let $X_L(z)X_L(w)\sim-\log(z-w)$, and likewise on the right.
Define $V_{p,q}=\exp[i(pX_L+qX_R)/\sqrt3]$ with conformal
normalization. In the bulk choose $G_L^+=\sqrt{2/3}\,V_{3,0}$.
The mass perturbation is proportional to $V_{1,1}+V_{-1,-1}$.
Its product with this current has the simple pole
$$
 G_L^+(z)V_{-1,-1}(w,\bar w)
 \sim\frac{\sqrt{2/3}}{z-w} V_{2,-1}(w,\bar w).
$$
The residue has weights $(2/3,1/6)$. First-order conservation
would require this term to be a derivative. A holomorphic primitive
would have left weight $-1/3$ and an antiholomorphic one right
weight $-5/6$. Unitarity excludes both. This tests deformations
of this local current analytic in the perturbation. Independently,
the lightest neutral particle has mass $2\sin(\pi/10)M_B<M_B$.
It has no odd state on its mass shell to complete an unbroken
supermultiplet with a translation anticommutator. A chemical
potential can bring the rest energies together, but the curvatures
of the relativistic dispersion relations still differ.

The familiar supersymmetric sine-Gordon coupling illustrates
precisely what changes this test. The doubled harmonic
$V_{2,2}+V_{-2,-2}$ has dimension $4/3$. In the product of $G_L^+$
with $V_{-2,-2}$ the double pole has coefficient
$\sqrt{2/3}\,V_{1,-2}$ and the simple pole is its holomorphic
derivative times three. This is the supersymmetric descendant
perturbation of [Warner, Eqs. (5.1)–(5.3)](https://arxiv.org/pdf/hep-th/9506064#page=13).
Its canonical squared frequency is $16\pi/3$, whereas the quark
mass gives $4\pi/3$. Locality also depends on the choice of fields
[Fendley and Intriligator, §4.1](https://arxiv.org/pdf/hep-th/9111014#page=8).
At the physical frequency the usual sine-Gordon simple-root charges
have spin $\pm5$ and change the unit-soliton charge by two, hence
preserve baryon parity
[LeClair and Nemeschansky, Eqs. (2.1)–(2.7)](https://arxiv.org/pdf/hep-th/9506198#page=3).
The massless open-box prediction (11) thus supplies a normalization
and state-selection control for a future massive calculation. It
does not identify a conserved massive meson–baryon charge.
