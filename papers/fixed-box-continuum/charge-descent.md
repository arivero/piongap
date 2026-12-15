---
title: "A local charge vertex and two ordered supercurrent contacts"
subtitle: "The open SU(3) interval, its cubic chiral ring and the limits of a translation test"
date: 15 December 2026
---

## What can be transferred

In one-flavour massless QCD on an interval there is a useful **difference**
of the two operations whose sum gives [the translation identity, Eq. (20)](charge-supercurrent.md).
On a local centre insertion $X$ the difference gives the doubled harmonic,
including its phase and a wall derivative. This produces a supersymmetric
direction in the space of Hamiltonians. A sequence of finite-range
charge deformations on the same Hilbert space converges in norm
resolvent at fixed length. The resulting supersymmetric pair has
a calculable common slope. A *uniform* real doubled harmonic
splits the original grand-canonical doublet already at first order.

In the translation-invariant charge theory, splitting the two factors in
$X^2$ measures a component of the massive supercurrent. We calculate the
coefficient in plane normalization and obtain a derivative of the charge
stress tensor. The derivative so obtained has a kernel which matters in
two dimensions. On a derivative that really implements translations we
can do the energy estimates exactly in the massless theory. The strict
estimate needed to start the iteration fails.

The comparison is with [Kai Xu, arXiv:2612.20720v1](https://arxiv.org/abs/2612.20720v1),
especially §§3–6, B, D.4 and E. We use the product rule, the separation
of the linear term at a *fixed* distance, the reflected norm and the
translation test. All operator calculations below are in $1+1$ dimensions
until the final discussion. [A companion calculation](../charged-supercurrents/neutron-current.md)
treats a four-dimensional current with quark and lepton terms.

**Status.** Sections 1–3 give interval identities and construct
the deformation. Section 4 distinguishes the
bulk conformal calculation from the hypotheses on its massive continuation.
Section 5 tests colour. Sections 6–7 give exact short- and long-distance
controls and a conditional iteration. Appendices A and B treat
the perturbative cancellation and the fixed-box limit. Appendix C
proves a strictly positive quadratic shift of the first pair for
every phase of the doubled harmonic.

## 1. One normalization for the two contacts

Use $\hbar=c_{\rm light}=1$, zero exterior flux and the continuum limit
at fixed $L$ of the [open chain](paper.md). Set $\omega=\pi/L$,
$\mu=\mu_B=\omega/2$, $K=H-\mu B$. Use the filled negative half-integer
sea and the modes
$$
 A_n=\sum_s:c^\dagger_{s-n}c_s:,\qquad
 a_n^A=\sum_s:c^\dagger_{s-n}T^A c_s:,\qquad
 J_n=A_n/3,\quad B=J_0 .
$$
Here $\operatorname{tr} T^A T^B=\delta^{AB}/2$. On singlets the
[charge factorization, Eqs. (1)–(7)](charge-supercurrent.md) is
$$
 \begin{aligned}
 {\cal H}&=\bigoplus_{b\in\mathbb Z}{\cal F}_b\otimes{\cal K},&
 H&=\omega L_0+H_c,\qquad H_c=\omega(C_0+\lambda_c W),\\
 L_m&=\tfrac16\sum_n:A_{m-n}A_n:,&
 C_m&=\tfrac14\sum_{n,A}:a^A_{m-n}a_n^A:,\\
 W&=\sum_{k>0,A}\frac{(a_k^A+a_{-k}^A)^2/4-k/8}{k^2},&
 \lambda_c&=(gL)^2/\pi^3 .
 \end{aligned}                                                    \tag{1}
$$
In brief, $[A_m,A_n]=3m\delta_{m+n,0}$ and the mixed bracket vanishes,
including its trace term. The colour completeness relation splits the
fermion tensor as $T_f=T+T_c^{\rm Sug}$ with modes $L_m+C_m$.
Rotating the three individual oscillators into the sum and two differences
isolates the sum oscillator. Shifting all occupied orbitals by $b$ changes
the sea energy by $3\omega b^2/2$ and preserves the colour currents.
This gives the same multiplicity space at each $b$. We use finite charge
grades for algebraic identities, with finite colour grades for current
calculations or colour eigenvectors for propagation. The subtracted
electric sum is a form.

In unit plane contractions put $D^+=\psi_1^\dagger\psi_2^\dagger
\psi_3^\dagger$, $D^-=\psi_3\psi_2\psi_1$, $G^\pm=\sqrt{2/3}\,D^\pm$
and $S^\pm=G^\pm/\sqrt2$. The letter $S$ here denotes the normalized
current. The charge is always
$$
 Q=\sqrt\omega\, S^+_{-1/2}
 =\sqrt{2\pi/3}\int_0^{2L} e^{-i\mu y}
       \chi_1^\dagger\chi_2^\dagger\chi_3^\dagger(y)\,dy,
 \qquad
 \chi_i^\dagger(y)=\frac{\sum_s c^\dagger_{s,i} e^{i\omega s y}}{\sqrt{2L}} .
                                                                    \tag{2}
$$
The determinant and phase are both antiperiodic. A constant test in
the original spin structure would have a seam. The adjoint uses
$S^-_{1/2}$. In the local plane formulas the corresponding action is
$\operatorname{Res} S$ and the canonical spatial integral is
$\int S_{\rm cyl}\,dy/(2\pi)$ with the indicated phase.

Only a single contraction is possible with a colour current. Its
coefficient is $\operatorname{tr} T^A=0$. In the opposite determinant
product the coefficients after removing the unit cubic pole are
$1,A,(:A^2:+\partial A)/2$. Equivalently, contract the charge
exponentials with $A=i\sqrt3\,\partial\phi_L$,
$\phi_L(z)\phi_L(0)\sim-\log z$. Thus
$$
 G^+(z)G^-(w)\sim \frac{2/3}{(z-w)^3}+
 \frac{2J(w)}{(z-w)^2}+\frac{2T(w)+\partial J(w)}{z-w},
 \qquad T=\tfrac16:A^2: .                                        \tag{3}
$$
The stress tensor has $c=1$. Neither the $c=2$ colour tensor nor the
electric energy occurs. The same-sign products have no poles.
Taking both contours gives
$$
 \{G_r^+,G_s^-\}=2L_{r+s}+(r-s)J_{r+s}
             +(r^2-1/4)\delta_{r+s,0}/3 .
$$
In particular $Q^2=0$, $[K,Q]=0$ and $\{Q,Q^\dagger\}=K-H_c$.

### The two orders separately

Let $\delta_D Y=[D,Y]_{\rm gr}$ and $\epsilon=(-1)^{|Y|}$. In the
order $\delta_Q\delta_{Q^\dagger}$ the four terms are
$$
 QQ^\dagger Y-\epsilon QYQ^\dagger+\epsilon Q^\dagger YQ-YQ^\dagger Q .
$$
Interchange $Q$ and $Q^\dagger$ for the other order. This includes the
action on the inner insertion. Adding cancels both middle terms and gives
$$
 \boxed{\{\delta_Q,\delta_{Q^\dagger}\}Y=[K-H_c,Y].}             \tag{4}
$$
For distributions smear first. In particular, with the dimensionless
Fourier fields $\mathcal G^\pm(\theta)=\sum_rG_r^\pm e^{-ir\theta}$,
and similarly $\mathcal L,\mathcal J$ with no zero-mode subtraction,
let $\Delta=\sum_{r\in\mathbb Z+1/2}e^{-ir(\theta-\varphi)}$ for
measure $d\theta/(2\pi)$. The local anticommutator is
$$
 2\mathcal L(\varphi)\Delta+
 2i\mathcal J(\varphi)\partial_\theta\Delta
 -i(\partial_\varphi\mathcal J(\varphi))\Delta
 +\tfrac13(-\partial_\theta^2-1/4)\Delta .                      \tag{5}
$$
This records the differentiated contacts as well as the simple pole.

Write $u=\mu/\omega=1/2$. The inner contacts on $A_n$ are
$[Q,A_n]=-3\sqrt{\omega/2}\,G^+_{n-u}$ and
$[Q^\dagger,A_n]=3\sqrt{\omega/2}\,G^-_{n+u}$. Hence, with
$c_u=(u^2-1/4)\delta_{n0}/3$,
$$
 \begin{aligned}
 \delta_Q\delta_{Q^\dagger} A_n
   &=\tfrac{3\omega}{2}\big[2L_n-(n+2u)J_n+c_u\big],\\
 \delta_{Q^\dagger}\delta_Q A_n
   &=-\tfrac{3\omega}{2}\big[2L_n+(n-2u)J_n+c_u\big].
 \end{aligned}                                                   \tag{6}
$$
The sum is $-\omega n A_n$. For $R_k=(A_k+A_{-k})/2$, $k>0$, insert
the varied $R_k$ at Euclidean time $\tau>0$ and an unvaried one at
zero. Over the neutral charge vacuum $\Omega$ the two answers are
$$
 -\frac{3\omega k(k+1)}8 e^{-k\omega\tau},\qquad
 -\frac{3\omega k(k-1)}8 e^{-k\omega\tau}.
$$
Here $L_k A_{-k}\Omega=kA_0\Omega=0$. The sum differentiates
$(3k/4)e^{-k\omega\tau}$. At $k=1$ the second order alone is zero.
At $k=2$ the two coefficients are in ratio $3:1$.

Both orders on the electric form $W$ vanish individually, already
before summing the modes. This also holds for a local electric square
defined by point splitting the Gauss-law flux, since every prefix of
colour density commutes with the determinant. For the integrated
probe the inelastic derivative is
$$
 -\sum_{E_j>E_c}(E_j-E_c)e^{-\tau(E_j-E_c)}
                     |W[v_j,v_0]|^2,                            \tag{7}
$$
where $H_cv_j=E_jv_j$ and $E_c$ is the ground energy. Form continuity
and heat damping justify the sum. At $g=0$ the stripped electric
probe has weights $(k+3)/(4k^3)$ at $2k\omega$, since
$\|\sum_A(a_{-k}^A)^2 f\|^2=4k(k+3)$ on the sea $f$.
The energy with its coupling restored vanishes at $g=0$.

Here is a useful strengthening at positive coupling. If the colour
ground state is simple, (7) is strictly negative at **any** $gL$.
Indeed, vanishing of every inelastic coefficient would make $v_0$
an eigenvector of $C_0$ by (1). At a single grade
$\langle W\rangle=\sum_{k,A}\|a_k^A v_0\|^2/(2k^2)\ge0$.
Yet $E_c<0$ by the trial $f-\varepsilon\sum_A(a_{-1}^A)^2 f$,
since the off-diagonal entry of $W$ is 4. With degeneracy the same
argument proves strict negativity **averaged** over the finite ground
space. If all those derivatives vanished, $C_0$ would preserve that
space and have an eigenvector there. The ground state is known to be
simple for $gL\le15$ by [the colour bounds, §5](charge-supercurrent.md).

### A doublet and the large-box check

The charge costs in units of $\omega$ are $n+(3b^2-b)/2$. Put
$|M\rangle=A_{-1}\Omega/\sqrt3$ and $|B_+\rangle=U_1\Omega$ with
$U_1$ the positive sea shift in determinant order. From
$D^+_{-1/2}\Omega=0$, $D^+_{-3/2}\Omega=U_1\Omega$ and the current
bracket,
$$
 Q|M\rangle=-\sqrt\omega\,|B_+\rangle,\qquad
 Q^\dagger|B_+\rangle=-\sqrt\omega\,|M\rangle .
$$
The complementary actions vanish. The two states cost $\omega$ and
$3\omega/2$ for $H$ and both cost $\omega$ for $K$. They exhaust
the first excited space of $K$ when $gL\le15$. The operator identity
(4) needs no such bound. At fixed $g$ the large-box limit exits that
range. The exact charge line gives an upper bound $\pi/L$ on the first
positive energy and tends to zero.

## 2. Which field can be $X$?

### A local insertion made with the electric centre

A single chiral primary of charge $1/3$ would change the quark number
by one and would leave the singlet Hilbert space. There is a neutral
bulk primary with two images. Write $\theta=\omega x$,
$h_x=2\sin\theta/\omega$ for $0<x<L$. On every integer baryon sector
define
$$
 \begin{aligned}
 V_p(x)&=h_x^{-p^2/3}e^{2ip\theta B}
 \exp\left(\frac{2ip}{3}\sum_{k>0}\frac{\sin k\theta}{k}A_{-k}\right)
 \exp\left(\frac{2ip}{3}\sum_{k>0}\frac{\sin k\theta}{k}A_k\right),\\
 X&=V_1,\qquad V_p^\dagger=V_{-p},\qquad p\in\mathbb Z .
 \end{aligned}                                                    \tag{8}
$$
This prescription fixes the phase, including the zero mode. It is
a point form. Its charge compression through oscillator grade $N$
is bounded by $C_{x,p}(1+N)^{p^2/3}$, by retaining frequencies at
most $N$ and writing the result as a scalar times a unitary displacement.
All these fields act as the identity on $\mathcal K$.

**Locality needs a check.** Formally the exponential is the Wick
version of $\exp(2\pi i p\int_0^x\rho/3)$ with $\rho$ the physical
quark density. An arbitrary prefix of density would be extended.
Here the angle is quantized. Before axial gauge fixing, choose a cut
after site $j$. For $z_3=e^{2\pi i/3}$ the Gauss constraint gives
$$
 z_3^{p\sum_{n\le j} n_n}=Z_j^p
 \quad\text{on physical states}.                                \tag{9}
$$
$Z_j$ is translation of the cut link by a central element, oriented
so its eigenvalue is $z_3$ on outgoing fundamental flux. To prove
(9), multiply the gauge transformations by that centre element on
every site of the prefix. All internal links cancel and the exterior
flux is zero. Equivalently, the representation crossing the cut has
triality equal to the number on the left modulo three. The central
translation commutes with gauge transformations. A subtraction from
the density only changes a known scalar phase.

Take a smooth step $f_{x,\epsilon}(u)$ equal to one for $u<x-\epsilon$
and zero for $u>x+\epsilon$, obtained by averaging sharp steps at
$x+\epsilon v$ with a smooth even probability density supported in
$(-1,1)$. Choose $\epsilon<\min(x,L-x)/2$. On the mesh, exponentiate
the sea-centred number with this weight. Split the weight into the
sharp step and its difference. By (9) the result is supported in
the cut neighbourhood, including one link. This realizes the
operator in the physical local algebra allowing electric observables.
It uses more than point polynomials in the quark fields.

At fixed smoothing the continuum exponential is
$$
 U_{p,\epsilon}(x)=\exp\left(\frac{2\pi i p}{3}\rho(f_{x,\epsilon})\right),
 \quad
 \rho(f_{x,\epsilon})=\frac{x}{L}A_0+
   \frac1\pi\sum_{k>0}\frac{\sin k\theta}{k}d_k(A_k+A_{-k}) ,
$$
where $d_k$ is the cosine transform of the averaging density at
$k\omega\epsilon$. For the mesh limit sample on the sine coordinates
$nL/(N_{\rm sites}+1)$. Each fixed cosine is the signed shift on
fixed excitations for fine enough meshes. Its pair creation block
has Hilbert–Schmidt norm $O(\sqrt{1+k})$, since only $O(k)$ occupied
labels can cross the Fermi level, with the trivial rank bound for
$k$ comparable to the cutoff. The one-body norm is at most one.
The rapidly decreasing coefficients therefore give convergence of
the generators on the finite excitation core, also after normal
ordering. The limiting smeared oscillator is essentially self-adjoint
there by the finite-particle analytic vector estimate. Extending
mesh operators to the common space gives strong resolvent convergence
and hence strong convergence of the unitaries at fixed $\epsilon$.

Multiply $U_{p,\epsilon}$ by
$$
 Z_{p,\epsilon}(x)=h_x^{-p^2/3}
  \exp\left(\frac{2p^2}{3}\sum_{k>0}\frac{\sin^2 k\theta}{k}d_k^2\right).
$$
The scalar removes exactly the displacement contraction. Taking
$\epsilon\downarrow0$ on finite grades gives (8). This order of limits
keeps the support shrinking. In particular $p=2$ and $p=-1$ share the
same sharp link action but their local smoothing factors and Wick
powers differ. Cubing the bare link would lose that information.
The free charge dynamics transports the two ends of the folded
expression at unit speed. A spacelike separated physical singlet
sees either no phase or a common centre action. This also follows
from the two transported steps and (9). The colour factor stays
unchanged under evolution of (8).

### Bulk charges and the two ends

In plane coordinates $z=\tau+ix$, $\bar z=\tau-ix$, use
$$
 V_{p,q}=:\!\exp[i(p\phi_L+q\phi_R)/\sqrt3]\!:,\quad
 (h,\bar h)=(p^2,q^2)/6,\quad (J_L,J_R)=(p,q)/3 .
$$
The right boson includes a minus sign relative to the reflected
folded boson. Thus $B=(p-q)/3$, $V_p=V_{p,p}$ in the bulk and the
axial quark number is $p+q$ in this convention. The generators
$(1,1),(3,0)$ span the local spin lattice $p,q\in\mathbb Z$,
$p-q\in3\mathbb Z$. Their bilinear form $(pp'-qq')/3$ has integral
Gram matrix with determinant $-1$ and the spin parity is $(-1)^B$.
This agrees with [Huijse, §§3.1–3.4](https://arxiv.org/pdf/1102.1700#page=5)
under $m=B$, $n=(p+q)/2$, and the
[one-flavour branching of Delmastro, Gomis and Yu](https://arxiv.org/pdf/2108.02202#page=44).
We only need the displayed subalgebra, generated explicitly here.

For $X$ both R charges are $1/3$, both weights are $1/6$, and the
plane two-point coefficient in $\langle X^\dagger(z)X(0)\rangle
=|z|^{-2/3}$ is one. The compact angle $\varphi=(\phi_L+\phi_R)/\sqrt3$
has Dirichlet values $0,2\pi b$ in the phase of (8), as seen from
the zero mode and sines. In particular $h_x^{1/3}X\to1$ at either
wall on finite grades. Its one-point function $h_x^{-1/3}$ is a
wall effect. It vanishes when both walls recede and supplies no
bulk simple root. A kink of the doubled cosine between adjacent
minima changes $\varphi$ by $\pi$ and carries $|B|=1/2$. Such a
single kink requires different asymptotic conditions.

Let $d_L^\pm,d_R^\pm$ denote local residue actions of $S_{L,R}^\pm$,
with left and right odd fields anticommuting. The right $+$ current
is the reflected **annihilation** determinant. In the interior at
$\tau=0$, $f_\pm=e^{\pm i\mu x}$ and
$$
 \delta_Q=f_-d_L^+ + f_+d_R^-,\qquad
 \delta_{Q^\dagger}=f_+d_L^-+f_-d_R^+                             \tag{10}
$$
on fields with at most simple poles. For higher poles take the
residue of the product with the analytic test. At one end the
determinants glue directly and at the other with the NS sign,
compensated by the phases in (2). There is **one** conserved complex
charge on the strip. The bulk differential $q=d_L^++d_R^+$ kills
$X$. The folded charge in (10) does not. In particular the bulk
chiral quotient is not a second Ramond ground state of this box.

### Matching the actual quark sources

Let $O=\sum_i\chi_i^\dagger(x)\chi_i(-x)$ and $P=O^2$ with distinct
colours taken before any projection. Define
$\mathcal Y=h_x^{-2/3}\sum_i E_x(A/3-A_i)$ using the ordered
oscillator exponential $E_x$ of [Complementary colour minors, §2](complementary-minors.md).
The single-colour wall contraction is $1/(2\pi i h_x)$. Complementing
a pair of colours gives, also after the common sea shift,
$$
 O=-\frac{i}{2\pi} X\mathcal Y^\dagger,\qquad
 P=-\frac{1}{2\pi^2}V_2\mathcal Y.                               \tag{11}
$$
$\mathcal Y$ has nontrivial colour matrix elements. It has weights
$(1/3,1/3)$ in the free ultraviolet theory. The staggered mass couples
to $-(O+O^\dagger)$, with the bond subtraction in §6 of that paper.
Its axial charges are $\pm2$. The distinct-colour quartic has axial
charges $\pm4$. In the massless bulk the rotation $X\mapsto-X$ forbids
the first harmonic while permitting the second. The walls break this
test if applied without a boundary prescription.

Put
$$
 u_L=d_L^-X,\qquad u_R=d_R^-X,\qquad F=d_L^-d_R^-X .
$$
The two fermions have labels $(-2,1),(1,-2)$ and absolute vertex
coefficient $1/\sqrt3$. With the cocycles fixed by (2), (8),
$$
 F=\tfrac i3 V_{-2},\quad F^\dagger=-\tfrac i3 V_2,\qquad
 d_L^+d_R^+O^\dagger=\tfrac{\pi}{3}P .                          \tag{12}
$$
Indeed, the ordered right and left determinant contractions give
$\pi P$ before the factor $1/3$ from the two $S$'s
[as in Eq. (17)](complementary-minors.md). Reversing the odd order
negates the answer. Since $d_L^+d_R^+X^\dagger=-F^\dagger$, (11)
gives the phase above. The next calculation fixes it independently.
The two quark sources can match charge harmonics after projection
onto a colour vacuum with a nonzero amplitude. A neutral source
of axial charge four is an independent coupling. Even in the pure
charge CFT the mass harmonic fails the current test. The simple
pole $S_L^+ V_{-1}\sim V_{2,-1}/(\sqrt3\,z)$ up to phase has weights
$(2/3,1/6)$, too small for either derivative primitive in a unitary
theory. This excludes an analytic local conservation repair at first
order in that bulk perturbation.

## 3. The second local identity and a deformation of the strip

### The difference of orders

There is more information in the two ordered products than in (4).
At a fixed interior point of the massless interval,
$$
 \begin{aligned}
 \delta_{Q^\dagger}\delta_Q X
   &= e^{2i\mu x} F+(\bar\partial+\mu/3)X,\\
 \delta_Q\delta_{Q^\dagger} X
   &=-e^{2i\mu x} F+(\partial-\mu/3)X .
 \end{aligned}                                                    \tag{13}
$$
In the first line the inner field is $f_+u_R$. On its right pole
$S_R^+ u_R$ has double coefficient $X/3$ and simple coefficient
$\bar\partial X$, by the chiral primary algebra. The analytic test
$e^{\mu\bar z}$ supplies $+\mu X/3$. The left pole gives $F$.
In the second line the derivative of $e^{-\mu z}$ has opposite sign,
as does the mixed contraction. These cylinder residues use the local
coordinates $z,\bar z$. No derivatives of a test are taken on a
simple pole. Their sum gives exactly $\partial_\tau X$.

Define $\mathcal D=\delta_{Q^\dagger}\delta_Q-
\delta_Q\delta_{Q^\dagger}$. Then
$$
 \boxed{\mathcal D X=\frac{2i}{3}e^{2i\mu x}V_{-2}
                        +(i\partial_x+2\mu/3)X.}               \tag{14}
$$
The mixed pole has a unique charge vertex by its charges and weights.
Taking a charge-vacuum matrix element of (14) with the first
coefficient undetermined fixes it to $2i/3$, using
$X_{00}=h_x^{-1/3}$ and $(V_{-2})_{00}=h_x^{-4/3}$.
This checks the sign and the differentiated contact at once.
Equation (14) holds on arbitrary colour matrix elements. It makes
no inference from the spectrum of a perturbed theory.

### The phase forced by the walls

For a Hermitian spatial form $U$, vary $Q$ by $[Q,U]$ and $Q^\dagger$
by $-[Q^\dagger,U]$. Nilpotence holds to first order and the variation
of the anticommutator is $\mathcal D U$. Let $[\cdot]_0$ subtract
the charge vacuum expectation times the identity. Choose a complex
parameter $\eta$ with dimension $(\mathrm{length})^{-2/3}$ and put
$$
 U=-\tfrac12\int_0^L
       \big(\eta e^{-2i\mu x/3}X+\text{h.c.}\big)\,dx .
$$
The derivative and the last contact of (14) now combine into
$i\partial_x(e^{-2i\mu x/3}X)$. After vacuum subtraction its
boundary term vanishes, since $[X]_0=O(h_x^{2/3})$ on finite grades.
Before subtraction the separate terms are divergent. In particular
one must retain the wall contribution when doing the integration.
With $\lambda=i\eta/3$ the answer is
$$
 \begin{aligned}
 Q_1=[Q,U]&=-\tfrac12\int_0^L
 \left(\eta e^{i\mu x/3} u_R+
       \bar\eta e^{-i\mu x/3}d_L^+X^\dagger\right)\,dx,\\
 \mathcal D U&=-\int_0^L
       \big(\lambda e^{4i\mu x/3}[V_{-2}]_0+\text{h.c.}\big)\,dx .
 \end{aligned}                                                   \tag{15}
$$
The second integrand is $O(h_x^{-1/3})$ at either end. Conversely,
in this ansatz eliminating the first harmonic requires the weight
$w$ of $X$ to satisfy $i w'=2\mu w/3$. The phase of the doubled
harmonic is fixed up to a constant. It becomes locally constant
as the walls recede. The phase at the observation point can be
absorbed in the bulk value of $\lambda$.

**An exact regulated Hamiltonian.** Replace $X$ in $U$ by
$Z_{1,\epsilon}U_{1,\epsilon}$ of §2 and restrict the integral to
$2\epsilon<x<L-2\epsilon$. Call the bounded even result $U_\epsilon$.
For real $a$ define
$$
 Q_{\epsilon,a}=e^{-a U_\epsilon}Qe^{a U_\epsilon},\qquad
 K_{\epsilon,a}=H_c+\{Q_{\epsilon,a},Q_{\epsilon,a}^\dagger\}.
                                                                    \tag{16}
$$
Here $a$ counts the deformation, independently of any mesh spacing.
This is a closed nilpotent charge on the transformed domain. Its
adjoint has the reverse conjugation. For clarity, a closed densely
defined differential $d$ with range in its kernel has block form
$D:(\ker d)^\perp\to\overline{\operatorname{ran}d}$ and zero on
$\ker d$. Its Laplacian is $D^\dagger D\oplus DD^\dagger\oplus0$
on the two blocks and the harmonic space. This defines (16)
self-adjointly and proves conservation on the charge factor.
The same $H_c$ commutes with it. The physical $H_{\epsilon,a}$ adds
back $\mu B$. The construction preserves the folded pair exactly
at fixed regulator. It changes the operators implementing the pair.

It is spatially local up to a range $O(\epsilon)$. Indeed the equal-time
number steps commute, including their central terms. Moving a
determinant at physical $y$ through one step multiplies it by
$\exp(\pm2\pi i f_{x,\epsilon}(y))$, which differs from one only
for $|x-y|<\epsilon$. Thus the conjugated density involves only
nearby steps. Its anticommutator with the conjugate density at a
distant point vanishes. This calculation can be smeared on the smooth
charge domain. At fixed $\epsilon$ the smooth Weyl displacements
preserve every free energy graph domain, by commuting the oscillator
energy through them. Their bounded integrals and exponentials do so
as well. The bracket there has the indicated support. This regulator
uses the continuum current algebra and the local electric operation
(9). No exact finite-spacing supercharge is assumed.

Differentiating (16) at zero and taking $\epsilon\downarrow0$ between
fixed grades gives (15). The two outer charges preserve the grade of
$K-H_c$, so one takes the limit on $U_\epsilon$ itself. Its finite
grade coefficients are bounded by $C h_x^{-1/3}$. Appendix A gives
a cancellation in second-order spectral perturbation theory.

**Fixed-box theorem.** For every finite $L$, $a$ and $\eta$, the
Hamiltonians (16) converge in norm resolvent as the range shrinks
to zero. This convergence also holds on adding back $\mu B$.
The charge part of the limiting $K$ is the Laplacian of a closed nilpotent
charge. It has compact resolvent and a one-dimensional kernel. Its
first positive energy is at least
$$
 c\,\omega\exp[-C(\xi+\xi^2)],\qquad \xi=|a\eta|\omega^{-2/3},
$$
with positive numerical constants for a fixed choice of smoothing
profile. The limit is independent of that profile. The proof in
Appendix B uses the integer centre phase a second time, in a heat
kernel estimate across **different** baryon sectors. The colour
Hamiltonian stays unchanged.

This realizes a deformation by shrinking spatially local interactions
with the required folded supersymmetry. Appendix B.7 gives the
equal-time locality statement for the limiting odd insertions.
For real $\lambda$ the first charge doublet has common slope
$(4\pi/3)\omega^{1/3}\lambda$ with respect to $a$ at zero, even
**after** smoothing removal (Appendix B.6). The quadratic coefficient
is given by the convergent difference (56) and is positive even
when the linear shift vanishes. This does not identify
a Lorentz invariant bulk limit or imply a bound uniform in $L$.

### A uniform perturbation gives a different answer

There is a direct falsification test with unchanged walls. Use the
dimensionful factor
$$
 I=\frac{(\omega/2)^{4/3}}{\omega}\int_0^\pi\sin^{2/3}\theta\,d\theta .
$$
The diagonal matrix elements of $\int[V_2]_0\,dx$ in units of $I$
are
$$
 \begin{array}{c|rrrr}
   &M&B_+&N_2=A_{-2}\Omega/\sqrt6&N_{11}=A_{-1}^2\Omega/\sqrt{18}\\ \hline
   \text{uniform}&-16/3&-3&-4&-16/9 .
 \end{array}                                                     \tag{17}
$$
For $M$ and $B_+$ the integrands after extracting $h_x^{-4/3}$
are $-16\sin^2\theta/3$ and $e^{4i\theta}-1$. The last two are
$-8\sin^2(2\theta)/3$ and $-32\sin^2\theta/3+128\sin^4\theta/9$.
Use $\int\sin^{8/3}/\int\sin^{2/3}=5/8$ on the same interval.
For $-\lambda(V_{-2}+V_2)$, real $\lambda$, the relative first
shift $E_{B_+}-E_M$ is $-14\lambda I/3$. A differentiable conserved
continuation of $Q$ requires the perturbation compressed to each
degenerate eigenspace to commute with the original $Q$ there. This
follows by compressing the first-order commutator with $K$.

Even retuning $\mu$ cannot repair the real uniform perturbation
on the second charge grade. The real part is diagonal in the last
two columns by oscillator parity, while
$Q U_{-1}\Omega=\sqrt{\omega/2}(N_2+\sqrt3\,N_{11})$.
A scalar chemical shift of the source cannot make this combination
an eigenvector. The argument permits additional boundary or bulk
terms to change the answer and tests the displayed real direction.
For (15) the whole compressed perturbation commutes with $Q$ by
nilpotence and the differentiated algebra. In particular the
doublet shifts agree for either phase of $\lambda$.

## 4. Separating a cubic chiral-ring relation in the bulk

Use the translation-invariant charge theory with the spin lattice of
§2. Here the two chiralities have independent local currents. For the
minimal model and its massive deformation see
[Cecotti and Vafa, §8.1](https://www.ictp-saifr.org/wp-content/uploads/2014/05/Vafa.pdf#page=54),
[Warner, Eqs. (5.1)–(5.3)](https://arxiv.org/pdf/hep-th/9506064#page=13)
and [Fendley and Intriligator, §4.1](https://arxiv.org/pdf/hep-th/9111014#page=8).
The potential $W_t=X^3/3-tX$ specifies a Jacobi relation $X^2=t$.
It does not specify the metric on $X$. We fix $X$ by the unit
two-point coefficient of §2 and determine the corresponding $t$.

### A finite identity coefficient

Use area measure $d\tau\,dx$ and action
$$
 \mathcal I=\mathcal I_0-\int(\eta F+\bar\eta F^\dagger)\,d^2z
         =\mathcal I_0-\int(\lambda V_{-2}+\bar\lambda V_2)\,d^2z,
 \qquad \lambda=i\eta/3 .                                        \tag{18}
$$
This is the top component of the linear perturbation of the chiral
superfield, with the phase and normalization fixed in (12).
For a canonically normalized real boson its squared frequency is
$16\pi/3$. The quark mass corresponds to $4\pi/3$ after colour
matching. At zero deformation
$X(r)X(0)\sim |r|^{2/3}V_2(0)$ and the scalar finite part vanishes.
The root is double, $2\langle X\rangle=0$ in the bulk.

The first identity coefficient is calculable without a mass formula.
Charge neutrality picks one $V_{-2}$ from (18), giving
$$
 \lambda |r|^{2/3}\int_{\mathbb C}
       \frac{d^2w}{|w|^{4/3}|w-r|^{4/3}}
 =\mathcal C\lambda,\qquad
 \mathcal C=\pi\left(\frac{\Gamma(1/3)}{\Gamma(2/3)}\right)^3
         =24.325884792188\ldots .                              \tag{19}
$$
Both collisions and the tail are integrable. Cutting the integral
off at a fixed physical radius changes it by $O(|r|^{2/3})$.
To evaluate it scale to $r=1$, represent each inverse power by
$\int_0^\infty a^{-1/3}e^{-a|w|^2}da/\Gamma(2/3)$ and integrate
the Gaussian. At fixed ratio $u=a/(a+b)$ the scale integral gives
$\Gamma(1/3)[u(1-u)]^{-1/3}$. The remaining integral is
$\mathrm B(1/3,1/3)$ with the other factors included.

The calculation of (19) is conformal perturbation theory. For the
following massive interpretation assume local supersymmetric Ward
identities in a pure vacuum, a Wilson expansion about this fixed
point with coefficients expandable in the couplings at short distance,
and the collision prescription with no added finite identity term.
At order $j$ the coefficient of a field of UV dimension $d$ scales
as $|r|^{d+(2j-2)/3}$ up to logarithms. For $j=0$ the charge-two
vertex is the leading field. At $j=1$ the only surviving term is
(19), and all higher orders have positive powers. With these premises
the local finite part really is $\mathcal C\lambda\,{\bf1}$.
Position independence of chiral correlators then follows by moving
$q$ off a derivative at separated points. Clustering in a selected
vacuum gives
$$
 t=\mathcal C\lambda,\qquad v=\langle X\rangle,\qquad v^2=t .
                                                                    \tag{20}
$$
This is the conversion in the coordinate fixed by (8). It does not
fix the matching of a bare four-fermion coupling to $\lambda$.
A mixture of the two vacua need not have $v^2=t$.

### Which supercurrent component occurs?

Use $\{d_L^+,d_L^-\}=\partial$,
$\{d_R^+,d_R^-\}=\bar\partial$ on local fields, with vanishing
mixed actions of central charges in the vacuum sector. Define
$$
 q=d_L^++d_R^+,\qquad a_z=u_L,\quad a_{\bar z}=u_R .
$$
At the conformal point and under the stated continuation of the
multiplet, the local identities are
$$
 qX=0,\qquad q a_\mu=\partial_\mu X,\qquad
 \partial a_{\bar z}-\bar\partial a_z=qF.                         \tag{21}
$$
The last sign follows by commuting $q$ through $d_L^-d_R^-$.
There is no use of a four-dimensional rotation argument.

The leading singular product is
$$
 S_L^+(z) F(w)\sim
        \frac{u_R(w)}{3(z-w)^2}+\frac{\partial u_R(w)}{z-w}.
$$
With $\bar\partial(1/z)=\pi\delta^{(2)}(z)$, the double pole
subtracts one third of the simple-pole answer. Writing the two
conservation laws as $\bar\partial S_L^+=\partial I_L^+$,
$\partial S_R^+=\bar\partial I_R^+$ gives
$$
 I_L^+=c_* \eta u_R,\qquad I_R^+=-c_*\eta u_L,\qquad c_*=2\pi/3 .
                                                                    \tag{22}
$$
The right sign uses the odd order in $F$. These are the **other
components** of the supercurrents. The scalar primary's descendants
are different from the spin-$3/2$ densities $S_{L,R}^+$.
At zero coupling (22) cannot be inverted. The result is first order,
with no further analytic bulk anomaly of the required weights in the
pure vertex theory. At order $j=2,3$ the candidate weights for
$\bar\partial S_L^+$ after removing couplings are $(5/6,1/3)$,
$(1/2,0)$, absent for integral labels and integer descendant levels.
Larger $j$ gives negative right weight. This argument assumes the
radius and operator content stay fixed.

There is a useful time-slice check of the coefficient. At first order
the canonical equal-time commutator with $-\eta\int F$ changes
$\bar\partial S_{L,\mathrm{can}}^+$ by
$\pi\eta(\partial+i\partial_x/3)u_R$. The second term comes from
smearing the double pole, with test derivative $-i\,d/dx$ before
integration by parts. Since $i\partial_x=\bar\partial-\partial$,
the covariant insertion is
$S_L^+=S_{L,\mathrm{can}}^+-(\pi\eta/3)u_R$ to this order.
The time density $(S_L^+-I_L^+)/(2\pi)$ therefore changes by
$-\eta u_R/2$, exactly the left contribution in the bulk limit
of (15).

The stress and R-current Ward identities in the same convention are
$$
 \bar\partial T=\partial\Theta,\qquad
 \Theta=\tfrac{\pi}{3}(\eta F+\bar\eta F^\dagger),\qquad
 \bar\partial J=-c_*(\eta F-\bar\eta F^\dagger).                  \tag{23}
$$
These follow to first order from $h_F=2/3$ and $J_L(F)=-2/3$.
A constant in $\Theta$ is immaterial. In particular
$\bar\partial(T-\partial J/2)=c_*\eta\,\partial F$.
This agrees with $d_L^- S_L^+=T-\partial J/2$ in (3).
Below we use (22)–(23) as massive identities only conditional on
the local continuation, including the choice of improvements.

### A fixed separation and an explicit curl

Fix spacelike $x_{1,2}=x\pm rw/2$, $w$ a spatial unit vector. Set
$\sigma=X-v$, $\Phi_r=X_1X_2$,
$$
 U_\mu(r)=a_{1,\mu}X_2+X_1a_{2,\mu},\qquad
 W_\mu(r)=a_{1,\mu}\sigma_2+\sigma_1a_{2,\mu}.
$$
Here $W_\mu$ is a bilocal fluctuation, distinct from the electric
form. Then $qU_\mu=\partial_\mu\Phi_r$ with the centre derivative.
At transfer $k$ the linear part is $L_r(k)a_\mu$,
$L_r(k)=2v\cos(rk\cdot w/2)$. In the $\bar z$ component the coefficient
on $I_L^+$ at a fixed reference separation $\rho$ is
$$
 \boxed{\frac{2v}{c_*\eta}\cos(\rho k\cdot w/2)
          =\frac{i v}{\pi\lambda}\cos(\rho k\cdot w/2).}          \tag{24}
$$
For $I_R^+$ in the $z$ component the sign reverses. There is no
fermionic term in the even product before taking its first
descendant. Equation (24) measures a single insertion in the
separated descendant. It is not a short-distance pole of two bosons.

Here are the operators that take (24) to a stress identity. Write
$b_{z\bar z}=F$ and extend antisymmetrically, and let
$\xi_i=\pm rw/2$ be the displacements per $d\log r$. Contract a
one-form with $\xi_i$ by a subscript. For a pair of even fields
$Z_i$ equal to $X_i$ or $\sigma_i$ define
$$
 N[Z]=\sum_{i\ne j}a_{i,\xi_i} Z_j,\qquad
 M_\mu[Z]=\sum_{i\ne j}
       \big(b_{i,\xi_i\mu}Z_j+a_{i,\xi_i}a_{j,\mu}\big).
$$
Differentiating $U$ gives $\partial_\mu N[X]+qM_\mu[X]$ per
$d\log r$. For $W_\mu$ replace $X$ by $\sigma$. In the last product
the variation of the second odd field cancels the centre derivative
of $Z_j$. Reversing the odd order would spoil the cancellation.
This is the two-site calculation of
[Xu, Appendix B.2](https://arxiv.org/pdf/2612.20720v1#page=15)
with an explicit $b$.

In the charge CFT $U$ is $d^-_{L,R}\Phi_r$, so its collision
finite part vanishes. The apparent leading odd poles cancel between
the two sites. In the massive continuation assume that the finite
part commutes with the conserved actions, with energy-weighted
remainders for these words. Equation (20) then gives the same
zero. Equivalently retain a lower cutoff and keep $U_\mu$ there
until this limit is established. For $R\ge\rho$ let
$$
 \mathcal M_\mu=\operatorname{FP}\int_0^\rho M_\mu[X]\frac{dr}{r}
                  +\int_\rho^R M_\mu[\sigma]\frac{dr}{r},
$$
and similarly $\mathcal N$. Integrating the two displacements and
subtracting $W_\mu(\rho)$ gives
$$
 L_\rho a_\mu=\partial_\mu\mathcal N+q\mathcal M_\mu-W_\mu(R).    \tag{25}
$$
The coefficient stays invertible for small transfer at fixed
$\rho$ and $v\ne0$, independently of $R$. At $v=0$ this equation
only relates fluctuations. There is no isolated $a_\mu$.

Write $\operatorname{curl}A=\partial A_{\bar z}-\bar\partial A_z$.
Take this curl, then $d_L^-$, using $d_L^-u_L=0$ and $d_L^-u_R=F$.
The gradient drops out and we get
$$
 \boxed{L_\rho\,\bar\partial(T-\tfrac12\partial J)
    =c_*\eta\,d_L^-\operatorname{curl}(q\mathcal M-W(R)).}        \tag{26}
$$
For the conjugate chiral field repeat the identity with $X^\dagger$,
$d^\pm$ interchanged, $F$ replaced by $d_L^+d_R^+X^\dagger=-F^\dagger$
and coupling $-\bar\eta$. The improved tensor is then
$T+\partial J/2$. Divide by the respective coefficients near zero
transfer and average to obtain $\bar\partial T=\partial\Theta$.
The right-moving equation follows with the other variation.
This is a derivative of the **charge** tensor. Section 7 explains
the loss of translation information in this particular projection.

## 5. The first colour contribution

There is no mixed term at any separation in (3) or in the deformation
(16). For example (4) kills every operator supported entirely in the
colour factor. Even for a proposed extra first-order charge $Q'$,
the compression of $\{Q,Q'^\dagger\}+\{Q',Q^\dagger\}$ between
charge vacua is zero for arbitrary colour states. Both external
charge vacua are killed by both original charges. A colour Hamiltonian
acting there cannot be supplied at linear order.

### The microscopic quartic gives a distinguishable current

Take the actual local perturbation $+\kappa(P+P^\dagger)$,
$\kappa$ real, allowing dimensionless renormalized coupling at a
specified scale. The $P^\dagger$ term is $-\zeta F\mathcal Y^\dagger$
with $\zeta=-3i\kappa/(2\pi^2)$. In the free ultraviolet theory
the current has a regular OPE with the colour factor. Carrying the
double contact through the product now gives
$$
 \begin{aligned}
 \bar\partial S_L^+\big|_{\kappa}
 &=\pi\zeta\left[(\partial u_R)\mathcal Y^\dagger
              -\tfrac13\partial(u_R\mathcal Y^\dagger)\right]\\
 &=\partial I_{\rm try}-\pi\zeta u_R\,\partial\mathcal Y^\dagger,
 \qquad I_{\rm try}=-\frac{i\kappa}{\pi}\,u_R\mathcal Y^\dagger .
 \end{aligned}                                                    \tag{27}
$$
This distinguishes a descendant of the **charge** algebra from
a derivative in the full theory. In fact put $A=(\partial u_R)\mathcal
Y^\dagger$ and $B'=u_R\partial\mathcal Y^\dagger$. The primary
$U=u_R\mathcal Y^\dagger$ has unit two-point coefficient, since
the two factors have coefficients $1/3$ and 3. In radial quantization
$A$ and $B'$ are orthogonal with squared norms $2h_{u_R}=1/3$
and $2h_{\mathcal Y}=2/3$. Thus $(2A-B')/3$ is **orthogonal** to
$A+B'$ and has squared norm $2/9$. The antiholomorphic levels are
already minimal in this tensor product. There is no $\bar\partial$
primitive there either. The residual squared coefficient after
projection off derivatives is $2\pi^2|\zeta|^2/9$.
This is a first-order obstruction for this current on the free
UV ray, with no other tuned perturbations. It does not exclude
emergence after a massive colour factor has been eliminated.

The candidate $U$ is odd, $B=+1$, axial quark number $-1$ in the
convention of §2, weights $(1/2,1)$ and spin $-1/2$. By (11)
it is $2\pi i\,d_R^- O$, a singlet of one left and two right
quark creators. It is the mixed component suggested by the double
pole. A cross product with the original same-charge current's
adjoint has nonzero axial transfer in the UV. The first pure colour
stress coefficient from this candidate occurs at quadratic order.
In the identity family of the colour stress tensors,
$$
 I_{\rm try}(z) I_{\rm try}^\dagger(0)
 \ \supset\ \frac{|\kappa|^2}{\pi^2 z\bar z^2}
 \left[1+\frac{z^2}3T_c^{\rm Sug}(0)+
              \frac{\bar z^2}3\bar T_c^{\rm Sug}(0)+\cdots\right]. \tag{28}
$$
Indeed, a distant $T_c^{\rm Sug}$ insertion fixes the coefficient
to $2h_{\mathcal Y}/c_c=(2/3)/2$. The terms omitted include charge
fields. Equation (28) computes a channel of a trial current, with
no assertion that (27) vanishes.

In the canonical equal-time contact test the same $U$ has
$$
 [\rho^A_{\rm colour}(y),U(x)]
 =\delta(y-x)(T^A_{(1)}+T^A_{(2)}+T^A_{(3)})U(x)=0 .
$$
Here the sum acts on the epsilon contraction, and there is no
double contraction with three creators. Consequently the contact
with the flux to either side and with its subtracted square is
zero. For the number density the corresponding sum is $3U(x)$.
These statements use exactly the charge normalization of (2) and
(27), without a fit in the electric channel. Even adding the mixed
cubics cannot give (7) by two variations. A free Sugawara coefficient
alone would miss the electric dynamics.

### A positive way to combine gaps

For a pure-charge deformation with product Hilbert space, it would
suffice to prove, in physical units and on the whole singlet
multiplicity space,
$$
 C_0+\lambda_c W-E_c/\omega\ \ge\
    c_0\sqrt{\pi\lambda_c}\,(1-P_c),\qquad c_0>0,                 \tag{29}
$$
uniformly as $gL\to\infty$ at fixed $g>0$. Here $P_c$ is the ground
projection. The right side in energy units is $c_0 g(1-P_c)$.
For example a heat operator on the orthogonal complement of norm
at most $q_0<1$ at time $a_0/g$, with the ground energy removed,
gives $c_0=-\log(q_0)/a_0$. An equivalent positive test is the
Poincaré inequality on a form core of arbitrary colour vectors
with this constant. The finite-$gL$ estimates in §1 do not give
(29). An electric correlator from a single state may miss other
vectors.

If the charge Hamiltonian in the chosen vacuum sector has gap
$\Delta_{\rm ch}>0$ including all admitted windings, the tensor sum
has gap $\min(\Delta_{\rm ch},\Delta_c)$ by the joint spectral
theorem. The lower bound is $\min(\Delta_{\rm ch},c_0g)$.
For a pure *bulk* statement one needs a construction passing the
estimates to the limiting representation. A bound for the full strip
must also treat possible wall modes and split vacua.

For the microscopic quartic the tensor sum is lost. For example,
after subtracting the true ground energy write the blocks on
$P=1\otimes P_c$ and $1-P$ as $A,D$ with off-diagonal $B_{\rm mix}$.
A sufficient replacement on a closed form domain is $D\ge m_c>0$
and, for $0<s<m_c$,
$$
 A-s-B_{\rm mix}(D-s)^{-1}B_{\rm mix}^\dagger
 \quad\text{has negative index at most the ground multiplicity}.
                                                                    \tag{30}
$$
Completing the square preserves the negative index since $D-s>0$.
This excludes spectrum in $(0,s)$. An estimate on $\mathcal Y$
fluctuations for the off-diagonal form and on the radius generated
by the marginal current products in
[Complementary colour minors, Eq. (20)](complementary-minors.md)
is needed here. A one-kink mass or a two-particle threshold in one
correlator does not establish (30).

## 6. A reflected calculation with two shrinking lengths

Take first the exact massless charge theory, and use the nonnegative
excitation Hamiltonian $H_0=H-E_c$ in the strip or the vacuum
Hamiltonian on the line. Colour propagation on a colour vacuum is
trivial. Let $r>0$ be a spatial separation, $s>0$ the Euclidean
padding on **each** side, $d=2s$, and choose a fixed length $\ell$
with
$$
 r=\ell\varepsilon^2,\qquad s=\ell\varepsilon,\qquad
 0<\varepsilon\ll1.                                              \tag{31}
$$
In a box take $\ell$ smaller than both wall distances. This is the
dimensionful version of [Xu, Appendix D.4, Eq. (D.6)](https://arxiv.org/pdf/2612.20720v1#page=22).
All limits below concern a simultaneous collision and reflection.

### Two chiral primaries and their descendants

Write $\varphi=(\phi_L+\phi_R)/\sqrt3$ on the plane. With midpoint
$x$ the finite part is zero. The first term and the first remainder
after subtracting it are
$$
 \begin{aligned}
 \Phi_r&=X(x+r/2)X(x-r/2),\qquad R_r=\Phi_r-r^{2/3}V_2(x),\\
 R_r&=\tfrac i4 r^{8/3}:\!(\partial_x^2\varphi)e^{2i\varphi}\!:
                +O(r^{14/3}).
 \end{aligned}                                                    \tag{32}
$$
This follows by expanding the sum of the two exponents inside one
normal ordering. Odd displacement powers vanish. The operator in
(32) is not just $\partial_x^2 V_2$. In the strip put
$\rho_r=2\sin(\omega r/2)/\omega$. The exact ordered product has
scalar prefactor
$$
 \rho_r^{2/3} h_x^{-4/3}(1-\rho_r^2/h_x^2)^{-1/3}
$$
and the exponentials of $V_2$ with each $\sin k\theta$ multiplied
by $\cos(k\omega r/2)$. The zero mode is unchanged. This follows by
commuting the annihilation exponential through the creation one,
using $\sum_{k\ge1}\cos(ku)/k=-\log|2\sin(u/2)|$ away from a collision.
Thus, relative to $r^{2/3}$, the strip has the scalar correction
$r^2(1/(3h_x^2)-\omega^2/36)V_2$ as well as the oscillator Taylor
term.

With $u=(r/d)^2$ the exact plane norm is
$$
 \begin{aligned}
 \|e^{-sH_0}R_r\Omega\|^2
 &=r^{4/3}d^{-8/3}
 \left[(1+u)^{-2/3}-2(1+u/4)^{-4/3}+1\right]\\
 &=r^{4/3}d^{-8/3}\left[\tfrac{13}{36}u^2+O(u^3)\right].
 \end{aligned}                                                    \tag{33}
$$
The three terms are respectively the reflected four-point function,
the two mixed three-point functions and the subtracted two-point
function. The four inter-cluster distances in the first term are
$d,d,\sqrt{d^2+r^2},\sqrt{d^2+r^2}$. The mixed distances use $r/2$.
The norm is asymptotic to
$\sqrt{13}\,r^{8/3}/(6d^{10/3})$, of order
$\ell^{-2/3}\varepsilon^2$. Subtracting only the finite part gives
a nonzero constant at these scales.

The leading coefficient persists at a fixed interior point.
In every cross contraction replace the plane distance by
$|2\sinh(\omega(\tau+i\Delta x)/2)/\omega|$ and include the smooth
image factor, as in [the folded contraction, Eq. (8)](complementary-minors.md).
After extracting the collision powers, regard the two cluster
separations as independent variables $r_1/d,r_2/d$. The remaining
kernels are even in each variable and analytic in a fixed neighbourhood
of zero, with the regular factors tending to one there with all fixed
derivatives as $d\to0$. Subtraction annihilates each coordinate axis.
The coefficient of $(r_1r_2/d^2)^2$ therefore tends to $13/36$.

In the plane $d_L^+$ and $d_R^+$ annihilate $R_r$ as well as the
vacuum. For $d_L^-R_r$ the squared norm equals the matrix element
of the positive left energy on the heated $R_r\Omega$. By reflection
symmetry it is $-\tfrac12\partial_d$ of (33), at fixed $r$. Thus
the first descendant remainder has squared norm asymptotic to
$(10/3d)$ times (33), and similarly on the right. One gains the
same power by subtracting $r^{2/3}d^- V_2$ in $U$. In (31) the
descendant norm is $O(\ell^{-7/6}\varepsilon^{3/2})$.

There is also a common subtraction for the displacement words in
(25) at the conformal point. For an ordered pair of vertex labels
$P=(p,q),P'=(p',q')$, keep the cocycle of the ordered fields and
the contraction $(ir)^{pp'/3}(-ir)^{qq'/3}$. Inside the common
normal ordering, multiply $V_{P+P'}$ by
$$
 1+r H_1+r^2(H_2+H_1^2/2),\qquad
 H_j=\frac{i(P+(-1)^jP')\cdot\partial_x^j(\phi_L,\phi_R)}
                    {2^j j!\sqrt3}.
$$
The first omitted polynomial is $H_3+H_1H_2+H_1^3/6$. Retain the
actual displacement factors $r^a$ ($a=1$ in $N,M$). With
$c=(pp'+qq')/3$ and $\Delta(P)=(p^2+q^2)/6$, the reflected
remainder is bounded in norm by
$$
 O\big(r^{a+c+3}d^{-\Delta(P+P')-3}\big).
$$
Indeed, the two reflected normal-ordered clusters have analytic
cross contractions in independent $r_i/d$ near zero. The two
Taylor subtractions force at least three powers on each side.
For $aX$ (one descendant and one primary), $c=-1/3$ and
$\Delta(P+P')=5/6$. For $FX$ and $u_Lu_R$, $c=-4/3$ and
$\Delta(P+P')=1/3$ with one displacement. For two equal
descendants $c=5/3$ and the estimate improves. All give a positive
power in (31). These are explicit free-field controls. In particular
one need not assume four-dimensional vacuum separation to do (33).

### The product which generates the tensor in (3)

Here is a second test on an identity available even without a massive
continuation. Use $b=ir$ and the symmetric part
$$
 \mathcal P_b=\tfrac12\big(S^+(z+b/2)S^-(z-b/2)
                         +S^-(z+b/2)S^+(z-b/2)\big).
$$
The plane expansion is
$$
 \begin{aligned}
 \mathcal P_b &=\frac1{3b^3}+\frac T b+b C_4+b^3 C_6+b^5 C_8+\cdots,\\
 C_{2j}&=\tfrac13[b^{2j}]:\!\cosh
   \left(\sum_{k\ge0}\frac{b^{2k+1}\partial^{2k} A}
                            {2^{2k}(2k+1)!}\right)\!:,\qquad
 C_4=\tfrac1{72}:\!(A^4+A\partial^2A)\!: .
 \end{aligned}                                                    \tag{34}
$$
The midpoint and the sum of orderings remove the odd powers inside
the cosh. The scalar pole and $T/b$ alone leave a norm of order
$r d^{-4}$, which grows in (31). Subtract also $b C_4+b^3 C_6$,
defined by the finite coefficient formula (34). The first remaining
operator is $b^5 C_8$. The norm of this remainder is
$$
 \sqrt{2397/2048}\, r^5 d^{-8}\,[1+O((r/d)^2)]
       =O(\ell^{-3}\varepsilon^2).                              \tag{35}
$$
To check the number, put $x,y$ equal to the independent formal
cluster widths divided by $d$. Contract the two integrated $A$'s
using $\langle A(z)A(0)\rangle=3/z^2$. The diagonal coefficients
$[x^{2j}y^{2j}]$ in
$$
 \frac19\cosh\left(3\log
       \frac{4-(x-y)^2}{4-(x+y)^2}\right)
$$
are $1/2,31/48,2039/2304,2397/2048$ for $j=1,2,3,4$.
This also checks the central charge in (3). The projection in (34)
is for the tensor. It does not replace the differentiated contacts
of (5).

**A direct two-sided estimate.** For example in the strip let $\Pi_N$
cut the two external charge grades of $L_0$ at $N\ge1$. In the
exact formula after (32) only frequencies through $N$ are needed.
After extracting $r^{2/3}$ the prefactor is smooth and even for
$r$ smaller than either wall distance. The ordered displacement
has norm $\le C_{x,L}(1+N)^{4/3}$ on compression by the same
estimate as (8), using $\cos^2\le1$. Differentiating twice moves
each differentiated creation sum to the bra and each annihilation
sum to the ket. A derivative of order $j=1,2$ costs at most
$C_L(1+N)^{j+1}$ by summing the mode norms
$\|A_k\Pi_N\|\le\sqrt{3N}$ with their coefficients. The same
bounds with a fixed multiple of $N$ accommodate two modes. Taylor's
formula consequently gives
$$
 \|\Pi_N R_r\Pi_N\|\le C_{x,L}\,r^{8/3}(1+N)^6 .
$$
The exponent six is deliberately loose. Dyadic summation with a
weight $(1+H_0/\omega)^{-l}$ on both sides, $l>6$, proves a
weighted form estimate at fixed $L$. This argument uses the exact
oscillators. A reflected vacuum bound by itself has yet to be lifted
to arbitrary states for the deformed products.

## 7. Does the Ward identity iterate in two dimensions?

### Recovering a translation

The traceless curl used in [Xu, §6 and Appendix E](https://arxiv.org/pdf/2612.20720v1#page=23)
has no nonzero counterpart of the same symmetry type in two dimensions.
An antisymmetric pair times a vector has two components and its trace
already has two. For a conserved symmetric $T_{\mu\nu}$ the ordinary
curl is determined by the gradient of its trace, as is also seen in
$\bar\partial T=\partial\Theta$. Both derivatives given by (26) and
its right counterpart vanish in a nontrivial charge CFT. They cannot
provide a universal local translation test. There is also no nonzero
boost fixing a spatial ray pointwise in $1+1$ dimensions. The
transverse transfer estimate of Xu §5 has no such ray here.

A local derivative that **does** work on the line is
$D_\nu=\partial_x T_{0\nu}$ with physically normalized stress.
In Minkowski time let $h$ be smooth of integral one supported in
$(-1,1)$, and $\chi$ compactly supported, equal to one on $[-2,2]$.
For any fixed local $A$ near the origin and large $R$,
$$
 L_R^\nu=-\int dt\,dx\,\frac{x}{R}h(t/R)\chi(x/R)D_\nu(t,x),
 \qquad i[L_R^\nu,A]=\partial_\nu A                              \tag{36}
$$
in the convention for the spatial momentum implementing this sign.
Integrate once by parts. The $\chi'$ term is spacelike to $A$ and
the remaining time smear is the ordinary conserved charge acting
on $A$. This works for the charge stress on its own local algebra.
On a colour operator its action is zero.

Let $P_E$ project to $[0,E]$ for the generator under test, with its
vacuum energy removed. Define
$$
 B(E)=\max_\nu\|P_ED_\nu P_E\|,\qquad
 G(E)=\max_{\nu,\alpha}\|P_E\partial_\alpha D_\nu P_E\|.
$$
The test in (36) has size one and area $R^2$. A translation has
dimension one in energy, so $D$ has scale $E^3$. Equivalently a
quadratic commutator costs $R^2 B^2$ and has to scale like $E B$
at $R\sim E^{-1}$. Thus use $b(E)=B(E)/E^3$ and $g_D(E)=G(E)/E^4$.

### A sharp check on the whole oscillator space

Take one chiral current in the massless bulk and $T=\tfrac12:j^2:$
with $j=A/\sqrt3$. Its plane two-point function is $1/(2z^4)$.
Consequently
$$
 \|P_E\partial_x T(0)\Omega\|^2
  =\int_0^E k^2\,\frac{k^3}{12}\,dk=\frac{E^6}{72}.              \tag{37}
$$
An independent strip check is
$\omega^6\sum_{n\le E/\omega}n^2(n^3-n)/12$ for a single unfolded
component by the Virasoro bracket. This tends to the same answer
when $\omega/E\to0$. On the line $T_{00}=(T+\bar T)/(2\pi)$,
with independent left and right vacua in the oscillator factors.
Thus $B(E)\ge E^3/(12\pi)$. The massless contributions in (37)
are precisely of the type invisible to the trace projection.

For this control one can also obtain a good **small-transfer**
bound without any strict improvement of (37). In the neutral
chiral oscillator representation use
$$
 j(0)=\int_0^\infty\sqrt{k}\,(b_k+b_k^\dagger)\,dk,\quad
 [b_k,b_l^\dagger]=\delta(k-l),\quad H_L=\int_0^\infty k b_k^\dagger b_k\,dk .
$$
Let $\sigma\le E$ be a transfer cutoff, different from the Euclidean
padding. For the number-preserving term of $\partial_x T$, the two
families $\sqrt{k}b_k\psi$ on the external states have squared
$L^2$ norms at most $E$. Between them the absolute integral kernel
is bounded by $C|k-l|{\bf1}_{|k-l|\le C\sigma}$. Its Schur norm is
$O(\sigma^2)$. For the pair annihilation term use
$$
 \int kl\|b_k b_l\psi\|^2\,dk\,dl\le E^2,\qquad
 \int_{k+l\le C\sigma}(k+l)^2\,dk\,dl=O(\sigma^4).
$$
The first bound follows by normal ordering $H_L^2$. The creation
term is adjoint. Hence on this sector, also including the other
chirality,
$$
 \|P_E(D_\nu)_{\le\sigma}P_E\|\le C E\sigma^2,\qquad
 B(E)\le C E^3.                                                  \tag{38}
$$
The second bound takes the cutoff large enough to include the
external band. This upper estimate uses all oscillator occupations.
The vacuum lower bound already defeats strict smallness on any
larger sector containing these states.

### What would suffice in a different sector?

Assume a cyclic vacuum sector with a unique vacuum, the spectrum
condition, the local identity (36), polynomial energy bounds and,
for all small $E$,
$$
 B(E)=o(E^3),\qquad
 \|P_E(D_\nu)_{\le\sigma}P_E\|\le C E^3(\sigma/E)^\alpha,\qquad
 \alpha>1.                                                       \tag{39}
$$
Smooth transfer multipliers are understood. The low-transfer
estimate is independent of the little-oh estimate. Above
$\sigma=sE$, divide on angular patches by one nonvanishing
transfer component. Smooth dyadic inversion costs a summable
$O(1/\sigma)$ in position-space $L^1$. Thus
$$
 b(E)\le C(s^\alpha+g_D(E)/s)\le C' g_D(E)^{\alpha/(1+\alpha)}
$$
with the last estimate after optimization, using boundedness for
$g_D\ge1$. The formal quadratic exponent is
$2\alpha/(1+\alpha)>1$.

For precision, take the exponent $\alpha=2$ of the control and
assume (39) in the sector to be tested. Set $e_n=e(1+2^{-n})/2$,
$R_n=A\,2^{2n}/e$, $A\ge4$, $b_n=B(e_n)/e^3$. Apply (36) to $D$
between external states below $e_{n+1}$. The intermediates below
$e_n$ cost $C R_n^2 B(e_n)^2$. Above $e_n$ the smeared insertion
must transfer at least $e\,2^{-n-2}$. The fixed smooth test in
rescaled variables, restricted to these transfers, has inverse
Fourier $L^1$ norm bounded by $C_N R_n^2(A2^n)^{-N}$ by Schwartz
decay. Above $2e$ split dyadically, using
$B(2^j e)\le C e^3 2^{jm}$ for some $m\ge3$ from (39) and the
high-energy bound. This is summable for $N>2m$. One can first
mollify the point field and use the same summable estimates.
Consequently
$$
 \begin{aligned}
 G(e_{n+1})/e^4
   &\le C A^2 2^{4n}b_n^2+C_N A^{2-N}2^{(4-N)n},\\
 b_{n+1}&\le C A^{4/3}2^{8n/3}b_n^{4/3}
                   +C_N A^{(4-2N)/3}2^{(8-2N)n/3}.
 \end{aligned}                                                    \tag{40}
$$
For $N>\max(20,2m)$ one can induct on
$b_n\le c A^{-4}2^{-9n}$. The first term is at most
$C c^{4/3}A^{-4}2^{-28n/3}$. Choose $c$ small, then $A$ large
for the second term, then $e$ small for the initial value.
For general $\alpha>1$ put $\gamma=\alpha/(1+\alpha)$,
replace $2/3$ by $\gamma$ in the interpolation step, and use
powers $p\ge2\gamma/(2\gamma-1)$ and $q'>4\gamma/(2\gamma-1)$
in $c A^{-p}2^{-q'n}$ with sufficiently large $N$.

This gives $P_{e/2}D_\nu P_{e/2}=0$. For $d_0<e/2$ the same
transfer estimate now gives $L_R^\nu P_{d_0}\to0$ and its adjoint
version as $R\to\infty$. Acting in (36) on arbitrary compactly
smeared local products between the vacuum and this band gives
$H P_{d_0}A\Omega=0$. Cyclicity finishes the conditional proof.
It covers states with zero vacuum overlap with any single $D_\nu$.

**Decision.** In the massless control (38) supplies $\alpha=2$
but (37) forbids the initial smallness. For the deformed charge
theory (26) controls a different derivative. One would still need
(39) for a translation-generating derivative, or a new generator
test with the requisite bounds. In particular neither (33) nor
a nonzero $2v$ supplies that infrared step.

## 8. A meson and an electron

The Hilbert space in (1) has no electron. A meson-to-electron
matrix element requires an independent colour-singlet lepton field
and an odd current with an electron creation and meson annihilation
component, schematically $e^\dagger a_M$. With electromagnetism
conserved the charged meson also requires appropriate flavours.
The one-flavour density in §1 is neutral. For
$M^-\to e^-$ the change is $(\Delta B,\Delta L)=(0,1)$, whereas
the annihilation determinant carries $(-1,0)$. Both lower $B-L$ by
one. Simply tensoring (2) with the lepton identity gives zero for
the transition and for both variations of a lepton spectator.
The [four-dimensional calculation](../charged-supercurrents/neutron-current.md)
constructs the extra operator, tests the mixed anticommutator and
derives a local curl identity with explicit additional fields.

## Appendix A. A second-order cancellation on fixed charge bands

Even at fixed $L$ one cannot square the point formula for $Q_1$
as if it were bounded. The following cancellation avoids such a
step. At each fixed $\epsilon$ expand the charge Laplacian in (16)
as $D+aD_1+a^2D_2+\cdots$, $D=K-H_c$. Let $P_e$ denote one
eigenvalue of $D$ in the charge factor, and $P_e^\perp=1-P_e$.
Then the finite matrix
$$
 P_e\left(D_2-D_1 P_e^\perp(D-e)^{-1}P_e^\perp D_1\right)P_e       \tag{41}
$$
has a limit as $\epsilon\downarrow0$. The inverse is reduced.
This is the coefficient after eliminating the other unperturbed
energies. If there is a first-order splitting one further projects
to its eigenspaces.

First, $U_\epsilon P_e$ converges in norm. For matrix elements of
two smoothed $X$'s between fixed grades, commuting the external
oscillators costs a bounded factor. The opposite-sign contraction
is the exponential of the independent smooth averages in $x,y$
of
$$
 \tfrac23\log\left|
 \frac{\sin(\omega(x+y)/2)}{\sin(\omega(x-y)/2)}\right|.
$$
The equal-sign contraction is at most one. Apply convexity of
the exponential to the opposite-sign expression. The shifted
wall distances are comparable to the original ones on our cutoffs.
The identity $\sin^2((s+t)/2)=\sin^2((s-t)/2)+\sin s\sin t$
then bounds the full scalar product kernel by a constant times
$(h_xh_y)^{-1/3}$ plus an average of $|x-y|^{-2/3}$ with translated
arguments. These bounds are uniformly integrable, for example
in $L^p$ for $1<p<3/2$. The mixed-cutoff inner products thus have
a common limit by convergence off the diagonal. This proves the
claim on a finite-dimensional input space.

For the cancellation use $d=Q$, $A=d^\dagger d-dd^\dagger$,
$A^2=D^2$ and $U=U_\epsilon$. Multiplication of (16) gives
$$
 \begin{aligned}
 D_1&=\{A,U\}+2(d U d^\dagger-d^\dagger U d),\\
 D_2&=\tfrac12\{U^2,D\}+UDU-2\{U,d^\dagger U d+d U d^\dagger\}
                         +2(d^\dagger U^2 d+d U^2 d^\dagger).
 \end{aligned}
$$
At an intermediate energy $f>2e$ put $V=P_f U P_e$ and
$Y_\pm=d_f V d_e^\dagger\pm d_f^\dagger V d_e$, using energy
subscripts for restrictions. Then
$$
 (D_1)_{fe}=A_f V+V A_e+2Y_-,\qquad A_f Y_-=-fY_+ .
$$
The $D_2$ contribution at $f$ is
$$
 (f+e)V^\dagger V-2(V^\dagger Y_++Y_+^\dagger V)
             +2(d_e^\dagger V^\dagger V d_e+d_e V^\dagger V d_e^\dagger).
$$
In the product subtracted in (41) the corresponding first two
coefficients are $f^2/(f-e)$ and $-2f/(f-e)$. Hence the terms
growing like $f$ and $\sqrt f$ cancel. Every remaining term is
bounded by $C e\|V\|^2$, using $\|d_f\|\le\sqrt f$ and
$\|A_f\|\le f$. At $e=0$ the cancellation is exact. The sum is
uniformly convergent in the tail by norm convergence of $U_\epsilon
P_e$ and finite rank of $P_e$. The finitely many remaining blocks
converge individually. This proves (41). It does not provide
bounds uniform in band energy, perturbation order or volume.

## Appendix B. Removing the range cutoff at finite deformation

We prove the fixed-box theorem of §3. The key is a uniform inverse
on the excited charge space. A bound by the sup norm of $U_\epsilon$
would diverge. We instead put the weight on opposite sides of a
heat kernel and compare the two conditional means. We give details
because convergence of the two bare supercharges on the *same*
finite grades is neither needed nor to be expected.

### B.1. Gaussian coordinates

In this appendix use dimensionless energies
$D=(K-H_c)/\omega$, $d=Q/\sqrt\omega$, so
$\{d,d^\dagger\}=D$. Write $\delta=\epsilon\omega$,
$V_\delta=a U_\epsilon$, $T_t=e^{-tD}$. Here $t$ is a dimensionless
heat time. At each $b$ use independent standard real Gaussian
coordinates $z_n=(A_n+A_{-n})/\sqrt{3n}$ with product law $\gamma$.
The annihilation and creation operators divided by $\sqrt{3n}$
are $\partial_{z_n}$ and $z_n-\partial_{z_n}$ in the orthogonal
Hermite basis. The finite grades are the polynomials in finitely
many coordinates with finite baryon support, denoted by $\mathscr P$.
In this basis
$$
 T_t|_b=e^{-t(3b^2-b)/2}P_t,\qquad
 P_t f(z)=\int f\big((e^{-nt}z_n+\sqrt{1-e^{-2nt}}\,y_n)_n\big)
                                                \,d\gamma(y).     \tag{42}
$$
This follows on the Hermite generating functions. The multiplier
$V_{\delta,b}$ is real. It is the real part of an integral in
$\theta\in(2\delta,\pi-2\delta)$ of
$$
 w(\theta)(2\sin\theta)^{-1/3} e^{2ib\theta}
 \exp\left(i\sum_n l_n(\theta)z_n+\tfrac12\sum_n l_n(\theta)^2\right),
 \quad
 l_n=\frac{2d_n\sin(n\theta)}{\sqrt{3n}},\quad
 w=-a\eta\omega^{-2/3} e^{-i\theta/3} .                           \tag{43}
$$
Here $d_n$ is the smoothing multiplier from §2, so $|w|=\xi$,
$|d_n|\le1$ and $|d_n|\le C_m(1+n\delta)^{-m}$.
Appendix A gives the $L^2(\gamma)$ limit $V_b$ by taking a
vacuum input in this oscillator representation at fixed $b$.
The mixed-cutoff proof allows different averaging profiles.
The same reasoning applies to a spatially restricted weight.

### B.2. A uniform conditional exponential bound

For real $p$, $0<t\le1$ and any square-summable shift of the Gaussian
argument, let $V_*$ denote the resulting function in a given sector.
We claim
$$
 P_t(e^{p V_*})(z)\le
 \exp\left(p P_t V_*(z)+C p^2\xi^2 t^{1/3}\right).               \tag{44}
$$
A shift changes only the phase in (43). In the conditional Gaussian
of (42), reveal the independent noise in bands. Begin with the
conditional mean. At a stage with remaining variance $1-e^{-2ns}$
in mode $n$, the integrand of the conditional expectation has
absolute value bounded by
$$
 C\xi(\sin\theta)^{-1/3}
       \big(\max\{s,\delta\}\big)^{-1/3}.                         \tag{45}
$$
Indeed the remaining Wick multiplier is
$\exp(\tfrac12\sum l_n^2 e^{-2ns})$.
The identity for $\sum r^n\cos(2n\theta)/n$ bounds
$\sum e^{-2ns}\sin^2(n\theta)/n$ by $\tfrac12\log(1/s)+C$.
The version with $\delta$ in place of $s$ follows by cutting at
$1/\delta$, summing the smooth tail and bounding the partial cosine
sum below by a constant (compare with damping by $e^{-n\delta}$).

Now go from $s=2u$ to $s=u$. The new independent standard coordinates
enter the phase multiplied by
$l_n\sqrt{e^{-2nu}-e^{-4nu}}$. The conditional expectation after
this step, as a function of these coordinates, is Lipschitz with
squared constant at most
$$
 C \sup_n\frac{e^{-2nu}-e^{-4nu}}{n}
 \int_0^\pi \xi^2(\sin\theta)^{-2/3}u^{-2/3}\,d\theta
 \le C'\xi^2 u^{1/3}.
$$
This is Bessel's inequality for the sine functions applied to the
gradient of the integral. The bound is uniform in the previous
phases. A centred Gaussian Lipschitz function of constant $M$
has exponential moment at most $\exp(Cp^2 M^2)$. One short proof
subtracts an independent copy by Jensen, interpolates the copies
by a rotation through $\pi/2$ and uses Jensen on the angle.
The velocity at each angle is an independent standard Gaussian,
so its pairing with the gradient has the required bound.
Apply this conditionally to each increment. Summing $u^{1/3}$
over $u=t/2,t/4,\ldots$ proves (44). The proof works first with
a finite number of modes. The smooth cutoff then permits passage
to all modes. Starting with the entire Gaussian law gives the same
bound with $t^{1/3}$ replaced by a constant, using one initial band
of variance $e^{-2n}$ and then the above bands from $s=1$.
The unconditional mean is bounded by $C\xi$.

Thus $e^{\pm V_{\delta,b}}\to e^{\pm V_b}$ in every finite
$L^p$ by uniform integrability, uniformly bounded there over $b$.
For unshifted $V_b$, (44) also follows by passage to the limit.
For any two real multipliers $F,G$ we will use
$$
 \|e^{-F}P_{2t}e^{G}\|_{2\to2}
 \le \left\|(P_t e^{-2F})(P_t e^{2G})\right\|_\infty^{1/2}.       \tag{46}
$$
Split the heat time in half in a matrix element and apply
conditional Cauchy–Schwarz to each factor. The remaining two
squares integrate to the two external norms. In particular with
$F=G=V_b$ or $-V_b$ this is bounded uniformly at small $t$.
The cancellation of the means is essential.

### B.3. Identifying the closed charges

On $e^{-V}\mathscr P$ define $d_V(e^{-V}p)=e^{-V}dp$ and on
$e^{V}\mathscr P$ the reverse operation
$d_V^\sharp(e^V p)=e^V d^\dagger p$. These domains are dense.
For example if $f$ is perpendicular to $e^{-V}\mathscr P$,
the signed density $e^{-V}\bar f$ has all polynomial moments
zero and finite exponential moments of every finite collection
of linear coordinates by Hölder. Its finite-dimensional Fourier
transforms vanish, hence so does $f$. The two operators are
formal adjoints and closable. Their closures are nilpotent since
on each initial domain the operator maps back into the domain
and squares to zero. We now show that the closures are mutual
adjoints.

Write $w_b=e^{-2V_b}$. By (46), $T_t$ is uniformly bounded for
small $t$ on $L^2(w_b\,d\gamma)$ and converges strongly there to
the identity. Use density of polynomials and the same bounds on
the direct sum. For fixed $t>0$ the two maps $e^{\pm V}T_t$ are
Hilbert–Schmidt on unweighted space. Indeed the diagonal of the
oscillator kernel of $P_{2t}$ is
$$
 K_{2t}(z,z)=\prod_n(1-e^{-4nt})^{-1/2}
      \exp\left(\sum_n\frac{e^{-2nt}z_n^2}{1+e^{-2nt}}\right).
$$
It belongs to some $L^{1+\epsilon_t}(\gamma)$ since the largest
quadratic coefficient is strictly below $1/2$ and their sum is
finite. Use Hölder with (44) and sum the baryon Gaussian in
(42). This proof also gives Hilbert–Schmidt convergence for
$e^{\pm V_\delta}T_t$ to these maps. The adjoints give the same
smoothing in the other direction.

Suppose $f$ is in the domain of the adjoint of the reverse
operation, with image $g$. Testing on $e^V\mathscr P$ gives
$d(e^V f)=e^V g$ weakly against polynomials. Both sides are
understood by their Hermite coefficients. Now $d$ preserves every
$D$ grade. Apply $T_t$ to this equation and cut at finitely many
grades. The resulting polynomials and their $d$ images converge
in the weighted space to $T_t e^V f,T_t e^V g$ as the cut is
removed. To see it, split $T_t$ in two, use the fixed-time maps
above to go from the weighted space to ordinary $L^2$ and back,
and take the grade cutoff in the middle. Let $t\downarrow0$ and
multiply by $e^{-V}$. This proves graph approximation by the
initial domain. The reverse argument uses $-V$. Hence
$d_V^\dagger=\overline{d_V^\sharp}$, now denoting closures by
the same symbols.

For each core vector the corresponding weighted polynomial and
its image at cutoff $\delta$ converge in norm. The self-adjoint
block operator with off-diagonal entries $d_{V_\delta}^\dagger$
and $d_{V_\delta}$ therefore converges in strong resolvent to
the one with $d_V$. Indeed apply its resolvent at $i$ to the
dense image of the limiting core under the limit operator minus
$i$. The approximating graphs give convergence there and the
resolvents are contractions. Functional calculus gives strong
resolvent convergence of $d^\dagger_V d_V$ and $d_V d^\dagger_V$
separately. For the Laplacian, add their resolvents at $-1$ and
subtract the identity, by the orthogonal blocks following (16).
It remains to exclude escape of bounded-energy states.

### B.4. The heat kernel across a baryon shift

We need an integrable small-$t$ bound on the weighted odd heat
kernel. First consider the raising determinant at angle $\chi$.
By the [determinant identity, Eq. (7)](charge-supercurrent.md),
up to a unit phase and the shift $b\to b+1$ it is the product
of
$$
 e^{\alpha_n b_n^\dagger}e^{-\bar\alpha_n b_n},\qquad
 b_n=\partial_{z_n},\quad
 \alpha_n=\sqrt{3/n}\,e^{in\chi}.
$$
Sandwich this distribution between two $T_t$'s. In a single
oscillator put $\rho=e^{-nt}$, $r=\rho^2$, $s=\rho\alpha_n$.
The oscillator operator becomes
$e^{s b_n^\dagger}r^{b_n^\dagger b_n}e^{-\bar s b_n}$.
Write $K_r(x,y)$ for the one-mode Mehler kernel with correlation
$r$, relative to standard Gaussian measure. Its exponent is
$(rxy-r^2(x^2+y^2)/2)/(1-r^2)$ and its prefactor $(1-r^2)^{-1/2}$.
The exact kernel is
$$
 e^{s x-\bar s y-(s^2+\bar s^2)/2}K_r(x-s,y+\bar s).
$$
Take the modulus. With $a_n=\operatorname{Re}s/(1+r)$ and the
unitary displacement $W_a f(x)=e^{a x-a^2}f(x-2a)$, this is the
kernel of
$$
 e^{|s|^2/(1+r)}\,W_{a_n} r^{b_n^\dagger b_n}W_{a_n}.            \tag{47}
$$
This follows by completing the two linear terms in the exponent.
The displacements have the **same sign** on the two sides. In
all modes the scalar is bounded by
$$
 \exp\left(\sum_{n\ge1}\frac{3}{n(1+e^{2nt})}\right)
                 \le C t^{-3/2},\qquad 0<t\le1 .
$$
For fixed $t$ all displacements are square summable and the kernel
products converge, for example in Hilbert–Schmidt norm by the
one-mode Gaussian integrals and exponential tails in $n$.
One can also first use finitely many determinant modes and pass
to the limit before removing the smoothing of $V_\delta$.

To bound $e^{-V_{\delta,b+1}}$ times this kernel times $e^{V_{\delta,b}}$,
move the two unitaries outside. The $F,G$ to be used in (46) are
$V_{\delta,b+1}(z+2a)$ and $V_{\delta,b}(z-2a)$. Their phases in
(43) differ by
$$
 \Delta(\theta)=2\theta+
 4\sum_{n\ge1}\frac{d_n\sin(n\theta)\cos(n\chi)}{n\cosh(nt)}.    \tag{48}
$$
Here $a$ denotes the displacement vector only in this calculation.
Reflect $\chi$ to $[0,\pi]$. With multipliers one, the sine
series on the right, including $2\theta$, is
$2\pi{\bf1}_{\theta>\chi}$ almost everywhere. This is just the
Fourier series of a step. Thus the large phase costs **zero**
in the exponential. Parseval gives
$$
 \|e^{i\Delta}-1\|_{L^2(0,\pi)}
 \le C\left(\sum_{n\ge1}
       \frac{|1-d_n/\cosh(nt)|^2}{n^2}\right)^{1/2}
 \le C'\sqrt{\delta+t} .
$$
For the last inequality split at $1/(\delta+t)$ and use the smooth
profile's first moment. The deterministic amplitude in the
conditional means $P_tF,P_tG$ is bounded by (45) at $s=t$.
Consequently
$$
 \|P_tF-P_tG\|_\infty
        \le C\xi(\max\{\delta,t\})^{-1/3}\sqrt{\delta+t}
        \le C'\xi .
$$
The phase comparison would fail for a generic nonintegral power
of the centre string. For the lowering determinant both shifts
reverse and the same bound holds.

By (44), (46) and (47), and the finite angular integral defining
$d^\dagger$, for every real $p$,
$$
 \|e^{-p V_\delta} T_t d^\dagger T_t e^{p V_\delta}\|
      \le C e^{C(|p|\xi+p^2\xi^2)} t^{-3/2} .                  \tag{49}
$$
The factors $e^{-t(3b^2-b)/2}$ can only help and each charge block
connects to one other. At $p=0$ the **integrated** operator has
the better bound $C t^{-1/2}$ since $\|d^\dagger P_j\|\le\sqrt j$
at grade $j$. For fixed cutoff $V_\delta$ is bounded. Interpolate
its complex multiplier between real parts zero and four using the
three-lines inequality, with unitary imaginary powers on both
sides. At $p=1$ the result is
$$
 \|e^{-V_\delta} T_t d^\dagger T_t e^{V_\delta}\|
      \le C e^{C(\xi+\xi^2)} t^{-3/4}.                          \tag{50}
$$
The exponent is integrable. For $t\ge1$ put a fixed heat time
$1/2$ at both ends and use the exponential decay on nonzero
grades in the middle. The Hilbert–Schmidt estimates in B.3 give
a bound $C e^{C(\xi+\xi^2)}e^{-t}$, uniformly in $\delta$.

### B.5. A compact inverse and convergence in norm

Let $P_0$ be the rank-one charge vacuum projection and use the
reduced inverse on its orthogonal complement. At finite cutoff set
$$
 \begin{aligned}
 h_\delta&= e^{-V_\delta}d^\dagger D^{-1}(1-P_0)e^{V_\delta}
    =2\int_0^\infty e^{-V_\delta}T_t d^\dagger T_t e^{V_\delta}\,dt,\\
 \pi_\delta&=e^{-V_\delta}P_0e^{V_\delta}.
 \end{aligned}                                                    \tag{51}
$$
The maps at fixed positive time converge in norm to compact
operators by B.3, leaving some heat time to bound $d^\dagger$.
Equation (50) and the large-time bound therefore give norm
convergence to compact $h,\pi$, with
$\|h_\delta\|,\|h\|\le C e^{C(\xi+\xi^2)}$. The projection $\pi$
is generally oblique. On the transformed polynomial core $h$
acts by $e^{-V}d^\dagger D^{-1}(1-P_0)$ on the original polynomial.
In particular
$$
 d_V h+h d_V=1-\pi,\qquad d_V\pi=\pi d_V=0.                     \tag{52}
$$
These identities extend to the domain by closedness and graph
approximation. They hold also at finite cutoff. Hence
$\operatorname{ran}d_V=\ker d_V\cap\ker\pi$ is closed, and
$\ker d_V/\operatorname{ran}d_V$ has dimension one.

Let $F$ now denote the projection onto $\operatorname{ran}d_V$,
$I$ the projection onto $(\ker d_V)^\perp$. The minimal-norm
inverse from the range, extended by zero, is $N=IhF$ by (52).
It is compact. In particular every nonzero singular value of
$d_V$ is at least $1/\|h\|$. The charge Laplacian has one harmonic
direction and compact reduced inverse $NN^\dagger+N^\dagger N$.
This proves the asserted lower bound on restoring $\omega$.
It is an estimate on the **whole charge factor**.

The bound is uniform in the smoothing. By the strong convergence
in B.3 and the common positive lower bound away from the kernel,
the projections $I_\delta,F_\delta$ converge strongly to $I,F$
(use a continuous spectral cutoff supported near zero for their
complements). The one-dimensional harmonic projections converge
in norm. Sandwiching the norm convergent $h_\delta$ between the
strongly convergent projections gives norm convergence of
$N_\delta$ by compactness, hence of the reduced inverse and of
the resolvent. For the tensor sum with $H_c$ first restrict to
a bounded colour band, then use positivity of the charge part
to make the colour tail uniformly small in the shifted resolvent.

**Restoring the physical Hamiltonian.** On input of baryon
number $b$ the lower bound $D\ge(3b^2-b)/2\ge b^2$ allows an
extra factor $e^{-c t b^2}$ both in (49) and in its improved
zero-weight version. For the former keep the input scalar of
(42). For the latter bound $\sqrt j\,e^{-2tj}$ for $j\ge b^2$.
For large $t$ one can retain the same factor with smaller $c$
from the middle heat times. Interpolate this time between real
parts zero and eight, giving $t^{-5/8}$ near zero. Integration
in (51) gives
$$
 \|h_\delta|_b\|,\ \|h|_b\|
 \le C e^{C(\xi+\xi^2)}(1+|b|)^{-3/4}.
$$
The projections in $N=IhF$ preserve baryon number and $N$ lowers
it by one. Thus $NN^\dagger+N^\dagger N$ on sector $b$ uses
the squared bounds at $b+1,b$. The harmonic direction has $b=0$
by (52). On $b\ne0$ the charge Laplacian in physical units is
therefore bounded below by
$c\,\omega e^{-C(\xi+\xi^2)}(1+|b|)^{3/2}$. This dominates
the linear shift $\mu b$ uniformly in the cutoff at fixed
parameters. Restricting first to bounded $|b|$ and then taking
the tail proves semiboundedness and norm resolvent convergence
also for $H$. The conservation and pairing statements refer to $K$.
This proves the fixed-box theorem.

### B.6. A spectral prediction after removal of the cutoff

The limit of the first variations in (15) initially concerned
forms between free grades. We show that it determines the actual
first variation of each fixed cluster of excitation energies of the
limiting Laplacian. This requires an argument since the Hamiltonian
domains can vary.

Return to $V=aU$ with real $a$. The operator $h(a)$ of (51)
is norm analytic near zero. In fact (49)–(50) hold uniformly for
$a$ in a complex disk by moving out the imaginary powers as
unitaries. At fixed heat time the Hilbert–Schmidt convergence
used in B.3 is uniform on compact disks by exponential integrability
and the mean value formula for exponentials. Dominated integration
thus gives local uniform convergence of the analytic $h_\delta(a)$,
including their derivatives. For real $a$ the projections $I(a)$
and $F(a)$ are strongly continuous, by the graph proof in B.3
and the gap bound on compact intervals of $a$. Consequently $N(a)$
is norm continuous by compactness.

For $P=F$ or $I$ and $p\in\mathscr P$ with $P(0)p=\chi p$,
$\chi=0,1$, take $\sigma=1-2\chi$ for $F$ and $2\chi-1$ for $I$.
The two cores and the closed-range result imply
$$
 P(a)e^{\sigma aU}p=\chi e^{\sigma aU}p .                        \tag{53}
$$
For example $\operatorname{ran}d$ at zero on polynomials has
polynomial preimages by grade, and its orthogonal complement is
$\ker d^\dagger$. These are carried into the required subspaces
by $e^{-aU}$ and $e^{aU}$ respectively. Expand (53) to get
$$
 P(a)p=P(0)p+(\chi-P(a))
             \left(\sigma aUp+\tfrac12a^2U^2p\right)+o(a^2) .
$$
Thus the strong first derivative exists on $\mathscr P$. Testing
against a second polynomial and moving $P(a)$ to that side gives
a weak second Taylor coefficient as well. All these coefficients
are limits of the corresponding regulated ones, by the convergence
of $U_\epsilon^j p$ for $j=1,2$.

These properties pass to finite products of the bounded families
here, including adjoints. At $a=0$ each factor preserves finite
grades. For the cross term of two differences use the two strong
first derivatives, one on the bra. In particular they hold for
$R(a)=N^\dagger N+NN^\dagger$ and for the shifted resolvent
$$
 (1+D(a))^{-1}=1-I(a)-F(a)+R(a)(1+R(a))^{-1},
$$
where $D(a)$ is the dimensionless deformed Laplacian. For the
bounded inverse in this expression use the resolvent identity
twice. The outside factors at zero preserve $\mathscr P$ and
the middle inverse is norm continuous.

At an isolated grade $j>0$, compress the shifted resolvent to
that grade and eliminate its complement at spectral parameter
near $(1+j)^{-1}$. The diagonal block has a second-order expansion
in finite dimension. Both off-diagonal blocks are $O(a)$ with
strong first derivatives on the finite side. The complementary
inverse stays norm continuous there. These facts give the Schur
expansion through $a^2$, with coefficients that are limits of
the ones computed before smoothing removal. At fixed cutoff
the expansion can equally be computed on the Hamiltonian. Indeed
the bounded smooth multiplier exponentials are analytic on each
free graph domain, and the two charge factors each cost half
a power of $1+D$. For sufficiently small $a$ at that cutoff,
the resulting operator on the free Hamiltonian domain is a
symmetric perturbation of relative bound less than one, hence
agrees with the self-adjoint Laplacian. For the scalar function
$f(j)=1/(1+j)$ the first two effective matrices of the resolvent
are $f'(j)E_1$ and $f'(j)E_2+f''(j)E_1^2/2$ with $E_1,E_2$ the
Hamiltonian matrices in dimensionless units. This follows by
expanding the inverse and the off-diagonal Schur term. Thus
(15) and (41) apply to the limiting cluster. Take the matrix
limits before resolving any residual degeneracy of $E_1$.

For example, restore the units of §3. The first charge doublet
has the following **common** excitation energy near $a=0$,
$$
 E_{\rm pair}(a)=\omega+
    a\,\frac{8\pi}{3}\omega^{1/3}
              \operatorname{Re}(\lambda e^{i\pi/3})+O(a^2).
                                                                    \tag{54}
$$
Indeed the $M$ entry uses the first integrand of (17) times
$e^{-2i\theta/3}$ for $V_2$. The midpoint phase integral is
$$
 \int_0^\pi \sin^{2/3}\theta\,e^{-2i(\theta-\pi/2)/3}d\theta
                 =\pi\,2^{-2/3}.
$$
Expand $(1-e^{-2i\theta})^{2/3}$ radially and retain the constant
term. The $B_+$ entry agrees by (15). For real $\lambda$ the
slope is $(4\pi/3)\omega^{1/3}\lambda$. In particular the
deformation changes the spectrum while preserving the pairing.
The expansion is at fixed $L$ and the parameter controlling
smallness grows like $|a\eta| L^{2/3}$.

### B.7. Equal-time locality of the limiting odd insertions

We can say more about locality than the range of the approximants.
Write $V[s]$ for the multiplier with an extra real smooth spatial
weight $s$ in (43), so $V[1]=V$. Let $d_+(f)$ be the undeformed
charge with an additional smooth periodic test $f$ in the folded
integral, $d_-(f)$ its adjoint for real $f$. Supports below refer
to the images on the physical interval. Let $\mathscr T$ be the
span of finite words of these smeared currents on $\mathscr P$.

Every such word belongs in each of its finitely many sectors to
all finite $L^p(\gamma)$. Here is one way of checking domains.
For a word of length $m$ put the radial variables in order at
$|z_j|=\exp(-j/N)$, $1\le j\le m$, $N\ge2$. Normal ordering gives
the factors $(1-z_j/z_i)^{3\sigma_i\sigma_j}$ for $i<j$ with
$\sigma_i=\pm1$, zero-mode monomials, and a Gaussian exponential
with coefficients
$\alpha_n=\sqrt{3/n}\sum_j\sigma_j z_j^n$ multiplying a fixed
degree polynomial. The latter uses only the finitely many external
modes. The exponential is
$\exp(\sum_n(\alpha_n z_n^{\rm osc}-\alpha_n^2/2))$,
with $z_n^{\rm osc}$ the real Gaussian
coordinates. Its $L^p$ norm is bounded by
$\exp(C_p\sum|\alpha_n|^2)\le C_{p,m}N^{C_{p,m}}$.
All the contraction factors grow at most polynomially in $N$.
Taking $N$ larger by a fixed constant than the sum of absolute mode
indices gives a polynomial Fourier coefficient bound by contour
extraction, including the inverse powers of the radii. The tests
have rapidly decreasing coefficients. This proves the assertion
and the ordinary Hilbert-space products agree by the mode bounds.

Define the deformed raising insertion on the span of the following
vectors by
$$
 d_{V,+}(f)e^{V[s]}p=e^{V[s]}d_+(f)p,\quad p\in\mathscr T,\qquad
 s=-1\ \text{near }\operatorname{supp}f.                          \tag{55}
$$
For the lowering insertion use $s=+1$ near the support. These rules
are unambiguous and give mutually adjoint pairings. Indeed for one
test of each sign and the same $f$, the weight in the pairing is
$e^{V[s_++s_-]}$ with $s_++s_-=0$ near its support. At every
sufficiently small range cutoff this weight commutes with the
undeformed smeared current by the centre argument following (16).
The pairing passes to the limit by B.2 and the $L^p$ bounds just
proved. Pairing against even one fixed opposite-weight domain is
separating by density. The operators are closable. The same
weighted vectors and images at positive cutoff converge, since
(55) holds there for small enough cutoff. The constant spatial
test gives the closures in B.3, which were already mutual adjoints
on closing the polynomial cores.

For two disjoint supports choose $s=-1$ near the raising support
and $s=+1$ near the lowering support. On the common dense invariant
domain $e^{V[s]}\mathscr T$ the mixed anticommutator is then
conjugate to the undeformed one and vanishes. The same signs can
be treated with a single constant weight. This establishes
equal-time graded locality on the indicated domains, without
multiplying the limiting insertions on top of each other.

## Appendix C. Matching the pair energy to second order

The first variation selects the doubled vertex. There is a second
test of that identification. Squaring a supercharge can generate
extra interactions. In the first doublet energy there is **no
additional second-order contact relative to the vacuum**. The
answer equals the vacuum-subtracted second-order perturbation by
the vertex in (15). We prove this for the limit in Appendix B
and show that the coefficient is strictly positive in every
coupling direction.

Use $\omega=1$ until the last formula, so the interval is $(0,\pi)$.
Let $|b\rangle$ be the shifted sea in the charge factor, $b=0,1$,
of grade $j=0,1$ respectively. Both are killed by $d$ and are the
lowest in their baryon sector. Set $Z=\mathcal D U$ in these
units. For $t>0$ define
$$
 C_b(t)=\langle b|Z e^{-t(D-j)}Z|b\rangle
                   -|\langle b|Z|b\rangle|^2 .
$$
We claim the coefficient of $a^2$ in $E_{\rm pair}$ is
$$
 -\int_0^\infty\big(C_1(t)-C_0(t)\big)\,dt.                       \tag{56}
$$
The individual time integrals require a short-distance prescription.

### Why the contact cancels

Resolve (41) into intermediate grades $f$. After taking the cutoff
limit, insert a common factor $e^{-t(f-j)}$ in **both** terms of
(41). The absolute summability proved in Appendix A permits this
Abel limit as $t\downarrow0$. At positive $t$ all split terms
converge separately. Since $Z$ is neutral, the reduced inverse
term on $|b\rangle$ is $\int_t^\infty C_b(s)\,ds$.

For the other term put $\psi=|b\rangle$, $\zeta=d^\dagger\psi$,
$T=e^{-t(D-j)}$,
$$
 A_v(t)=\langle v|U T U|v\rangle,\qquad
 B(t)=\langle\psi|U T d U|\zeta\rangle.
$$
From the $D_2$ formula in Appendix A the split expectation is
$$
 -A'_\psi(t)+2j A_\psi(t)+2A_\zeta(t)-4\operatorname{Re}B(t).
$$
But $B-j A_\psi=\langle\psi|U T[d,U]|\zeta\rangle$ and
$A_\zeta-B=\langle\psi|[d,U] T U|\zeta\rangle$. These have the
same limit. In fact (13)–(15) pair an even folded vertex of
image labels $(1,-1)$ or $(-1,1)$ with an odd one of labels
$(1,2)$ or $(2,1)$, now using **folded** signs. The absolute
two-point integrand between the indicated grades is bounded by
$$
 C h_x^{-1/3} h_y^{2/3}\big(1+|x-y|^{-1/3}\big)
$$
for the even vertex at $x$. To see it the direct and image powers
are opposite, each of magnitude $1/3$, and the image distance
is at least the direct one. The remaining oscillator polynomials
have bounded coefficients. This integrable majorant and equal-time
locality away from $x=y$ prove the equality without a diagonal
contact. Thus only $-A'_\psi$ can contribute to the difference.

For two scalar vertices of integer powers $p,q$, the matrix element
between the shifted seas at time separation $t$ after removing the
external energy is
$$
 h_x^{-p^2/3}h_y^{-q^2/3} e^{2ib(px+qy)}
 R^{-pq/3},\quad
 R=1+\frac{H}{D_x},\quad H=h_xh_y,\quad
 D_x=2(\cosh t-\cos(x-y)).
                                                                    \tag{57}
$$
Here $h_x=2\sin x$ and $H,D_x$ are scalar functions in this
appendix. Apply (57) with $p,q=\pm1$ to the derivative difference
between $b=1$ and $b=0$. For opposite signs, pairing conjugate
terms gives a cosine difference $O((x-y)^2)$. The differentiated
integrand is bounded by $Ct(H^{-1/3}+D_x^{-1/3})$ for $0<t<1$
and its integral vanishes in the limit. For equal signs the bound
is $C H^{-1/3}R^{-1/3} t/(t^2+(x-y)^2)$. On a compact interior
interval the last kernel concentrates at the diagonal where the
factor $R^{-1/3}$ tends to zero. The excluded wall contribution
is uniformly small by the $L^1$ bound on the kernel and
$h_x^{-1/3}\in L^2(0,\pi)$, using Cauchy–Schwarz and convolution.
This proves the cancellation. The vacuum energy is identically
zero by Appendix B, proving (56).

For (56) itself use $p,q=\pm2$ and replace $R^{-pq/3}$ by
$R^{-pq/3}-1$ in (57). For opposite signs use the same cosine
difference and $(1+u)^{4/3}-1\le C(u+u^{4/3})$. A majorant is
$C(H^{-1/3}+D_x^{-2/3})$. For equal signs use
$C H^{-4/3}\min(1,H/D_x)\le C H^{-11/12}D_x^{-5/12}$.
Both are integrable in $x,y,t$ near zero time, including the
corners. Large time gives exponential decay.

### Sign and size

Put $p=4/3$, $c=\cos(2\arg\lambda+2\pi/3)$ for nonzero $\lambda$.
Change to $x=|\theta_1-\theta_2|$, $u=|\pi-\theta_1-\theta_2|$,
with $x,u\ge0$, $x+u\le\pi$. Let
$$
 H=2(\cos x+\cos u),\quad R=1+\frac H{2(\cosh t-\cos x)},\qquad
 w(x)=\cos(2x/3)-\cos(10x/3).
$$
The two reflections give the following dimensionless coefficient,
including all phases of (15),
$$
 J(c)=4\int_0^\infty\!\!dt\int_{x+u\le\pi}\!\!
 H^{-p}\big[w(x)(R^p-1)+c\,w(u)(R^{-p}-1)\big]\,dx\,du .       \tag{58}
$$
In the second summand interchange $x,u$. The bracket multiplying
$w(x)$ becomes
$$
 (1+H/D_-)^p-1+c\big[(1-H/D_+)^p-1\big],
 \qquad D_\pm=2(\cosh t\pm\cos x).
$$
Here $H/D_+\le1$ and for $x\ge\pi/2$ also $H/D_-\le1$.
The time integrals of $1/D_-,1/D_+$ are
$(\pi-x)/(2\sin x),x/(2\sin x)$ respectively by $v=\tanh(t/2)$.

We give a simple lower bound to distinguish the sign from a numerical
observation. Write $y=\pi-x$, $K_*=\int_0^1(1-s^2)^{-1/3}\,ds$.
From $H=2\int_u^y\sin t\,dt$,
$$
 K_* y^{1/3}\le\int_0^y H^{-1/3}du
 \le K_* (y/\operatorname{sinc} y)^{1/3},\quad
 \operatorname{sinc} y=\sin y/y .
$$
Use the upper bound only for $y\le\pi/2$. Let
$F(x)=w(x)/(2\sin x)=\sin(7x/3)+\sin(x/3)$.
It has signs $+,-,+$ on the intervals separated by $\pi/2,3\pi/4$.
It suffices to check $c=1,-1$. Divide $J$ by $4pK_*(\pi/2)^{1/3}$.
A lower bound is the integral of $F(x)$ times the respective column
of this table.

| Interval | $c=1$ | $c=-1$ |
|:--|:--|:--|
| $0<x<\pi/4$ | $1.14(\pi-2x)$ | $1.14 y$ |
| $\pi/4<x<\pi/2$ | $\pi-2x$ | $y$ |
| $\pi/2<x<3\pi/4$ | $1.17\cdot1.26 y$ | $1.17(1.26 y+x)$ |
| $3\pi/4<x<\pi$ | $-0.83 x$ | $0$ |

Indeed $(1+z)^p-1\ge pz$, with upper bound $1.26 pz$ for
$0\le z\le1$, and $0\le1-(1-z)^p\le pz$ there.
The spatial bounds use $(3/2)^{1/3}>1.14$,
$(\pi/2)^{1/3}<1.17$ and $(\pi/(4\sqrt2))^{1/3}<0.83$.
The two elementary integrals are respectively greater than $0.10$
and $2.30$. For a direct check integrate each summand
$(a+b x)\sin(kx)$ with primitive
$-(a+b x)\cos(kx)/k+b\sin(kx)/k^2$.
All endpoints use multiples of $\pi/12$, so the inequalities also
follow with $3.14159<\pi<3.14160$ and square roots rounded out
to five decimal places. Thus $J(c)>0$ for every phase.

Numerically $J(c)\simeq48.79054-14.85917c$. Restoring units, the
term of order $a^2$ to add in (54) is
$$
 a^2|\lambda|^2\omega^{-1/3}J(c).                               \tag{59}
$$
For real $\lambda$ the coefficient $J(-1/2)$ is about $56.22013$.
For a phase with zero linear shift the positive curvature supplies
the first spectral signal. These decimals are quadratures. Only
the sign bound and the integral formula are asserted analytically.

### The remaining matching problem

The construction gives a supersymmetric Hamiltonian on the original
interval Hilbert space, with the regulator, boundary phase and
limiting domains specified. To identify its infinite-volume dynamics
with (18), the next calculation is a **bulk local Ward test** at
nonzero coupling. Remove the regulator on smeared current and
stress insertions in (22)–(23) with the same subtraction, and
bound the residuals as both walls recede. Norm resolvent convergence
alone does not pass products of unbounded point fields or prove
relativistic locality of the limiting time evolution. For the
unmodified microscopic quartic the earlier issue is (27). These
are different continuations of the same massless test.

### Reproduction

Run [the oscillator and reflection checks](charge_descent.py) with
Python 3, mpmath and NumPy from this directory.

~~~sh
python3 charge_descent.py
~~~

The script uses the unnormalized monomials in $A_{-k}$ and the
determinant exponential in [Eq. (7) of the control](charge-supercurrent.md).
It compares both orders through grand-canonical grade six as
Laurent polynomials in $z=e^{i\theta}$. Multiplying (14) by
$3(z-z^{-1})h_x^{1/3}$ at $\omega=1$ clears the scalar denominators.
No charge insertion crosses the external cutoff because $Q$
preserves the grade. The reflected coefficients use rational
arithmetic. The two independent quadratures check (17), the
flowed doublet including (54), and the plane integral (19).
The heat-kernel check compares (47) to the complex Gaussian
expression and evaluates the two sides of the centre step in (48).

For (58) the code uses $v=1-u/(\pi-x)$ and $s=\tanh(t/2)$,
splits the corner into six ordered regions and removes the fractional
endpoint powers by cubic substitutions. It compares two quadrature
orders. For real $\lambda=1$ the part at $t\ge1$ is also computed by
summing intermediate oscillator states through grade twenty above
each shifted sea. To integrate the Laurent terms separately it
continues the Fourier beta integral in the exponent of $2\sin x$.
The sum for every excited monomial vanishes at both walls before
that continuation, so the resulting combined integral is ordinary.
The two evaluations agree to within $10^{-9}$.
