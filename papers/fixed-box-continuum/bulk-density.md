---
title: "A positive energy band for a local quark density at any mass"
subtitle: "Uniform ground-state kinetic control in the open one-flavour SU(3) chain"
date: "12 December 2026 · Static strength added 1 January 2027"
---

## Results

In one spatial dimension, can a quark number density supported inside
a **fixed physical interval** retain its strength at finite positive
energies as both walls recede? For the open one-flavour $SU(3)$ chain
the answer is yes at every fixed $m,g\ge0$. The source is measured
at one time. Its carrier momentum can be chosen high but fixed as
the box grows. We prove the result after spatial refinement at each
length, without assuming translation invariance of the ground state.

Use the [fixed-box Hamiltonian](https://github.com/arivero/piongap/blob/70ea9d5/papers/fixed-box-continuum/paper.md)
with hopping $1/(2a)$, staggered mass $m(-1)^j$, electric coefficient
$g^2a/2$, zero exterior flux and $\operatorname{tr}T^A T^B
=\delta^{AB}/2$. Write $H$ for its continuum operator on neutral
colour singlets, $e$ for the lowest energy and $\Omega$ for any unit
ground vector. Write $H_f$ for the **free excitation** energy above
the filled massive sea, with no electric term. The full Hamiltonian
also subtracts the free sea expectation of the electric energy.

**Ground-state bound.** For every $L>0$,
$$
 \boxed{\displaystyle
 \frac{\langle H_f\rangle_\Omega}{L}\le\pi g^2 .}
 \tag{1}
$$
This controls excitations relative to the correct sea even when
$mL$ or $gL$ is large. The constant is a conservative estimate.

**Any fixed physical profile.** Let $f$ be a nonzero real smooth
function of compact support on the line. For every $0<\delta<1$,
there are $0<E_-<E_+<\infty$ and $c>0$, independent of $L$, such
that for a fraction at least $1-\delta$ of its translates in every
sufficiently long box the density puts at least a fraction $c$ of
its squared norm in $[E_-,E_+]$. This also holds for the bounded
phase of the density. The band and the fraction can depend on the
profile, $m,g,\delta$ and, for thermal measurements, temperature.
There is no large-momentum or zero-integral condition here.

**Concentration in a prescribed relative width.** Given $0<\varepsilon<1/2$, there is a real
smooth compactly supported profile $\chi$ of integral zero. Choose
$Q>0$ sufficiently large compared with $m+g$, depending on the
tolerance, and fix it. For all sufficiently large $L$, at least
a fraction $1-\varepsilon$ of the centres $y\in[0,L]$ have the
following property. The profile $f_y(x)=\chi(Q(x-y))$ is supported
strictly inside the interval. Its quark number insertion $R(f_y)$,
normal ordered at the massive free sea, satisfies
$$
 \begin{aligned}
 \big|\|R(f_y)\Omega\|^2-1\big|&<\varepsilon,\\
 \frac{\|\mathbf1_{[(1-\varepsilon)Q,(1+\varepsilon)Q]}(H-e)
           R(f_y)\Omega\|^2}{\|R(f_y)\Omega\|^2}
 &>1-\varepsilon .
 \end{aligned}
 \tag{2}
$$
The set of centres may depend on the ground vector. Removing the
full ground projection can only improve the fraction. The same
inequalities hold on sufficiently fine meshes at each such $L$.

**Thermal and bounded measurements.** In a neutral Gibbs state at
inverse temperature $\beta>0$ the same conclusion holds for the
signed transition energies, with $Q$ also large relative to
$1/\beta$. A bounded real insertion $\sin(tR(f_y))$ can put a fraction
arbitrarily close to one in the band, with $t>0$ chosen small and
fixed. Even $t=1$ allows a fraction arbitrarily close to $1/\sinh 1$
from below, about $85\%$.

For context, [Frishman and Sonnenschein](https://arxiv.org/abs/hep-th/9207017)
review bosonization in two-dimensional QCD, and
[Grieninger et al.](https://arxiv.org/abs/2612.13334) calculate
the single-flavour hadron spectrum using tensor networks. We use
the current algebra and the actual massive Hamiltonian, with no
assumption about which effective particle exhausts a density line.

The proof also gives an extensive number of independent neutral
directions in a fixed positive band. It does not claim a pole, a
positive lower bound on the gap, or coverage of every state in the
band. The order of limits supplies no common lattice-spacing rate.
The earlier fixed-box estimate allowed the required physical momentum
to grow with $L$. Here the new step is to bound a whole range of
lowering modes and to compare the ground state to a trial sea which
changes only a finite physical range of momenta.

Section 10 gives a positive-time current integral for the inelastic strength and a consequence of the exact first moment. In a common translation-averaged bulk limit every nonzero compact smooth density sees the same positive energy support. A specific divergence of this strength for widening profiles would therefore imply low-energy weight for one fixed profile.

## 1. Currents in a common excitation space

Set $\mu=mL/\pi$, $\lambda=gL$, $\omega=\pi/L$,
$q_k=\omega k$. The signed orbitals are $s\in\mathbb Z+1/2$.
In units of $\omega$, the free block in $(s,-s)$ for $s>0$ is
$s\sigma_z-\mu\sigma_x$. Use its eigenmodes as labels, retaining
the positive eigenvalue at $s$ and filling the negative one at $-s$.
Write $c_r$ for the ordinary fermion operators in these labels.
For $s>0$ a particle at $s$ or a hole at $-s$ costs $s$ in the
grade $F$ and $\sqrt{s^2+\mu^2}$ in $D=H_f/\omega$. Thus $F\le D$.
Use $f$ for the excitation vacuum. All normal orderings below
refer to this vacuum in these labels.

The physical sine operators $d_r$ are
$$
 d_r=u_{|r|}c_r+\operatorname{sgn}(r)v_{|r|}c_{-r},\qquad
 u_s^2+v_s^2=1,\qquad
 v_s^2=\frac12\left(1-\frac{s}{\sqrt{s^2+\mu^2}}\right).
$$
Both coefficients are nonnegative, with
$1-u_s\le v_s\le\mu/(2s)$.
For a Hermitian colour matrix $T$ put $\tau=\operatorname{tr}T^2$ and
$$
 A_k(T)=\sum_r :d_{r-k}^\dagger T d_r: ,\qquad
 A_k^0(T)=\sum_r :c_{r-k}^\dagger T c_r: \qquad(k>0).
$$
Here $A_k^0$ is an auxiliary lowering shift in the massive labels.
The cosine is $J_k(T)=(A_k(T)+A_k(T)^\dagger)/2$.
Write $A_k=A_k(I_3)$, $R_k=J_k(I_3)$ and
$T_k=(A_k^\dagger-A_k)/2$.

For normalized $\psi$ in the free form domain,
$$
 \sum_{k>0}\|A_k^0(T)\psi\|^2\le\tau\langle F\rangle_\psi,
 \qquad [A_k(T),A_l(T)^\dagger]=\tau k\delta_{kl}
 \tag{3}
$$
where commutators are understood in matrix elements of the forms.
For the first inequality diagonalize $T$. For one colour the grade
is its charge squared divided by two plus the sum of the squared
lowering norms. Indeed the consecutive filled sea at charge $n$
has grade $n^2/2$, and the Heisenberg descendants have independent
occupation numbers and exhaust the partition count at each grade,
as in the [massless charge tower](https://github.com/arivero/piongap/blob/70ea9d5/papers/fixed-box-continuum/massless-charge-tower.md).
Sum over colours using Cauchy–Schwarz. This argument takes place
before imposing global colour.

For the commutator first rotate only finitely many shells. The
rotation is unitary on Fock space, and the changed normal ordering
adds only a scalar. The unrotated central term counts the $k$ orbitals
crossing the sea. For fixed $L,m$ the rotation minus identity is
Hilbert–Schmidt. Thus each conjugated shift differs from its unrotated
version by a Hilbert–Schmidt perturbation converging in that norm as
the rotation cutoff grows. On each bounded excitation-number space
the normal-ordered bilinears converge strongly, by the pair and
number bounds of the fixed-box construction. This proves the
commutator on the occupation core. The estimates below and the
commutator there extend both adjoint shifts continuously from the
free form domain to the Hilbert space.

## 2. A bound for a band of lowering shifts

For every integer $K\ge1$ we claim
$$
 \left(\sum_{k=K}^{2K-1}\|A_k(T)\psi\|^2\right)^{1/2}
 \le\sqrt\tau\left(40\sqrt{\langle F\rangle_\psi}+180\mu\right).
 \tag{4}
$$
This estimate has no dependence on the largest available momentum.
A separate Cauchy–Schwarz bound for every $k$ would lose a factor
of order $\sqrt K$.

### A Fourier estimate

Work with one colour on the occupation core. Write $h$ for the
expectation of its grade. Consider the sum over $t=s-k$ of a
normal-ordered product of two fields at $\pm t,\pm s$, with coefficient
$a_t b_s$ supported on finite sets. Choose one fixed sign per leg,
so the signed index maps are injective. These vectors for different $k$
are Fourier coefficients of the product of the two fields smeared
with $a_t e^{-itx}$ and $b_s e^{isx}$. The product is periodic even
though each factor is antiperiodic. By Parseval and the canonical
anticommutation relations the square root of the sum of squared
norms is at most
$$
 2\|a\|_2\|b\|_2 .
 \tag{5}
$$
The factor two allows for vacuum subtraction. This bound also works
for a whole rotated field $d_r$ on either leg because the rotation
preserves the canonical relations.

If one leg is an excitation annihilator, put it on the right,
using normal ordering. For instance, for annihilators $a_s^{\rm ex}$
on the second leg the sharper bound is
$$
 \|a\|_2
 \left(\sum_s |b_s|^2\|a_s^{\rm ex}\psi\|^2\right)^{1/2}.
 \tag{6}
$$
This follows by bounding the other field in operator norm and
integrating the squared norm of the annihilator field on $\psi$.
A scalar from interchanging the fields is removed by normal ordering.

### Nearby orbitals

Let $B=\max(K,\lceil\mu\rceil)$.
Use the full auxiliary shift in (3) and add the difference between
the physical and auxiliary shifts. Split the difference on its
input label $s$. For $|s|\le4B$ we may impose $|t|\le6B$ since
$K\le k<2K$.

If $K\ge\mu$, split the physical sum at $s=K/2$.
For $s\ge K/2$ the unflipped factor $c_s$ is a high particle
annihilator. For $s<K/2$ impose $t\le-K/2$ on the other field,
which is automatic. Its unflipped factor $c_t^\dagger$ annihilates
a high hole. In either case (6) costs at most
$\sqrt{12K}\sqrt{2h/K}$, with the opposite leg left rotated.
The corresponding flipped factor carries $v\le\mu/K$ and costs
at most $2\sqrt{8K\cdot12K}\,\mu/K$ by (5).
The auxiliary sum has just the unflipped cases. Together the cost
of the difference is at most $20\sqrt h+40\mu$.

If $K<\mu$, apply (5) directly to the two sums on $|s|\le4B$.
Their combined cost is at most $4\sqrt{8B\cdot12B}\le80\mu$.

### Distant orbitals

Take $S<|s|\le2S$ for $S=4B,8B,\ldots$. The signs of $s,t$ agree,
and we may impose $S/2<|t|\le3S$. For each sign the difference
has at most five separated terms. In the unflipped product use
$u_t u_s-1=(u_t-1)u_s+(u_s-1)$, suppressing the absolute values
on the subscripts. In every term the product of the two coefficient
suprema is at most $\mu/S$.

For a term with an annihilator, (6) bounds the band norm by
$\sqrt6(\mu/S)\sqrt h$. There are at most $3S$ orbitals on the
other leg and each annihilated excitation has grade at least $S/2$.
For a pure pair creator apply this estimate to its adjoint and
add at most $\mu\sqrt{K/S}$. Indeed the pair commutator bounds
the squared creation norm by the squared annihilation norm plus
the Hilbert–Schmidt square of the pair matrix. For each $k$ that
matrix has at most $S$ entries, each at most $\mu/S$ in magnitude.
The particle and hole legs are distinct excitation species.

Sum the ten bounds over the dyadic shells by the triangle inequality.
Since $\sum_S\mu/S\le1/2$ and $\sum_S\sqrt{K/S}<1.71$, the
result is at most $13\sqrt h+18\mu$. Adding the nearby difference
and the auxiliary bound gives $34\sqrt h+98\mu$ per colour.
Diagonalize $T$, use Cauchy–Schwarz on its eigenvalues, then
the triangle inequality on the three grade bounds.
Since $98\sqrt3<180$, this proves (4).

## 3. Keeping the free excitation energy extensive

In units of $\omega$ the continuum Hamiltonian is
$$
 H/\omega=D+\frac{\lambda^2}{\pi^3}
 \sum_{k\ge1,A}\frac{J_k(T^A)^2-S_{m,k}^A}{k^2},\qquad
 S_{m,k}^A=\|J_k(T^A)f\|^2 .
 \tag{7}
$$
Separate a physical trial scale $J$ from the beginning of the
high tail $K$ by taking
$$
 J=\max(1,\lfloor\mu\rfloor,\lfloor\lambda/4\rfloor),
 \qquad K=1024J .
$$
Thus $\mu/K\le1/512$ and $\lambda/K\le1/128$.
Add back to (7) the scalar subtracted for $k<K$ and call the
shifted dimensionless operator $H'$. This keeps the low electric
squares positive. Its ground space is unchanged.

### Lower bound for the subtracted tail

For one generator write $a_k=\|A_k(T)\psi\|$.
By (3),
$$
 -\tfrac12\sqrt{\tau k}\,a_k
 \le \|J_k(T)\psi\|^2-\tau k/4
 \le a_k^2+\tfrac12\sqrt{\tau k}\,a_k .
 \tag{8}
$$
Expand the square and use $\|A_k^\dagger\psi\|=\sqrt{a_k^2+\tau k}$.
For the vacuum an improved bound is
$\|A_k(T) f\|^2\le6\tau\mu^2/k$. To see this, project the one-body
lowering shift from filled to empty massive orbitals. Split at
$s=k/2$ as above. On the first part the squared filled projection of
a signed orbital $s\ge k/2$ is $v_s^2$. On the rest the squared empty
projection of $t\le-k/2$ is $v_{|t|}^2$. Each part has Hilbert–Schmidt
square at most $\tau\sum_{s\ge k/2} v_s^2\le 3\tau\mu^2/(2k)$.
Use the triangle inequality.

For $d=\langle D\rangle_\psi$ apply (4) and Cauchy–Schwarz on
$K\le k<2K$, then on doubled bands. The sum of $k^{-3}$ on each
band is at most the inverse square of its first index. Thus the
lower bound in (8) costs at most $\tau(40\sqrt d+180\mu)/K$
after weighting by $k^{-2}$ and summing. The vacuum upper bound
costs at most $\tau(9\mu^2/K^2+\sqrt6\mu/K)$ by the integral
test. Since $\sum_A\operatorname{tr}[(T^A)^2]=4$,
$$
 \begin{aligned}
 \langle H'\rangle_\psi&\ge
 d-\frac{4\lambda^2}{\pi^3}
 \left(\frac{40\sqrt d+(180+\sqrt6)\mu}{K}
               +\frac{9\mu^2}{K^2}\right)\\
 &\ge d-0.041\lambda\sqrt d-0.046\lambda^2 .
 \end{aligned}
 \tag{9}
$$

### A reference sea with a smoothed low-momentum projector

When $J>1$ and $\mu<J$, use a trial sea with shell mass, in units of
$\omega$,
$$
 M(s)=\mu+J\,\varphi(|s|/J),\qquad
 \varphi(x)=\begin{cases}
 1 & 0\le x\le1,\\
 2-x & 1<x<2,\\
 0 & x\ge2 .
 \end{cases}
$$
Fill its negative orbitals for every colour. This changes only
$2J$ pairs of orbitals per colour and gives a neutral colour singlet.
Writing $E_s=\sqrt{s^2+\mu^2}$ and $E'_s=\sqrt{s^2+M(s)^2}$,
the exact expectation of $D$ per block per colour is
$$
 E_s-\frac{s^2+\mu M(s)}{E'_s}
 =\frac{(M(s)-\mu)^2-(E'_s-E_s)^2}{2E'_s}.
$$
Here $E'_s\ge J$ on the changed shells and
$\sum_{s>0}\varphi(s/J)^2=4J/3-1/(12J)$ by the half-integer
midpoint sum. The cost in $D$ is at most $2J^2\le\lambda^2/8$,
since the trial condition implies $J=\lfloor\lambda/4\rfloor$.
When $J=1$ or $\mu\ge J$ use the actual free sea, with zero cost in $D$.

To bound the electric cost for either sea write
$$
 n(s)=(u(s),v(s))=\frac{(s,M(s))}{\sqrt{s^2+M(s)^2}},
 \qquad P_-=(1-u+v\mathcal R)/2 ,
$$
where $\mathcal R$ reflects the signed label. For the actual sea
use $M(s)=\mu$. The functions $u,v$ in this projector are components
of a unit vector, distinct from the rotation coefficients of §1.
For the one-body cosine $C_k$ the colour-current variance is
$$
 S_k=\tau\|(1-P_-)C_k P_-\|_{\rm HS}^2
 =\tfrac\tau2\|[P_-,C_k]\|_{\rm HS}^2
 =\frac{\tau}{16}\sum_s |n(s+k)-n(s)|^2 .
 \tag{10}
$$
There is no mean since the colour generator is traceless.
Commute the reflection through the cosine. The two component
commutators in $[P_-,C_k]$ have entries equal up to sign to the
respective differences divided by four. They live on the two
ordinary shifts and the two reflected shifts. These supports are
disjoint since an intersection would require an integer orbital
index. Each difference occurs twice. At zero mass this gives $S_k=\tau k/4$.

For the trial profile $\int_{\mathbb R}|n'(s)|^2ds\le21/J$.
Indeed $|n'|=|M-sM'|/(s^2+M^2)$, bounded by $1/J$ in the centre,
$3/J$ on the taper, and $\mu/s^2$ on the tails. Integrating a
difference over length $k$, using Cauchy–Schwarz and summing gives
$S_k\le21\tau k^2/(16J)$. For the actual sea the same integral is
$\pi/(2\mu)$ when $\mu>0$. Both profiles traverse at most a
semicircle, including the jump at zero if $\mu=0$. Hence
$S_k\le\pi\tau k/8$ by bounding each squared difference by twice
its length and summing the variations.

The positive low sum for $k<J$ thus costs at most $21\tau/16$
per generator in either trial. Indeed, when the actual sea is used,
either this sum is empty or $\mu\ge J$. For $J\le k<K$ use the
semicircle bound at cost at most $(\pi\tau/8)(1+\log(K/J))$.
For the high sum, the two projectors differ on at most $4J$ signed
orbitals and have operator-norm difference at most one. Changing one
projector at a time gives
$$
 |\sqrt{S_{\rm trial,k}}-\sqrt{S_{m,k}}|\le4\sqrt{\tau J}.
$$
With the semicircle bound, the absolute cost of their difference
of squares for $k\ge K$ is at most $12\sqrt{\pi/2}\,\tau\sqrt{J/K}$
after weighting, since $\sum_{k\ge K}k^{-3/2}\le3/\sqrt K$.
Combining the estimates,
$$
 \inf H'\le\lambda^2
 \left[\frac18+\frac4{\pi^3}
      \left(\frac{21}{16}+\frac\pi8(1+\log 1024)
                  +\frac{12}{32}\sqrt{\pi/2}\right)\right]
 \le0.757\lambda^2 .
$$
At $d=\lambda^2$ the lower bound in (9) is $0.913\lambda^2$
and it increases thereafter. Hence $\langle D\rangle_\Omega
\le\lambda^2$, including the immediate zero-coupling case.
This proves (1).

A sharp low-shell switch could have produced an extra logarithm
in (10). Smoothing the switch permits a bound independent of
both the mass and the length. The trial sea changes only the
variational vector. The Hamiltonian and normal ordering in (7)
remain fixed.

## 4. Spectral concentration and a count of directions

For the unnormalized cosine density the
[one-time current identity](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/single-slice-density.md)
is
$$
 (H-e)R_k\Omega=q_k T_k\Omega .
$$
Here the mass commutes with the cosine, as does each electric
current. To see the domain statement at fixed length, the
[fixed-box sum-rule argument, §5](https://github.com/arivero/piongap/blob/70ea9d5/papers/fixed-box-continuum/paper.md#5-a-local-density-with-inelastic-spectral-weight)
first places $R_k\Omega$ in the form domain. On a finite occupation
vector $v$, $R_k v$ belongs to the free operator domain. Indeed the
opposite-energy matrix of the cosine has high entries
$O_{k,\mu}(|s|^{-2})$ from the difference of the two rotation angles,
with only boundedly many entries per shell. This follows by shifting
both signs together in a block away from the origin. Each
colour current commutes with $R_k$ on bounded excitation-number
spaces by the shift algebra and $\operatorname{tr} T^A=0$.
There the current products are defined since each factor increases
the number by at most two. Testing the electric squares on $v$
therefore permits moving $R_k$ to that side. Pass to the full
electric form by its fixed-box tail bound. In the free term
the one-body commutator is $q_k$ times the antisymmetric shift and
its vacuum diagonal is zero. Testing the ground-state equation on
$R_k v$ now gives the identity by form-core density. In particular
the right hand side is a Hilbert vector by (3) and (4).

Set $B=H-e$ for the remaining discussion. We obtain the exact
mean-square defect
$$
 \| (B/q_k-1)R_k\Omega\|^2=\|A_k\Omega\|^2.
 \tag{11}
$$
This compares the current and density in the same vector, and
so detects weight lost both above and below the target frequency.
By (1) and (4), for $D_*=40\lambda+180\mu$,
$$
 \sum_{K\le k<2K}\|A_k\Omega\|^2\le3D_*^2 .
 \tag{12}
$$

There is also a lower bound on the number of different states seen.
For $0<\delta<1$ let $P$ project $B$ onto
$[(1-\delta)q_K,2(1+\delta)q_K]$. Form the columns
$$
 V_k=\frac{A_k^\dagger\Omega}{\sqrt{3k}},\qquad
 W_k=\frac{2P R_k\Omega}{\sqrt{3k}},\qquad K\le k<2K.
$$
The Gram matrix of $V$ dominates the identity by (3). By (11)
the discarded part of $R_k\Omega$ has norm at most
$\|A_k\Omega\|/\delta$. Thus
$$
 \|W-V\|_{\rm HS}^2\le(1+2/\delta)^2 D_*^2/K=:d_K .
$$
On the kernel of $W$ the difference has norm at least one on
unit vectors. On the right singular subspace of $W$ for singular
values below $1/2$ its minimum norm is at least $1/2$. Consequently
$$
 \operatorname{rank}P\ge\operatorname{rank}W\ge K-d_K,
 \qquad \#\{j:\sigma_j(W)\ge1/2\}\ge K-4d_K .
 \tag{13}
$$
Choosing $K$ close to $QL/\pi$ at sufficiently large fixed $Q$
makes both counts proportional to $L$. These are state counts
including multiplicity. A single degenerate level can contribute
many directions.

## 5. Compact support in space and a spectral law

Let $\chi$ be real, even, smooth, of compact support and of
integral zero. Set $\widehat\chi(p)=\int_{\mathbb R}
e^{-ipu}\chi(u)\,du$. For any bounded real Lipschitz function
$\Phi$ on the nonnegative axis define
$$
 \mathcal S_\Phi=
 \frac{3}{2\pi^2}\int_0^\infty p|\widehat\chi(p)|^2\Phi(p)\,dp .
$$
The following bound measures the **mean absolute error** over
centres in the interior. Fix $0<\delta<1/2$ and let
$I_\delta=[\delta L,(1-\delta)L]$.
For $Q\ge m+g$, $Q>0$, $QL\ge1$ and $\delta QL$ large enough to
fit the profile,
$$
 \begin{aligned}
 &\frac1L\int_{I_\delta}
 \left|\langle R(f_y)\Omega,\Phi(B/Q)R(f_y)\Omega\rangle
             -\mathcal S_\Phi\right|\,dy\\
 &\hspace{15mm}\le C_{\chi,\Phi}
 \left(\frac{m+g}{Q}+\frac1{\delta QL}\right).
 \end{aligned}
 \tag{14}
$$
This identifies the limiting spectral measure at short distances
in the bulk, with $L$ allowed to grow first. It also gives (2) at
fixed physical resolution.

### Proof of (14)

Put $p_k=q_k/Q$, and define the coefficients for all $0\le y\le L$ by
$$
 f_k(y)=\frac{2}{QL}\widehat\chi(p_k)\cos(q_k y).
$$
On $I_\delta$ they are the cosine coefficients of $f_y$ and the
constant coefficient vanishes. Outside that interval they still give
a useful auxiliary sum for Parseval. Write, for real multipliers $w$,
$$
 Z_w(y)=\tfrac12\sum_{k>0} f_k(y)w(p_k)A_k,\qquad
 X_w(y)=(Z_w(y)+Z_w(y)^\dagger)\Omega .
$$
Thus $X_1(y)=R(f_y)\Omega$ in the interior. Rapid decay permits
the sums on the ground vector by (3), (11) and (12).

For $w=1,p,\Phi$ we have
$$
 \begin{aligned}
 \frac1L\int_0^L\|Z_w(y)\Omega\|^2dy
 &=\frac{1}{2(QL)^2}\sum_{k>0}|w(p_k)\widehat\chi(p_k)|^2
                      \|A_k\Omega\|^2\\
 &\le C_{\chi,w}\frac{(m+g)^2}{Q^2}.
 \end{aligned}
 \tag{15}
$$
Apply (12) in dyadic bands starting at $1,2,4,\ldots$. The sum
of the squared suprema of $w\widehat\chi$ on the corresponding
rescaled bands is bounded uniformly in the initial scale. At zero
use $\widehat\chi(p)=O(p^2)$ and at infinity use rapid decay.
By (3),
$$
 \|Z_w^\dagger\Omega\|^2
  =\|Z_w\Omega\|^2+\tfrac34\sum_k k f_k(y)^2 w(p_k)^2 .
$$
The second term is bounded uniformly for $QL\ge1$ by the
convergent Riemann sum. Consequently the mean squares of $X_1$
and $X_\Phi$ stay bounded.

Spectral calculus and (11) give
$$
 \|(\Phi(B/Q)-\Phi(p_k))R_k\Omega\|
 \le \operatorname{Lip}(\Phi)\,p_k\|A_k\Omega\|.
$$
Apply cosine orthogonality in $y$ again. By (15) with $w=p$,
the root mean square of $\Phi(B/Q)X_1-X_\Phi$ is at most
$C_{\chi,\Phi}(m+g)/Q$. In the quadratic measurement we can
therefore replace $\Phi(B/Q)X_1$ by $X_\Phi$ with the same order
of mean absolute error. Expand $\langle X_1,X_\Phi\rangle$.
Terms with an annihilator on the ground vector cost this same
order by Cauchy–Schwarz. Commuting the two remaining fields
by (3) leaves
$$
 \tfrac34\sum_k k f_k(y)^2\Phi(p_k)
 =\frac{3}{2\pi^2}\,a\sum_{k>0} p_k|\widehat\chi(p_k)|^2\Phi(p_k)
    (1+\cos(2\pi k y/L)),\qquad a=\frac{\pi}{QL}.
$$
The sampled function of $p$ has integrable variation. The constant
term differs from $\mathcal S_\Phi$ by $O_{\chi,\Phi}(a)$.
Summation by parts bounds the oscillatory part by
$C_{\chi,\Phi}a/|\sin(\pi y/L)|$, proving (14).

### Choosing a single packet

Take a nonzero real even $\varphi\in C_c^\infty(-1,1)$ and use
$$
 \chi(u)=-c_\eta\frac{d^2}{du^2}
               [\varphi(\eta u)\cos u],
 \qquad c_\eta>0\ \text{chosen so that }\mathcal S_1=1.
$$
Its transform is proportional to
$p^2[\widehat\varphi((p-1)/\eta)+\widehat\varphi((p+1)/\eta)]$.
By change of variable and rapid decay the probability measures
defining $\mathcal S$ converge to a point at $p=1$ as $\eta\to0$.
Choose a Lipschitz function $0\le\Phi\le1$ supported strictly
inside $[1-\varepsilon,1+\varepsilon]$ and equal to one near 1.
First choose $\eta$ with $\mathcal S_\Phi>1-\varepsilon/8$.
The support radius is now at most $1/(\eta Q)$.

Take $\delta=\varepsilon/4$. For sufficiently large fixed $Q$ and
then sufficiently large $L$, (14) for the functions $1$ and $\Phi$
makes the sum of their mean absolute errors less than
$\varepsilon^2/32$. By Markov's inequality, outside a set of
length at most $\varepsilon L/4$ in the interior, both errors
are below $\varepsilon/8$. Thus the total strength is within
$\varepsilon/8$ of one and the strength in the band is greater
than $1-\varepsilon/4$. Even after allowing for the removed
boundary strips, this proves (2) with strict room. No time evolution
is needed to define the source.

### Independent directions from disjoint intervals

In fact (13) has a local counterpart in the narrower band of (2).
For each $\varepsilon$ the packet and $Q$ can be chosen to give
at least $c_\varepsilon QL$ independent projected images from
**disjoint** supports. To see this impose (2) with tolerance
$\min(\varepsilon/4,10^{-3})$ and also require
$\|Z_1(y)\Omega\|\le1/32$. By (15) the extra exclusion can be made
smaller than $\varepsilon L/4$. Retain interior centres so that the
central term $\tfrac34\sum_k k f_k(y)^2$ is at least $0.95$.
There remains a set of length at least $(1-\varepsilon)L$.

Choose a maximal list of centres $y_i$ there separated by $D_0/Q$,
with $D_0>2/\eta$. Its length $n$ is at least
$(1-\varepsilon)QL/(2D_0)$ by the covering property. The columns
$V_i=Z_1(y_i)^\dagger\Omega$ have Gram matrix at least
$$
 C_{ij}=\tfrac34\sum_{k>0} k f_k(y_i)f_k(y_j).
$$
For $i\ne j$, $|C_{ij}|\le C_\chi/(Q|y_i-y_j|)^2$.
Indeed the product of cosines gives phases with arguments
$y_i-y_j$ and $y_i+y_j$. Both have distance at least $|y_i-y_j|$
from $2L\mathbb Z$. Extend $p|\widehat\chi(p)|^2$ by zero to
$p<0$. Its second derivative is integrable and its first derivative
is continuous at zero. Two summations by parts in the sampled
series give the bound, since the absolute sum of second differences
is at most $a$ times the integral of the absolute second derivative.
Increase $D_0$ so that the off-diagonal row sums are below $0.05$.
Then $C\ge0.9I$.

Let $P$ project onto the band in (2) and $W_i=P R(f_{y_i})\Omega$.
The norm of each difference $V_i-W_i$ is below $0.07$ by the
annihilator and leakage bounds. As in (13) the number of singular
values of $W$ below $1/2$ is bounded by
$n(0.07)^2/(\sqrt{0.9}-1/2)^2<n/10$. This gives the claim.

## 6. A uniform estimate in a thermal state

An extensive expectation bound suffices for the translated sources.
To obtain it without assuming a thermodynamic limit, (9) gives
$H'\ge D/2-0.047\lambda^2$ by completing the square. With the trial
upper bound,
$$
 B/\omega\ge D/2-\lambda^2.
$$
Write $s=\beta\omega$, $Z(s)=\operatorname{Tr}\exp(-s B/\omega)$
on neutral singlets. By the min–max principle and enlargement to
the full free Fock space,
$$
 \log Z(s/2)\le s\lambda^2/2+
   6\sum_{j\ge0}\log(1+e^{-s(j+1/2)/4})
 \le s\lambda^2/2+24/s.
$$
There are six excitations per positive shell. Convexity of
$\log Z$ and $Z(s)\ge1$ give
$(s/2)\langle B/\omega\rangle_\beta\le\log Z(s/2)$. Therefore
$$
 \boxed{\displaystyle
 \langle H_f\rangle_\beta/L\le4\pi g^2+96/(\pi\beta^2).}
 \tag{16}
$$

For a mixture of energy eigenvectors $v_j$ with probabilities $w_j$
write $\|X\|_\rho^2=\sum_j w_j\|Xv_j\|^2$. The spectral projection
of an insertion onto an interval $I$ replaces each column $Xv_j$
by $\mathbf1_I(H-E_j)Xv_j$. Equivalently, on the Hilbert space
of columns with this norm use the operator $\mathcal B$ acting by
$H-E_j$ on column $j$. This keeps both directions of a transition.
The current identity used in (11) holds separately on every
eigenvector by the [one-time sum rule, §2](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/single-slice-density.md).
Apply (4) before averaging. Then (12) in the column norm holds with
$D_*=40\sqrt{\langle D\rangle_\rho}+180\mu$.
All the Cauchy–Schwarz and Parseval estimates in (14) and (15)
apply in this same Hilbert space. In (14) use a bounded Lipschitz
test on the **whole real line** and replace $m+g$ by
$m+g+1/\beta$ using (16). The reference integral still runs only
over positive $p$. This proves (2) for the signed thermal
transition measure, with the same centring convention.

## 7. Any fixed physical profile

One can obtain a strictly positive band fraction without selecting
a high carrier momentum. Take any $Q>0$ and real nonzero
$\chi\in C_c^\infty(\mathbb R)$, writing the translated profile
as $f_y(x)=\chi(Q(x-y))$. This parametrization allows any fixed
physical shape. Write $M_j(X)$ for the moments of signed
transition energy of $X$ in the ground or Gibbs state. Thus
$M_0(X)=\|X\|_\rho^2$ and $M_2(X)=\|\mathcal B X\|_\rho^2$.
For the ground state use $1/\beta=0$ in estimates, with no
assumption about Gibbs selection among degenerate ground states.

Let $I$ be the centres at which the whole profile lies inside
the box. For $QL\ge1$ there are bounds
$$
 \frac1L\int_I M_0(R(f_y))\,dy\le C_0,\qquad
 \frac1L\int_I M_2(R(f_y))\,dy\le Q^2 C_2 ,
 \qquad C_j\le C_\chi\left[1+\frac{(m+g+1/\beta)^2}{Q^2}\right].
 \tag{17}
$$
The second bound uses the factor $p$ in (15). For the first
we must also allow $\widehat\chi(0)\ne0$.

To prove both bounds take $K=\lceil\max(1,\mu,QL)\rceil$.
The prefix $1\le k<K$ obeys (4) with $180K$ in place of $180\mu$.
Indeed split at $|s|=4K$, bound the two nearby sums by (5) at
cost $40K$ per colour, and retain the same distant-shell and
auxiliary estimates. Use (4) itself on bands starting at $2^j K$
for $j\ge0$. For a general real profile the coefficients are
$2\operatorname{Re}(e^{iq_k y}\widehat\chi(-p_k))/(QL)$, and
the constant term multiplies zero total charge. For an upper bound
integrate over the doubled interval in $y$, with the same auxiliary
continuation of the coefficients as in §5. Parseval for either
$w=1$ or $w=p$ gives
$$
 \frac1L\int_I \|Z_w(y)\|_\rho^2\,dy
 \le \frac{3(40\sqrt{\langle D\rangle_\rho}+180K)^2}{(QL)^2}
 \left(\sup_{p\ge0}|w\widehat\chi|^2+
 \sum_{j\ge0}\sup_{p\ge2^j\pi}|w\widehat\chi|^2\right).
$$
The bracket is finite by rapid decay. Use (3) for the corresponding
creator, whose extra squared norm is bounded by the Riemann sum in
§5 with $w^2$. The density is $Z_1^\dagger+Z_1$ and the commutator
divided by $Q$ is $Z_p^\dagger-Z_p$. Equations (1) and (16) now
give (17).

The [exact first moment and phase identity, Eqs. (1), (3) and (5)](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/single-slice-density.md)
give, with $R=R(f_y)$ and $U=\exp(iR)$,
$$
 \begin{aligned}
 a&=M_1(R)=M_1(U)=M_1(U^\dagger)
     =\frac{3Q}{2\pi}\int_{\mathbb R}|\chi'(u)|^2du>0,\\
 M_0(U)&=M_0(U^\dagger)=1,\qquad
 M_2(U)=M_2(U^\dagger)=M_2(R)+a^2.
 \end{aligned}
$$
In the continuum, acting on an eigenvector, the energy change
$U^\dagger H U-H$ is $i[H,R]+a$. The expectation of its commutator
part vanishes, giving the last equality. The normalization here is
quark number, three per baryon.

For a prescribed $0<\delta<1$ make the excluded boundary strips
shorter than $\delta L/2$. By (17), at least a fraction $1-\delta$
of all centres obey $M_0(R)\le v=4C_0/\delta$ and
$M_2(R)\le s=4Q^2 C_2/\delta$. For any positive measure of
signed energies with these moment bounds and first moment $a$,
$$
 \nu([a/(4v),4s/a])\ge a^2/(4s),\qquad
 \frac{\nu([a/(4v),4s/a])}{\nu(\mathbb R)}
       \ge a^2/(4sv).
 \tag{18}
$$
Indeed the lower and upper tails each contribute at most $a/4$
to the signed first moment. Negative energies only help that
inequality. Apply Cauchy–Schwarz on the remaining interval.
For either phase replace $(v,s)$ by $(1,s+a^2)$. Their averaged
measure is the sum of those of $\cos R$ and $\sin R$, so at least
one of the two real components has at least the indicated fraction
after normalization. The choice may depend on the centre. This is
a bound for any prescribed large fraction of centres with constants
depending on that fraction.

## 8. A bounded real function with high concentration

We give a quantitative reason why a bounded signal survives.
Fix $t>0$, denote $R=R(f_y)$, $Z=Z_1(y)$, $a=\|Z\|_\rho$,
and put $S=\tfrac34\sum_k k f_k(y)^2$. The state can be a
ground vector or the Gibbs state. By (3),
$R=Z+Z^\dagger$ and $[Z,R]=S$. For $h(t)=\langle e^{itR}\rangle_\rho$
this gives
$$
 |h'(t)+t S h(t)|\le2a,\qquad
 |h(t)-e^{-St^2/2}|\le2t a .
 \tag{19}
$$
Indeed, commute $Z$ through the exponential in the derivative.
The term $[Z,e^{itR}]=itS e^{itR}$ gives the left side, leaving
one annihilator on either the initial ket or the initial bra.
Integration gives the second inequality. The commutator holds
weakly first on bounded excitation-number vectors. These vectors
are analytic for the smeared quadrature since it changes the
number by at most two and has norm $O(n+1)$ through number $n$.
One can expand near zero and continue along the real axis in
matrix elements. Approximation in the free form norm gives the
weak identity on each initial eigenvector, and (16) controls
the average.

In particular for $Y=\sin(tR)$,
$$
 \|Y\|_\rho^2=(1-\operatorname{Re}h(2t))/2,\qquad
 \langle RY\rangle_\rho=-\operatorname{Re} h'(t).
$$
By the oscillatory estimate in §5, $S$ can be made uniformly
close to one in the interior. By (15), $a$ can be made small
outside an arbitrarily small fraction of centres. These estimates
can be imposed together with arbitrarily small density leakage
outside the desired band $I$, by using a stricter tolerance in
(2). If $P_I$ denotes the projection in the Hilbert space of
columns, then
$$
 \|R\|_\rho\|P_I Y\|_\rho\ge
 |\langle RY\rangle_\rho|-\|(1-P_I)R\|_\rho\|Y\|_\rho .
$$
For any prescribed positive accuracy, the total squared norm
of $Y$ can thus be made as close as desired to
$(1-e^{-2t^2})/2$, and the fraction in the positive band bounded
from below to that accuracy by
$$
 \frac{t^2e^{-t^2}}{(1-e^{-2t^2})/2}=\frac{t^2}{\sinh(t^2)} .
 \tag{20}
$$
Here $Q$ can be chosen finite and fixed as $L$ grows. Smaller
$t$ improves the fraction while decreasing the unnormalized
signal. In particular a request for any fixed fraction below
one permits fixed $t>0$ with strictly positive total strength.
Subtracting the mean changes only zero-energy weight.

## 9. Back to the staggered chain

Sample the profile on site centres $x_j=L(j-1/2)/N$ and sum the
on-site quark numbers with the same massive free-sea subtraction.
At fixed $L,Q$ the [fixed-box convergence of the density vectors](https://github.com/arivero/piongap/blob/70ea9d5/papers/fixed-box-continuum/real-time-density.md)
applies along each subsequence for which embedded unit ground
vectors converge. Every sequence has such a subsequence by
compactness. For clarity, strong convergence in the free form norm
follows by testing the shifted coercive form on the difference of a
ground vector and a fixed finite occupation approximation to its
limit. The eigenvalue equation handles the mixed term, and the
forms converge on the core. The uniform fixed-mode current bound
then gives convergence of each density image.

This also holds for the full compact profile. Up to mode $N-1$
the tail of the cosine series is uniformly summable using the
fixed-box bounds $C_{L,m,g}(1+\sqrt k+\sqrt{\log(2k)})$ on the
density vectors. Beyond that index the operator norm of the
sampled sum is at most $6N\sum_{k\ge N}|f_k(y)|$, which vanishes
faster than any inverse power of $N$. The estimates are uniform
in the interior centres. For the energy selection use the continuous
bump just constructed and norm resolvent convergence, so no
assumption about a level lying exactly at a band edge is necessary.
For the general profiles in §7 the constant mode again drops out.
To transfer (18), first request a smaller excluded fraction in the
continuum and take a continuous bump equal to one on the indicated
band and zero outside a slightly larger strictly positive band.
Allow a strict margin in the lower bound. For bounded functions
$\sin(tR_N)$ and $\exp(iR_N)$ the strong convergence of the
unitaries on these vectors is proved in the [bounded-source
calculation](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/single-slice-density.md).
At fixed $\beta,L$ the same paper bounds the thermal trace tails
uniformly on the fine meshes. Truncate first to finitely many
converging spectral clusters, pass the density or bounded-source
measurements to the limit there, then restore the tails. The
profile bounds above are uniform in $y$, so dominated convergence
applies to the centre averages. Passing the mean errors for the
total strength and the continuous interior band test to the
limit proves the mesh claims by contradiction.

The small parameter for (2) is the inverse physical
momentum relative to $m,g$. Resolution of a low meson or control
of a joint continuum and thermodynamic limit would require further
estimates.

## 10. Static inelastic strength and a single fixed probe

We use the exact first moment to answer two questions raised in [PionGap 16](https://github.com/arivero/piongap/issues/16). How can one remove an entire interacting ground space from a one-time measurement? If widening profiles reveal arbitrarily small positive energies, can one fixed profile also see them? For the second question we specify a translation-averaged bulk limit and an order of limits. A low-energy signal occurring only at a moving wall need not survive it.

### The fixed-box identity and its independent proof

Let $P_g$ project onto the whole ground space, choose any unit ground vector $\Omega$, and put $H'=H-e$. For a real spatial test $f$, let $\mu_{L,f}$ be the positive-energy spectral measure of $R(f)\Omega$ and put
$$
 W_{L,f}=\|(1-P_g)R(f)\Omega\|^2,\qquad
 A_f=\frac3{2\pi}\int |f'|^2 .
$$
The exact first moment is $A_f$ by the [one-time sum rule](single-slice-density.md#3-a-sum-rule-independent-of-the-state). The independent issue proof uses the sine index $j/(N+1)$ for the mesh cosine. For each fixed harmonic $k$ it gives shifts by $\pm k$ with reflections within the same side of the sea for $N>2k$. In the massless basis the hopping is diagonal, so the pair block of its commutator with the cosine has rank $O(k)$ per colour. The bond row sum is bounded at fixed $k,L$. Replacing the projectors by the massive ones adds at most twice that bound times the Hilbert–Schmidt projector difference. These facts give the stated uniform second moment on a converging ground cluster. The small norm difference between the two spatial samplings controls the *density* on a free-form ball. It need not control a commutator multiplied by the inverse spacing. The sine-index argument estimates the latter directly. The second moment makes the first-moment tail above $M$ at most $M_2/M$, justifying passage to the limit at fixed $L$. This verifies the two delicate steps of the alternative proof, with the same coefficient for all ground vectors.

Use the current vector $j_f=[H,R(f)]\Omega$ of [equations (3)–(4)](single-slice-density.md) and $C_j(t)=\langle j_f,e^{-tH'}j_f\rangle$. On a mesh $j_f$ is a linear combination of opposite orientations on single bonds. Then
$$
 \begin{split}
 I_{L,f}(T)&=\int_0^T t C_j(t)\,dt
   =\int_{\omega>0}[1-(1+T\omega)e^{-T\omega}]d\mu_{L,f}(\omega),\\
 I_{L,f}(T)&\uparrow W_{L,f}.
 \end{split}                                                     \tag{21}
$$
This follows by integrating the measure $\omega^2d\mu_{L,f}$. It removes every zero-energy matrix element, even when centering by a single expectation would leave a degenerate partner. If the neutral gap is at least $b>0$, the unmeasured part is at most $(1+bT)e^{-bT} A_f/b$. For example, the [unit-coupling bound](unit-coupling-box-sweep.md) allows $b=0.907$ at $L=8,m=2$. There is no such certified number from that table at $m=1/4$.

### Two mass choices as the walls recede

Normalize a nonnegative smooth window $w$ supported in $(0,1)$ by $\int w=1$. At each $L$ average over $y$ with weight $w(y/L)/L$, denoting this by a bar. Write $f_y(x)=f(x-y)$ and first keep $f(x)=\chi(Qx)$ fixed with $Q>0$. For large $L$ the profile lies inside the interval throughout the window. Put $a_\chi=3\|\chi'\|_2^2/(2\pi)$ so $A_f=Q a_\chi$. With $C=\|w\|_\infty C_\chi$ from (17), define
$$
 B_2=C(1+9/Q^2),\qquad B_{1/4}=C\left(1+\frac{25}{16Q^2}\right).
$$
At $g=1$, for **each** of $m=2,1/4$ we obtain
$$
 \frac{a_\chi^2}{B_m}\le\overline W_{L,f}\le B_m,\qquad
 0\le \overline W_{L,f}-\overline I_{L,f}(T)
 \le B_m .
 \tag{22}
$$
Indeed $A_f^2\le\overline W_{L,f}\,\overline M_2$ by Cauchy–Schwarz after removing the full ground space, and $\overline M_2\le Q^2 B_m$. The upper bound follows from (17). These are length-uniform for each fixed profile scale. They allow more than one limit as the volume grows. The lower bound weakens for widening probes.

There is also a one-link consequence. At a centre with $M_0\le v,M_2\le s$ as in (18), set $I=[A_f/(4v),4s/A_f]$. At least $A_f/2$ of the first moment lies in $I$. Thus
$$
 \frac{\|\mathbf1_I(H')j_f\|^2}{\|j_f\|^2}
       \ge\frac{A_f^2}{4vs}.
$$
Use Cauchy–Schwarz on $I$ and divide by $M_2$. With open endpoints slightly enlarged and a strict decrease of the bound, the [commutator convergence](single-slice-density.md#passing-the-commutator-to-the-continuum) transfers this to sufficiently fine meshes at fixed $L$ by the compactness argument of Section 9. This certifies a visible direction, without specifying the interval $[0,7.4)$ or proving a worst overlap for the full band.

### Every compact density sees the same positive energy support in a bulk limit

Take increasing $L$ *after* the continuum limit in each box. The next assertion concerns the positively weighted energy law in this average. We do not assume boosts, an infinite-volume vacuum construction, or a gap. There is a common subsequence and a measurable family of probability measures $\rho_p$ on $(0,\infty)$ such that for every compact smooth real $f$, with $\widehat f(p)=\int e^{-ipx} f(x)\,dx$,
$$
 \lim_L \int h(\omega)\,\omega\, d\overline\mu_{L,f}(\omega)
 =\frac3{2\pi}\int
       p^2|\widehat f(p)|^2
       \left[\int h(\omega)d\rho_p(\omega)\right]\frac{dp}{2\pi}
 \tag{23}
$$
for continuous $h$ vanishing at zero and infinity, and also for $h=1$. The subsequence, and possibly the measures, may depend on the ground vectors, mass and averaging window.

To prove this, polarize the real quadratic forms on the left and complexify the resulting real symmetric forms. For $0\le h\le1$ they lie between zero and $3\|f'\|_2^2/(2\pi)$. The upper form is attained by $h=1$. Each finite list of profiles fits in the box for all sufficiently large $L$. Use a countable dense family of compact smooth profiles in derivative norm and of tests in $C_0((0,\infty))$ in supremum norm, and take a diagonal subsequence. The bound extends the limits uniquely to both completions. Derivatives of compact smooth functions are dense in $L^2(\mathbb R)$ since an orthogonal vector would be constant.

A common fixed translation of the profiles changes the averaging window by a shift of order $1/L$ in its argument. Both supports lie inside the box for large $L$. The unaveraged first moment is exactly $A_f$ at every such centre, so the difference of the quadratic forms is at most $\|h\|_\infty A_f$ times the $L^1$ distance of the two rescaled windows. This goes to zero. On the derivative space the limiting positive operators therefore commute with all translations. Fourier transformation makes them multiplication by functions $b_h(p)$ with $0\le b_h\le1$ for $0\le h\le1$. Use a countable dense rational lattice of tests to choose representatives simultaneously off one null set. Positivity, linearity and the norm bound then give by Riesz representation $b_h(p)=\int h\,d\rho_p$ with $\rho_p$ a subprobability. The real polarization chooses the symmetric momentum representation.

The first-moment weight below $\epsilon$ is at most $\epsilon B_m$, and above $M$ at most $Q^2 B_m/M$, for each fixed test profile. Continuous interior cutoffs increasing to one thus recover the full first moment, so the subprobabilities have unit mass almost everywhere. This proves (23). The lower and upper bounds in (22) persist for the positive-energy bulk strength
$$
 W_f^+=\lim_{T\to\infty}\lim_L\overline I_{L,f}(T)
   =\frac3{2\pi}\int p^2|\widehat f(p)|^2
                  \int\frac{d\rho_p(\omega)}{\omega}\,\frac{dp}{2\pi}.
 \tag{24}
$$
Use (23) with $h=[1-(1+T\omega)e^{-T\omega}]/\omega$, then monotone convergence. For the lower bound apply Cauchy–Schwarz in the limiting measure, whose second moment is bounded by the same upper bound by truncation. An atom arriving at zero from positive energies in the volume limit would be absent from (24). Consequently the reversed limits in (24) are not assumed equal.

For a nonzero compact $f$, its Fourier transform is entire and its real zeros have Lebesgue measure zero. On every positive energy interval (23) therefore gives zero weight for this $f$ exactly when the interval has zero $\rho_p$ weight for almost every $p$. Thus **every nonzero smooth compact density has the same positive energy support** in that limit. The current has the same support since the multiplier $\omega^2$ is strictly positive there. This is a statement about support, not comparable residues.

In particular, take a fixed nonzero $\chi$ and $f_R(x)=\chi(x/R)$. If $\sup_{R\ge1} R W_{f_R}^+=\infty$ in one such limit, no positive density threshold $b$ is possible since it would imply $R W_{f_R}^+\le a_\chi/b$. By (23), **one fixed compact profile**, with support chosen before increasing $R$, would then see arbitrarily low positive energy. A divergence along a simultaneous sequence of moving finite-box probes does not suffice. Neither divergence for the two massive theories nor a lower bound on their full neutral gap is established. The massless charge tower supplies the control with dispersion $\omega=|p|$, for which $W_{f_R}^+$ is independent of $R$.
