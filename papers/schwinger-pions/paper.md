---
title: "A pion theory through a closing mass gap"
subtitle: "Exact field matching and three thresholds in two-dimensional electrodynamics"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

At what energy does an autonomous pion theory cease to describe
the states of a quark theory? We give a continuum example with two
independently variable masses. Two massless Dirac flavours on an
interval couple to the sum current and, optionally, the difference
current. Bosonization gives a singlet of mass $M$ and a relative
field of mass $\mu$. Below the first singlet energy the relative
field alone reproduces every state and every projected pion
insertion. This interval of agreement survives $\mu\to0$ at fixed
$M$. The physical mass gap then vanishes in large volume.

The microscopic pion densities have a larger cyclic space than
the relative field alone. We determine it on the interval for
$M>0$. It contains exactly the states of even singlet occupation.
In the bulk a single neutral pion correlator first detects the
omitted field at $2M+\mu$. A pair detects it at $2M$. We calculate
the convergence radius of the singlet contribution to a source
kernel. At the opposite endpoint $M=0$ with $\mu>0$, a single
pion still has an exponential threshold, while a pair has a
calculable inverse fourth power tail.

## 1. Two ways to close a gap

The quarks in this example are two Dirac species $u,d$ in $1+1$
dimensions. There is no non-Abelian colour. Couple a Maxwell field
with strength $e$ to $j_u+j_d$ and a second with strength $h$ to
$j_u-j_d$. Both gauge fields have kinetic term $-F^2/4$.
An absent coupling means the corresponding gauge field is omitted.
We use nonnegative $e,h$ and define
$$
          M=\sqrt{2/\pi}\,e,\qquad
          \mu=\sqrt{2/\pi}\,h,\qquad \alpha=\sqrt{2\pi}.
          \tag{1}
$$
Neither is a bare fermion mass. The full two-field model has
charge vectors $(1,1)$ and $(1,-1)$ under $U(1)\times U(1)$.
Specify zero exterior electric fields, no background angle,
reflecting fermions and no external lines. These data fix the
electric branch. We make no equivalence claim between different
global quotients or flux sectors on a circle.

For $h=0$ the relative flavour charge is global. The pion sources
are the pseudoscalar triplet. For $h>0$ only its diagonal component
is electrically neutral. We compare the same sector of vanishing
individual quark numbers when varying $h$. We also treat the
additional flavour sectors at $h=0$. The name “pion” refers to
the relative pseudoscalar channel. At zero mass there need not be
a one-particle pole in that density.

**Background.** The boson masses and the free-field solution are
standard. See [Schwinger](https://doi.org/10.1103/PhysRev.128.2425),
the general diagonal charge matrix and bilinear correlators of
[Georgi, Eqs. (1)–(13) and subsequent bosonization](https://arxiv.org/pdf/2310.13823),
the [Dirichlet interval in Okuda, Section II](https://arxiv.org/pdf/2210.00297#page=3),
and the [two-flavour singlet and level-one flavour theory in
Cuomo et al., Section 4](https://arxiv.org/pdf/2605.08042#page=12).
The interval choice below specifies the fermion boundary phases
directly. A staggered regulator can induce additional wall charge.
Our questions are which states the pion operators generate, what
a one-field truncation preserves, and which threshold controls
its local expansion. We derive these consequences from the
normalizations below.

## 2. A unitary comparison on the interval

### The quark space

Put $\omega=\pi/L$, $k_n=n\omega$ and
$\Omega_{m,n}=\sqrt{k_n^2+m^2}$ for $n\ge1$. In spatial axial gauge
fold each fermion to one chiral field on a circle of length $2L$,
$$
 \chi_f(x)=\frac{1}{\sqrt{2L}}\sum_{s\in\mathbb Z+1/2}
                c_{f,s}e^{is\omega x},\qquad
 \psi_{f,R}(x)=\chi_f(x),\qquad \psi_{f,L}(x)=i\chi_f(-x).
 \tag{2}
$$
There is zero normal current at both ends. The phases relating
left and right are $i$ and $-i$ at $0$ and $L$. Fill all negative
orbitals of each flavour. Normal order the charge and massless
free energy with respect to this sea. Write
$$
 J_{f,n}=\sum_s :c_{f,s-n}^\dagger c_{f,s}:,\quad
 q_f=J_{f,0},\quad
 [J_{f,n},J_{g,m}]=n\delta_{fg}\delta_{n+m,0}.
$$
The last identity follows by counting the $n>0$ sea crossings.
At fixed integer $q_f$ a shifted sea has energy $\omega q_f^2/2$.
The raising currents generate an orthogonal oscillator basis
after normalization. They exhaust the sector because the ordered
displacements of occupied half-integers relative to that sea
are partitions, with the same count at each grade as the oscillator
monomials. This supplies a unitary, including multiplicities.

The subtracted number density and its primitive are
$$
 \begin{split}
 j_f^0(x)&=\frac1L\left(q_f+\sum_{n>0}\cos k_nx
                       (J_{f,n}+J_{f,-n})\right),\\
 \phi_f(x)&=\sqrt\pi\int_0^x j_f^0(y)\,dy
   =\sqrt\pi\,q_f\,x/L+
      \sum_{n>0}\frac{\sin k_n x}{\sqrt{L k_n}}
                      (a_{f,n}+a_{f,n}^\dagger),\qquad
 a_{f,n}=J_{f,n}/\sqrt n .
 \end{split}                                                     \tag{3}
$$
Use these as smeared distributions. The oscillator position and
momentum with frequency $k_n$ give the usual free scalar energy.
The linear part contributes $\omega q_f^2/2$.

### Gauss's law and the two scalar Hamiltonians

Define
$$
       \eta=(\phi_u+\phi_d)/\sqrt2,\qquad
       \varphi=(\phi_u-\phi_d)/\sqrt2 .
$$
Gauss's law fixes the two electric fields, up to orientation,
to $M\eta$ and $\mu\varphi$. The electric energy
$\tfrac12\int(E_+^2+E_-^2)dx$ thus adds the two scalar mass terms.
At $M>0$ the exterior condition fixes $q_u+q_d=0$, so write
$(q_u,q_d)=(r,-r)$. At $\mu>0$ it also fixes $r=0$.
There is no independent gauge oscillator on this interval.

Only the zero-slope directions acquire masses. Rotating the two
oscillators at each $n$ and changing their frequencies diagonalizes
the full Hamiltonian. This is a unitary operation at each fixed
$L$. The coefficient of the creation term in a frequency change
is
$$
    \frac12\left(\sqrt{\Omega_{m,n}/k_n}
                      -\sqrt{k_n/\Omega_{m,n}}\right)=O(n^{-2}).
$$
For example the products of the normalized one-mode squeezed
vacua are Cauchy by summability of the squares, and the same holds
on a dense set with finitely many excitations, in both directions.
For a precise energy prescription first retain the electric squares
through mode $N$ and subtract the resulting ground energy. The
unitaries converge strongly as just described. The diagonal
Hamiltonians converge on finite occupations and their heat
operators converge strongly by boundedness. Equivalently normal
ordering the added squares in the original sea leaves a summable
vacuum adjustment, since
$\Omega_{m,n}-k_n-m^2/(2k_n)=O(n^{-3})$.
This defines the subtracted axial-gauge continuum Hamiltonian.

With $b_n$ the relative and $d_n$ the singlet oscillators of the
new frequencies, the result is
$$
 \begin{split}
 \mathcal H_q &\simeq\mathcal H_\pi\otimes\mathcal F_\eta,\\
 H_q&=H_\pi\otimes1+1\otimes H_\eta,\\
 H_\pi&=\omega r^2+\sum_{n>0}\Omega_{\mu,n}b_n^\dagger b_n,\qquad
 H_\eta=\sum_{n>0}\Omega_{M,n}d_n^\dagger d_n .
 \end{split}                                                     \tag{4}
$$
Take the direct sum over $r\in\mathbb Z$ for the full $h=0$
theory, or just $r=0$ for the common sector. The independent
pion model is the field with action
$$
 \frac12\int dt\,dx\,\big((\partial_t\varphi)^2-
                       (\partial_x\varphi)^2-\mu^2\varphi^2\big)
$$
and Dirichlet values $0,\sqrt{2\pi}\,r$. The nonzero sectors are
allowed only at $\mu=0$, where they implement the compact
flavour coordinate. There are not three independent free pion
oscillators.

**First threshold.** Embed this model by
$Jv=v\otimes|0_\eta\rangle$. Write $S_*(H)=1_{[0,E_*)}(H)$.
It follows directly from (4) that
$$
    S_*(H_q)=J S_*(H_\pi)J^\dagger
       \quad\Longleftrightarrow\quad E_*\le\Omega_{M,1}.
       \tag{5}
$$
For any larger strict window the state $d_1^\dagger\Omega$ is
missing. The first excitation of the full theory is
$\min(\Omega_{\mu,1},\Omega_{M,1})$. At $h=0$ the two additional
charged ground states $r=\pm1$ have the same energy as the
first relative oscillator. In large volume the gap tends to
$\min(\mu,M)$. At fixed $E_*<M$ there is no loss of coverage
when this gap closes through $\mu\downarrow0$. Conversely
at $\mu>0$ one may lower $M$ through a chosen threshold while
the global gap stays positive.

As a second calibration, take just one massless unit-charge
flavour with no exterior flux. The same derivation fixes $q=0$
and gives **one** scalar of mass $e/\sqrt\pi$. Its electric
field is linear in that scalar. The singlet pseudoscalar itself
has a sine vertex whose wall limit recovers all oscillator modes
as in Section 4. In that case the one-boson theory with all
occupations describes the whole interval at all energies.
The single species gives an anomalous singlet.

## 3. Matching the pseudoscalar fields

It matters which scalar operator replaces a quark density. Put
$\vartheta=\pi x/L$ for $0<x<L$ and
$$
 D_m(x)=\sum_{n>0}\frac{\sin^2 k_n x}{L}
             \left(\frac1{k_n}-\frac1{\Omega_{m,n}}\right),
 \qquad
 Z(x)=\frac{\exp(\pi D_M(x)+\pi D_\mu(x))}{L\sin\vartheta}.
 \tag{6}
$$
The differences converge absolutely and vanish at either wall.
Write colons henceforth for Wick ordering at the **actual**
oscillator frequencies. For the physical field in a sector use
$\varphi=\sqrt{2\pi}\,r x/L$ plus its oscillator part, and use
zero slope for $\eta$. With $\gamma^0=\sigma_1$ and
$\gamma_5=\sigma_3$ on $(R,L)$ define $P_f=\bar\psi_f i\gamma_5\psi_f$.
The neutral density and the singlet are
$$
 \begin{split}
 P^3=P_u-P_d &= Z(x):\cos(\alpha\eta):\, :\sin(\alpha\varphi):,\\
 P^0=P_u+P_d &= Z(x):\sin(\alpha\eta):\, :\cos(\alpha\varphi): .
 \end{split}                                                     \tag{7}
$$
The coefficient is fixed by (2), with no fit to a pole.

Here is a mode derivation. At zero gauge couplings put
$O_f=\psi_{f,R}^\dagger(x)\psi_{f,L}(x)$. Its commutator with
$J_{f,n}$ equals $-2i\sin(n\vartheta)O_f$. The Abel sum of its
expectation in the shifted sea is
$-e^{-2iq_f\vartheta}/(4L\sin\vartheta)$. This follows by summing
the geometric series in the occupied half-integers with the
factor $i$ from (2). The oscillator commutators and the vacuum
element determine every matrix element by induction in the two
grades. They give
$$
       O_f=-\frac{1}{4L\sin\vartheta}
                    :e^{-2i\sqrt\pi\,\phi_f}:_{\rm free}.
$$
Use $P_f=i(O_f^\dagger-O_f)$ and change Wick ordering. A vertex
of coefficient $\alpha$ in either rotated field acquires the
factor $\exp(\alpha^2 D_m/2)$, proving (7).

At $h=0$ the two other triplet directions can be written
$P^+=\bar\psi_u i\gamma_5\psi_d$ and $P^-=(P^+)^\dagger$.
Let $S_+$ raise $r$ by one, fixing the phases of successive
shifted seas by the positive transition. Then
$$
 \begin{split}
 P^+(x)&= L^{-1}e^{\pi D_M(x)}:\cos(\alpha\eta(x)):\, V_+(x),\\
 V_+(x)&=S_+\exp\left(\sum_{n>0}v_n b_n^\dagger\right)
                    \exp\left(-\sum_{n>0}v_n b_n\right),
 \qquad v_n=\sqrt{2/n}\cos(n\vartheta).
 \end{split}                                                     \tag{8}
$$
Indeed the two terms in (2) give
$\chi_u^\dagger(x)\chi_d(-x)+\chi_u^\dagger(-x)\chi_d(x)$.
Their normalized sum-current commutators have opposite sine
coefficients. The difference-current commutators have the same
cosine coefficient. The filled levels involved in the two
shifted-sea matrix elements are $r+1/2$ and $-r-1/2$, so both
phases are one and each coefficient is $1/(2L)$. The same
induction proves (8). This formula would change the gauged
relative charge at $h>0$ and is excluded there.

We use the fields between finite-energy vectors or with positive
heat intervals on both sides. These statements have a direct
cutoff interpretation. At a finite oscillator cutoff commute the
two heat factors through the creation and annihilation exponentials
until part of each heat factor is left in the middle. This
multiplies their coefficients, at worst $O(n^{-1/2})$, by
$e^{-\epsilon\Omega_{m,n}}$ for some $\epsilon>0$. They then
converge in the one-particle norm. The remaining heat in between
makes the products bounded. For example
the norm of $(a^\dagger(f))^j$ on the $l$-particle subspace is bounded
by $\|f\|^j\sqrt{(l+j)!/l!}$, and the factor $e^{-s l}$ for
$s>0$ makes the exponential series norm convergent after division
by $j!$. This follows also by summing
$\sum_l e^{-2sl}\binom{l+j}{j}=(1-e^{-2s})^{-j-1}$.
The winding shifts are bounded and the slope phases have unit
modulus. This gives limits for the ordered heat-separated products.
It avoids assigning a Hilbert-space vector to a point field at
sharp time.

### What the one-field theory predicts

In (5) take the vacuum matrix element in the singlet factor
of **each insertion separately**. The cosine in (7) and (8)
becomes one and the sine becomes zero. Thus in the stated window
the pion action of Section 2, with operators $Z(x):\sin(\alpha\varphi):$
and the relative vertex in (8) with its coefficient, matches
every matrix element. Products with the band projector between
successive fields match as well. This is a unitary identification
of the band with its dynamics and specified operators.

There is a different exact prescription for products **without**
intermediate projectors. For $r$ triplet insertions at separated
Euclidean points $z_j=(x_j,t_j)$ multiply the relative-field
answer by
$$
  2^{-r}\!\sum_{\epsilon_j=\pm1}
    \exp\left[-\alpha^2\sum_{i<j}\epsilon_i\epsilon_j
                           G_M(z_i,z_j)\right],
 \qquad
 G_m(z_i,z_j)=\sum_{n>0}\frac{\sin k_n x_i\sin k_n x_j}
                         {L\Omega_{m,n}}e^{-|t_i-t_j|\Omega_{m,n}} .
 \tag{9}
$$
This is Wick's formula for the singlet cosines. It couples different
insertions even when both external states have singlet vacuum.
Equating a projected product with the product of the projections
would incorrectly discard (9).

## 4. Which states do products of pion densities generate?

Take $M>0$. Use $P^3$ for the common sector $r=0$, or all three
components for the full $h=0$ space. Let $\mathcal K$ be the
closed span from the vacuum of finite products with positive heat
intervals. Equivalently use the bounded operators
$e^{-sH_q}P(x)e^{-tH_q}$, $s,t>0$, together with heat evolution.
Here $P$ denotes an allowed pion component. Adjoint closure is
understood.

**Theorem.** With no restrictions on $L>0$ or on resonances among
the frequencies,
$$
       \mathcal K=\mathcal H_\pi\otimes\mathcal F_{\eta,\mathrm{even}},
       \qquad
       \mathcal F_{\eta,\mathrm{even}}
       =\{v:(-1)^{\sum d_n^\dagger d_n}v=v\}.
 \tag{10}
$$
Including $P^0$ gives the entire space. Thus (5) for the *generated*
space instead of the full space has the exact larger threshold
$2\Omega_{M,1}$.

The even selection is immediate from (7)–(8). To prove exhaustion,
let $X$ be the orthogonal projection onto $\mathcal K$. It
commutes with heat evolution and reduces every heat-separated
insertion. Hence it preserves every finite-dimensional energy
space and commutes with the matrices of each field between any
two energies. In the following argument statements about point
operators always have this matrix meaning.

### First recover the relative field

At the left wall (6) gives $xZ(x)\to1/\pi$. Formula (7) gives
$$
                \lim_{x\downarrow0}P^3(x)
                           =\frac{\alpha}{\pi}\partial_x\varphi(0).
 \tag{11}
$$
For finite energy entries the Taylor expansion of a Wick exponential
uses only finitely many labelled modes and powers. In the time
translate of the boundary derivative each $b_n,b_n^\dagger$ has
a nonzero coefficient at its own frequency
$\mp\Omega_{\mu,n}$. Its zero-frequency part is proportional
to $r$. Distinct frequencies can be separated between finite
energy vectors, even when total energies of multiparticle states
coincide. Consequently $X$ commutes with the relative oscillators
and with $r$. It acts as identity on each relative oscillator
factor times a singlet projection $X_r$. This follows by first
commuting with all the annihilators on the oscillator vacuum
and then with the creators on all finite occupations.

When the charged components are present the wall value of (8)
has matrix element $1/L$ between successive relative oscillator
vacua, times identity on the singlet factor. Hence all $X_r$
agree. This also shows directly how to generate the relative
theory **within** a projected band of (5). Step through successive
winding vacua in order of increasing $r^2$, using the charged
wall matrix between the corresponding energies. The target
energy in the new winding sector is its minimum, so no additional
oscillators occur. Then add the desired relative oscillators
one at a time by their positive frequency steps. All partial
energies stay inside the band.

### Recovering all singlet pairs

We now have $X=1\otimes Y$ with $[Y,H_\eta]=0$. Take the
relative vacuum to one-$b_1$ matrix element of (7) in the $r=0$
sector. Its relative coefficient is nonzero for every interior
$x$. Thus $Y$ commutes with all matrices of
$:\cos(\alpha\eta(x)):$ and their time translates. The coefficient
of $x^2$ at the wall shows that it commutes with
$$
      Q(t)=:K(t)^2:,\qquad
      K(t)=\partial_x\eta(0,t)
          =\sum_{n>0}\frac{k_n}{\sqrt{L\Omega_{M,n}}}
                (d_ne^{-i\Omega_{M,n}t}+d_n^\dagger e^{i\Omega_{M,n}t}).
 \tag{12}
$$
There can be coincidences of *sums* of frequencies in $Q(t)$.
The following two-time argument avoids any assumption excluding
such coincidences.

For $0<t-s<2L$ the scalar commutator is
$$
       [K(t),K(s)]=i\,\frac{M J_1(M(t-s))}{t-s}.
 \tag{13}
$$
Here $J_1$ is the Bessel function. Indeed the line sine propagator
for $u>0$ is
$\tfrac12 {\bf1}_{|y|<u}J_0(M\sqrt{u^2-y^2})$.
It solves the Klein–Gordon equation with zero position and delta
velocity by the Bessel equation and the shrinking interval at
$u=0$. Subtract the reflected image and periodize with period
$2L$. Taking both inward spatial derivatives at zero leaves
minus twice the second $y$ derivative of the direct kernel before
the first return. Multiplication by $-i$ gives (13).
Contact distributions at zero and the returns are outside
this open strip.

In particular the commutator is smooth and nonzero on a smaller
open strip next to zero for every $M>0$. There,
$$
    [Q(t),Q(s)]=2[K(t),K(s)]\,\{K(t),K(s)\}.
 \tag{14}
$$
To justify the manipulation, between finite-energy vectors the
products of two Wick squares define distributions in the two times.
A mode can create at most two new quanta per insertion, with
polynomial coefficients. At each energy shell of unit width
only polynomially many intermediate configurations can be
reached from a fixed finite occupation by that operation.
Smearing both times gives absolute convergence. The same holds
with $Y$ at either end by energy preservation. Thus one may
commute $Y$ through the two inserted matrices by first resolving
the intermediate energies. For (14) use the ordinary commutator
of linear free fields with scalar bracket, with a decaying
frequency regulator on both fields. The subtracted Wick constants
commute. The contractions have smooth limits off the return
times in the indicated strip. For example their series and any
fixed number of derivatives have smooth Abel limits on compact
substrips by repeated finite differences in $n$, factoring
out $e^{-in\omega(t-s)}$ and using
$\Omega_{M,n}-n\omega=O(1/n)$ with its differentiated expansion.
This proves (14) there.

Divide (14) by its nonzero scalar factor on that strip and
remove the scalar contraction. Between finite-energy vectors
the commutator of $Y$ with the remaining normal-ordered quadratic
is a **finite exponential sum in two independent times**.
Vanishing on an open set forces it to vanish identically.
Separating the two frequencies now gives commutation with
every $d_n^\dagger d_m^\dagger$ individually, including $n=m$.
Since the vacuum belongs to the range, all finite even
occupations do too. This proves (10). With $P^0$ present the
analogue of (11) gives $K(t)$ itself, hence every single creator.
The division in (14) is not valid at $M=0$. We do not extrapolate
the exhaustion claim to that endpoint.

### Three different thresholds

The first state omitted by the one-field embedding in the
**full** interval costs $\Omega_{M,1}$. In the **pion-generated**
space the cost is $2\Omega_{M,1}$. In the vacuum spectral measure
of a **single** $P^3(x)$, $0<x<L$, the first additional state
costs $2\Omega_{M,1}+\Omega_{\mu,1}$. Indeed (7) requires an even
number of singlets and an odd number of relative quanta from the
vacuum. The three first-mode factors are all nonzero in the
interior. At coincident energies “additional” refers to a positive
contribution to the spectral measure, even if a relative state
already occurs at that energy.

For example, set $L=\pi$, $M=3.2$, $\mu=0$ and include all
windings. The following counts include the vacuum and use a strict
upper cut. They come from oscillator partitions in (4).

| Cut | Relative model | Pion histories | Full theory |
|---:|---:|---:|---:|
| 3.3 | 15 | 15 | 15 |
| 3.4 | 15 | 15 | 16 |
| 6.7 | 76 | 76 | 112 |
| 6.8 | 76 | 77 | 120 |

The neutral component alone with $r=0$ has the same two singlet
thresholds with different counts.

## 5. The bulk pion correlator and the expansion radius

Now place the points far from both walls, taking $L\to\infty$
at fixed Euclidean separation $R>0$ with $M,\mu>0$. The bulk
covariance is $K_0(m R)/(2\pi)$, where $K_0$ is the modified
Bessel function. This follows by the Fourier integral of the
massive propagator, or by the image sum for (9). For the
coincident difference in (6), the massless Dirichlet Green
function at small time splitting $\epsilon$ has singular part
$$
     \frac{1}{2\pi}\log\frac{2L\sin\vartheta}{\pi\epsilon}.
$$
Indeed sum the cosines from $2\sin^2(n\vartheta)$ using
$\sum z^n/n=-\log(1-z)$. The massive direct term is
$(-\log(m\epsilon/2)-\gamma)/(2\pi)+o(1)$ and its images vanish
far from the walls. Thus
$$
   D_m(x)=\frac{1}{2\pi}\log\frac{e^\gamma m L\sin\vartheta}{\pi}
               +o(1),\qquad
   Z(x)\longrightarrow \frac{e^\gamma\sqrt{M\mu}}{\pi}.
$$
Here $\gamma$ is Euler's constant. The exact two-point result is
$$
 C_3(R)=\frac{e^{2\gamma}M\mu}{\pi^2}
                   \cosh K_0(MR)\,\sinh K_0(\mu R).
 \tag{15}
$$
This has the free short-distance coefficient $1/(\pi^2 R^2)$
for the difference of the two unit densities. For $h=0$ it
reduces to
$$
        C_3(R)=\frac{e^\gamma M}{\pi^2 R}\cosh K_0(MR).
 \tag{16}
$$
One obtains (16) either by taking $\mu\downarrow0$ at fixed $R$
or by setting $\mu=0$ in (6) and (9) first. In the latter case the
divergent massless covariance cancels the wall normalization.
In particular the long-distance law is $1/R$, with no ordinary
massive pion pole. There is also no use of a massless scalar
point field of finite variance on the line. The limits are for
the neutral products of its vertices.

### Which gap is needed to eliminate a field?

The relative model's answer in (15)–(16) has the same coefficient
with the $\cosh$ factor replaced by one. The fractional excess
at separated points is **independent of $\mu$**. For a source
coupled to the microscopic pion, the connected part of the
singlet cosine contraction at second order in the source is
$$
     D(R)=\cosh K_0(MR)-1 .
$$
It is integrable at the origin, where it is $O(1/R)$. At infinity
it is asymptotic to $\pi e^{-2MR}/(4MR)$. Its rotational Fourier
transform has series
$$
  \widetilde D(p^2)=
       2\pi\sum_{j\ge0}\frac{(-p^2/4)^j}{(j!)^2}
                      \int_0^\infty R^{2j+1}D(R)\,dR .
 \tag{17}
$$
The radius in $p^2$ is **exactly $4M^2$**. For example compare
the positive tail moments above any sufficiently large fixed
radius with constant multiples of $(2j)!/(2M)^{2j+1}$ and use
$\binom{2j}{j}^{1/j}\to4$. The bounded-radius contribution cannot
change the result. Absolute convergence inside the disk justifies
the Bessel expansion.

For the excess in the *full* $P^3$ two-point function, subtract
the value of its Fourier transform at zero by using
$J_0(pR)-1$ under the integral. The single subtraction removes
the short-distance logarithm. The additional relative contraction
has exponential rate $\mu$ and a power of $R$, or just $1/R$
when $\mu=0$. The same positive-moment test gives the radius
$(2M+\mu)^2$ for the subtracted excess. A local expansion of
this term is controlled by a threshold of the **omitted
contribution**. The
massless relative correlations themselves are retained explicitly.
Equation (17) treats the quadratic source term. Convergence of
a general interacting chiral expansion is a separate question.

## 6. A positive pion threshold hiding a gapless theory

Now close the other gap. Hold $\mu>0$ fixed and let $M\downarrow0$.
This removes the sum gauge field, leaving oppositely charged
massless quarks. Keep the sector of zero total quark number in
addition to the gauged relative neutrality. At fixed separation
the single-density result becomes
$$
        C_3(R)=\frac{e^\gamma\mu}{\pi^2 R}\sinh K_0(\mu R).
 \tag{18}
$$
The exponential threshold remains $\mu$. At positive $M$ the
one-particle contribution is proportional to $M\mu K_0(\mu R)$
and its residue goes to zero. At $M=0$ the extra $1/R$ in (18)
changes the threshold behaviour.

### A four-point measurement

For a fixed spatial separation $a>0$ form the pair
$B_a(t)=P^3(0,t)P^3(a,t)$ and center the pair as a whole.
Define
$$
   {\cal R}_a(T)=\frac{\langle B_a(T)B_a(0)\rangle}
                          {\langle B_a\rangle^2}-1 .
$$
The operators are at distinct Euclidean points. Equivalently take
a limit from separated insertions within each pair. The subtraction removes only the disconnected product between
**pairs**. The four-field cumulant would remove additional terms. For $m>0$ set
$$
 \begin{split}
 A_m&=K_0(ma),\quad B_m=K_0(mT),\quad
 C_m=K_0(m\sqrt{T^2+a^2}),\\
 D_m^{(4)}&=\tfrac12\left[
   e^{-2A_m}\sinh^2(B_m+C_m)+e^{2A_m}\sinh^2(B_m-C_m)\right],\\
 R_c(m)&=D_m^{(4)}/\cosh^2 A_m,\qquad
 R_s(m)=D_m^{(4)}/\sinh^2 A_m .
 \end{split}
$$
Then the answer at positive masses is
$$
             1+{\cal R}_a(T)=(1+R_c(M))(1+R_s(\mu)).
             \tag{19}
$$
For each of the two fields expand the four vertices into
sixteen sign assignments. The two constant signs and the six
balanced assignments give
$\tfrac14[e^{-2A_m}\cosh(2B_m+2C_m)+
e^{2A_m}\cosh(2B_m-2C_m)]$. The eight remaining assignments
add $1/2$ for the cosine and subtract $1/2$ for the sine.
Subtracting the squared pair expectation leaves $D_m^{(4)}$
in both cases. In particular both coefficients are positive.

At $M=0$ the massless cosine factor has an elementary expression.
Normalize a massless vertex so that opposite unit signs give
$1/R$. Only assignments with total sign zero survive the limit.
Writing $s=\sqrt{a^2+T^2}$ gives
$$
 \frac18\left(\frac{a^2}{T^2s^2}
                 +\frac{T^2}{a^2s^2}+\frac{s^2}{a^2T^2}\right)
      =\frac1{4a^2}+\frac{a^2}{4T^2s^2}.
$$
The squared cosine pair expectation is $1/(4a^2)$. Consequently
$R_c(0)=a^4/(T^2(T^2+a^2))$ and
$$
 \boxed{\displaystyle
     {\cal R}_a(T)=\frac{a^4}{T^2(T^2+a^2)}
             +O_{\mu a}\!\left(\frac{e^{-2\mu T}}{\mu T}\right),
          \qquad M=0,\quad\mu>0 .}
 \tag{20}
$$
The remainder follows from (19) and the large-argument decay
of $K_0$. Taking $M\downarrow0$ here precedes the large-$T$
limit. Directly setting $M=0$ with zero slope in the interval
also gives the balanced assignments in the bulk. The unbalanced
ones have a positive power suppression in the distance to the
walls from the uncancelled common logarithm.

This is a test with no undetermined field normalization. A
positive spectral gap for the pair would imply exponential decay
after any fixed positive time regularization. For example prepare
the pair with a time buffer $\epsilon$ and subtract its vacuum
component. Its norm is finite from the four separated points and
its correlation is the numerator of (20) shifted by $2\epsilon$
and multiplied by $\langle B_a\rangle^2$. The power tail rules
out such a gap. It is not necessary to infer the gap from the
large-$L$ behaviour of a wall probe.

### A sharp ratio at positive masses

For $M,\mu>0$ the first exponential rate in (19) is
$2\min(M,\mu)$. The two-point rate in (15) is $\mu$. No product
of $P^3$ can create an odd number of singlets. This selection
follows directly in the bulk massive Fock representation of
(7)–(9). The one- and two-insertion rates attain the lower bound,
so the following three numbers use the **same** Hamiltonian
and vacuum sector.
$$
 \begin{aligned}
 \Delta_{\rm full}&=\min(M,\mu),\\
 \Delta_{\rm pion\ histories}&=\min(2M,\mu),\\
 \Delta_{\rm one\ density}&=\mu .
 \end{aligned}                                                    \tag{21}
$$
For $\mu\ge2M$ the history gap is twice the full gap. The
single-density threshold can exceed the full gap by an arbitrary
factor. In the range $\mu<M$ the gap is
already visible in the single density and the entire band below
$M$ has a one-field description. Equality of gaps still does
not give equality of all correlators, as (9) or (15) shows.

![Bulk thresholds from (21) with $M$ fixed on the left. On the right $\mu$ is fixed. The scaled connected pair correlation in (19) tends to one when $M=0$.](thresholds.png)

## 7. Checks and scope

The accompanying `checks.py` enumerates both oscillator towers
and all allowed winding numbers for the table in Section 4.
A direct midpoint sum at $L=42$, $M=1.7$, $\mu=0.8$ gives
$Z=0.66115176189$ compared with the bulk value $0.66115176190$.
An Abel-regulated mode sum at $L=3.5$, $M=1.7$, $t-s=1.2$
checks the sign of (13), giving $0.81292111$ for the commutator
divided by $i$. A separate sum over all vertex charges checks
(19) and (20). At $a=\mu=1$, $M=0$, the computed ratio of
the exact pair excess to the rational term is $1.13994492$ at
$T=4$ and $1.00038570$ at $T=8$. These are evaluations of the
model, with no Monte Carlo ensemble.

There are three distinct conclusions. The two-field transformation
uses no gap. Removing the singlet from the state space uses the
first omitted energy in (5). Expanding its effect on a source
uses the first allowed singlet contribution in (17). The last
two thresholds differ even in this free bosonized model.
The nonzero *fermion* mass problem adds interacting vertices and
needs a new estimate. The exact interval argument uses its
specified boundary conditions, and (10) uses $M>0$. The bulk
gap statements use separated correlations directly. They make
no assumption that a family of boundary insertions remains
uniformly effective on taking $L$ to infinity.
