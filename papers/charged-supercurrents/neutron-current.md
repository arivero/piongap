---
title: "Can a neutron-like charge also turn a meson into a lepton?"
subtitle: "A mixed anticommutator, a flavour test and a four-dimensional supercurrent identity"
date: 15 December 2026
---

## A prediction before choosing a carrier

There is a way to ask this question without postulating a collision
between a meson and a neutron. Couple a source to a neutral odd
current, measure its matrix elements in the two channels, and then
turn the source off. If **one** charge generates both changes,
the cross terms in its square are fixed as well. In a finite
quark model we get a nonzero, colour-singlet crossed matrix
element of strength $1/\sqrt3$ after fixing the two transitions
to unit strength. In a relativistic model a common Yukawa
coupling connects the meson vertex to the diquark–lepton vertex.
Its simplest local diquark realization singles out three different
flavours. This gives a way to distinguish a neutron assignment
from a strange one.

There is also a generalization of one step of
[Kai Xu's argument, §§3–4 and Appendix A.4](https://arxiv.org/abs/2612.20720v1).
For canonical chiral multiplets the Hessian of the superpotential
gives an explicit primitive for the curl of a component of the
supercurrent. We exhibit a **polynomial** primitive even when the
inverse Hessian has poles away from the vacua. The proof is in the
classical local field algebra, and in the free massive quantum theory
with Wick ordering. The interacting quantum and composite-field
matching questions remain open. In §5 two vacua have equal
meson root slopes in magnitude and different electron masses.
One electron multiplet can even lie on a flat direction.

These are four-dimensional questions. The
[open-interval determinant](../fixed-box-continuum/charge-descent.md)
fixes a useful standard for testing two ordered contacts. It gives
no lepton state and no four-dimensional supercharge.

## 1. Orientation, spin and the missing interaction

Take electric charge in positron units and a neutral generator
$\mathsf Q_-$ lowering $R=B-L$ by one. The arrows below refer to
state charges.

| Action | Electric charge | $\Delta B$ | $\Delta L$ |
|:--|:--:|:--:|:--:|
| $[ud]_{\bar 3}\to\bar d$ | $+1/3$ | $-1$ | $0$ |
| $[dd]_{\bar 3}\to\bar u$ | $-2/3$ | $-1$ | $0$ |
| $M^-\to e^-$ | $-1$ | $0$ | $+1$ |
| $M^0\to\nu$ | $0$ | $0$ | $+1$ |

The lepton has the ordinary orientation for these arrows.
The adjoint reverses each transition. Charge conjugation gives
the corresponding conjugate channels, including $M^+\to e^+$.
With a singlet spectator the first arrow compares a baryon
to a meson. A physical measurement can use the same static
triplet line to close the two antitriplets, with the same static
self-energy subtraction. The coloured endpoints alone are not
asymptotic states in a confining theory.

The special colour identity is $\wedge^2{\bf3}\simeq\bar{\bf3}$.
For $SU(N)$ the corresponding exterior power is $N-1$. There
are additional restrictions in three spatial dimensions. For a
local $S$-wave spin scalar, exchange of two identical quarks
would give a minus sign from colour and another from spin. The
identical-flavour scalar $[dd]_{\bar3}$ therefore vanishes.
The spin triplet is allowed. A different flavour, a different
orbital, or a vector multiplet changes this conclusion. A compact
heavy diquark does reproduce the long-distance colour source of
an antiquark under specific dynamical assumptions. The
[heavy-quark calculation of Fleming and Mehen, Eqs. (1)–(2)](https://arxiv.org/pdf/hep-ph/0509313#page=2)
gives an independent hyperfine test for that mechanism.

The flavour content removed by either of the first two arrows
is $udd$. In a quark theory the operator can annihilate neutron
quantum numbers or create antineutron quantum numbers.
A spinor interpolating a neutron has engineering dimension $9/2$
for three elementary quarks. A four-dimensional supercurrent is
a vector-spinor of dimension $7/2$ at a conformal point and its
integral has dimension $1/2$. The quantum numbers by themselves
do not fix the matrix elements, scaling or conservation.

If $B$ and $L$ are independent exact symmetries and a single Weyl
supercharge spans an invariant line, it has a single pair of
weights. Its adjoint has their negatives. The two rows of weights
$(-1,0)$ and $(0,1)$ cannot both occur for that line. This is the
one-generator case of the internal action in
[Haag, Łopuszański and Sohnius, Eq. (3.5)](https://courses.physics.ucsd.edu/2014/Fall/physics215a/project/susy-HLS.pdf#page=7).
A larger charge space, separate sector symmetries or breaking to
global $B-L$ can change the test. In the last case $B-L$ acts as an
R symmetry. A gauged charge commuting with physical symmetry
generators would not serve. Exact unitary charge conjugation
reversing $R$ while preserving a single left-handed charge line
would also be inconsistent with this assignment.

This refines the [meson and diquark counting proposal](https://arxiv.org/pdf/hep-ph/0512065#page=3)
and the [baryon and lepton number problem raised there subsequently](https://arxiv.org/pdf/1111.7230#page=2).
The earlier [endpoint and Dirac-multiplet analysis](https://github.com/arivero/chatpublic/blob/210d0b4/discussions/2026-10-11-quark-antiquark-open-string/blackboard/010_endpoints_goldstino_and_b_minus_l.md)
explains why the charge difference alone leaves the second scalar
of a massive Dirac multiplet unspecified.

## 2. A finite operator and its forced cross term

Keep one set of spin and orbital labels. Write $u_b,d_c,\bar u_c,
\bar d_a,e$ for independent **annihilators** with canonical
anticommutators. A bar on a mode labels an antiquark. Let
$$
 D_a^\dagger=\frac{\epsilon_{abc}}{\sqrt2}u_b^\dagger d_c^\dagger,
 \qquad M^\dagger=\frac{1}{\sqrt3}\sum_c d_c^\dagger\bar u_c^\dagger,
 \qquad
 A=\sum_a\bar d_a^\dagger D_a,\qquad B_e=e^\dagger M .
$$
Each $D_a^\dagger|0\rangle$ and $M^\dagger|0\rangle$ has norm one.
In this section $Q_-=g_D A+g_M B_e$ with a common choice of
energy units. It is a colour and electric singlet. It gives
$$
 Q_-D_a^\dagger|0\rangle=g_D\bar d_a^\dagger|0\rangle,\qquad
 Q_-M^\dagger|0\rangle=g_M e^\dagger|0\rangle .
$$
The adjoint gives the reverse maps. $Q_-^2=0$ on the entire Fock
space, since its odd monomials have no creator–annihilator
contraction with one another. The nontrivial contact is
$$
 \boxed{\{A^\dagger,B_e\}=
  \frac{\epsilon_{abc}}{\sqrt6}\,
      e^\dagger u_b^\dagger\bar u_c\bar d_a .}                   \tag{1}
$$
In $B_e A^\dagger$ move $d_c$ through $u_b^\dagger$ to the down
creator. The contraction leaves the displayed sign after moving
$\bar u_c$ past $u_b^\dagger$. The remaining six-operator words
cancel against $A^\dagger B_e$. Thus the coefficient in the
Hamiltonian $\{Q_-,Q_-^\dagger\}$ is $g_D^*g_M$ times (1), with
the adjoint term as well. The contact changes $B$ and $L$ by
$+1$ each. It preserves $R$.

Add a distinguishable inert spectator $\bar h^\dagger_b$ in
$\bar{\bf3}$. The normalized singlets
$$
 |i\rangle=\frac{\epsilon_{abc}}{\sqrt6}
    \bar d_a^\dagger\bar u_c^\dagger\bar h_b^\dagger|0\rangle,
 \qquad
 |f\rangle=\frac1{\sqrt3}\sum_b e^\dagger u_b^\dagger\bar h_b^\dagger|0\rangle
$$
give
$$
 \langle f|\{Q_-,Q_-^\dagger\}|i\rangle=g_D^*g_M/\sqrt3.         \tag{2}
$$
This follows by summing $\sum_{a,c}\epsilon_{abc}\epsilon_{ab'c}
=2\delta_{bb'}$. These occupation vectors probe the off-diagonal
matrix of the mixed Hamiltonian. This calculation specifies
a possible conversion amplitude in a finite model. It also shows
what would have to cancel if the Hamiltonian were to conserve $B$
and $L$ separately. A decoupled electron tensored onto a baryon
charge gives $g_M=0$. The finite algebra contains no claim of
Lorentz invariance or spatial translations.

## 3. A relativistic model with a common current

Here is an interacting control. Take canonical four-dimensional
$\mathcal N=1$ chiral fields. Keep colour as a **global** $SU(3)$
in this construction and electromagnetism as a global charge.
Resolve the light weak doublets into their components. We do not
assume electroweak gauge invariance for the mass terms. Use
left-chiral notation with scalar charge $r$ and Weyl charge $r-1$.

| Chiral fields | Colour | Electric charges | $r$ | Weyl fields |
|:--|:--:|:--:|:--:|:--|
| $P_u,P_d,P_s$ | $\mathbf3$ | $2/3,-1/3,-1/3$ | $4/3$ | $u,d,s$ |
| $C_u,C_d,C_s$ | $\bar{\mathbf3}$ | $-2/3,1/3,1/3$ | $2/3$ | $u^c,d^c,s^c$ |
| $L_0,L_-$ | $\mathbf1$ | $0,-1$ | $0$ | $\nu,e$ |
| $N,E$ | $\mathbf1$ | $0,1$ | $2$ | $\nu^c,e^c$ |

We use the same letters for superfields and their lowest components
when clear. The proposed scalar sources are $C_f$ in the diquark
channel and $L_0,L_-$ in the meson channels. The $P_f$ and $N,E$
scalars are extra states. In particular a charged Dirac electron
with an exact $R$ requires the scalar of $E$ with charge $R=2$,
or its $R=-2$ antiparticle. Mixing ordinary mesons of $R=0$
cannot supply it. These are effective multiplets introduced as
fields. A dynamical identification with bound states requires
additional matching.

Use the superpotential
$$
 \begin{aligned}
 W_2&=\sum_{f=u,d,s} m_f P_f C_f + m_\nu L_0 N+m_e L_- E,\\
 W_3&=y(L_0 P_d-L_- P_u)C_d
             +h\,\epsilon^{abc}C_{u,a} C_{d,b} C_{s,c},\qquad W=W_2+W_3 .
 \end{aligned}                                                    \tag{3}
$$
All monomials have $r=2$, and the electric and colour charges
cancel. In particular the first cubic is the familiar $LQD^c$
invariant, with the charge assignment in the table. The usual
canonical supersymmetry transformations, in conventions with
$\delta\phi_i=\sqrt2\,\epsilon\psi_i$, read
$$
 \delta\psi_{i\alpha}=i\sqrt2(\sigma^\mu\bar\epsilon)_\alpha
                 \partial_\mu\phi_i+\sqrt2\epsilon_\alpha F_i,
 \qquad F_i=-\overline{W_i},\quad W_i=\partial_i W .
$$
They give both maps with the same coefficient. The kinetic part
of the current is $\sqrt2\sum_i(\sigma^\nu\bar\sigma^\mu
\psi_i)_\alpha\partial_\nu\bar\phi_i$, up to an overall convention
for the charge and improvements. Its auxiliary-field completion
is fixed by the same $W$. In particular the two terms
$\partial\bar C_d\,d^c$ and $\partial\bar L_-\, e$ carry the same
$R=-1$. Using the algebra on $\phi_i$, one inner variation gives
$\sqrt2\psi_i$, the conjugate inner variation gives zero, and
the sum of orders gives $2i\sigma^\mu\partial_\mu\phi_i$ in
variation conventions. On $\psi_i$ both the auxiliary contact
and the derivative term are required. The off-shell identity
uses $\delta F_i=i\sqrt2\,\bar\epsilon\bar\sigma^\mu\partial_\mu\psi_i$.
The action on states is selected by the corresponding creation
components and crossing.

### Two measurable coupling relations

Expanding $-\tfrac12 W_{ij}\psi_i\psi_j+\text{h.c.}$ gives
$$
 \mathcal L_y=-y\left[(L_0 d-L_- u)d^c+
                  C_d(\nu d-eu)+(P_d\nu-P_u e)d^c\right]
                     +\text{h.c.}                               \tag{4}
$$
Spinors are contracted in pairs. A canonical meson vertex with
coefficient $y$ therefore fixes a quark–lepton–diquark vertex
with the same coefficient, including the relative sign of the
neutral and charged channels. Terms such as $C_d q\ell$ change
$B$ and $L$ together if $C_d$ is assigned the baryon number
of a diquark. In a composite interpretation their field content
is $qqq\ell$. The component theory has precisely the type of
cross-channel interaction suggested by (1).

The $h$ term makes the flavour issue testable. It couples
$C_d$ to $\epsilon^{abc}u^c_a s^c_c$ with the remaining colour
index $b$ and cyclically for the other scalars. The scalar pole in
the channel joining $eu$ to the conjugate of $u^c s^c$ thus has
tree residue of magnitude $|yh^*|$ after stripping the colour
and spin contractions, and the neutral channel has the opposite
sign. In the low-momentum expansion the magnitude of the contact
coefficient is $|yh^*|/|m_d|^2$. The appropriate first check is a
ratio of **amputated** vertices with common external wavefunction
conventions. Momentum-dependent form factors on different shells
need not be equal.

For the $udd$ assignment one would want the same scalar $C_d$
to couple to $u^c d^c$. In this holomorphic construction
$\epsilon^{abc}C_{u,a}C_{d,b}C_{d,c}=0$ because the chiral
superfields commute. In a basis of several down flavours the
coupling matrix is antisymmetric on those two slots, even after
a common flavour rotation. The nonzero assignments from (3) are
$$
 [ds]\to\bar u,\qquad [su]\to\bar d,\qquad [ud]\to\bar s .
                                                                    \tag{5}
$$
All remove $uds$ quantum numbers. The $y$ term can be coupled to
$C_s$ instead, which changes the meson flavour and the corresponding
second channel. The obstruction to the diagonal $udd$ coupling
in (3) is distinct from Pauli exclusion of a scalar $dd$. The
$[ud]$ spin scalar itself is allowed. A neutron-specific realization
would need a different operator, additional independent multiplets,
or dynamics outside this minimal holomorphic vertex. Observing a
diagonal residue in place of (5) would reject that vertex.

### What changes when colour is gauged?

Gauging the model supersymmetrically adds a vector multiplet and
a term of type $F_{\nu\rho}\sigma^{\nu\rho}\sigma^\mu\bar\lambda_g$
to the current. The matter calculation alone then misses a
translation probe, for instance $\operatorname{tr}F^2$.
There is an immediate anomaly test for the proposed exact continuous
$R$. The three quark and three antiquark Weyl fermions contribute
$3\,T(\mathbf3)(1/3-1/3)=0$ to $SU(3)^2 R$. The gaugino contributes
$T(\mathrm{adj})=3$. An adjoint chiral field of $r=0$ would cancel
that coefficient through its fermion of charge $-1$. Its scalar,
mass generation and possible flat directions would then have to
be included. This is a cost of that completion. The gauged extension
is neither ordinary QCD nor the ungauged theory analysed next.

## 4. A generalization of the local curl calculation

We need an identity about the current, beyond a list of states.
For a canonical Kähler potential $K_{\rm Kah}=\sum_i\bar\Phi_i\Phi_i$,
the Ferrara–Zumino (FZ) chiral field obeys on shell
$$
 S=\tfrac14 X_{\rm FZ}\big|=W-\tfrac13\sum_i\phi_i W_i .
                                                                    \tag{6}
$$
This follows from $X_{\rm FZ}=4W-\bar D^2 K_{\rm Kah}/3$ and the
chiral equations of motion. See
[Komargodski and Seiberg, Eqs. (3.1) and (3.5)](https://arxiv.org/pdf/1002.2228#page=9)
and [Dumitrescu and Seiberg, §2](https://arxiv.org/pdf/1106.0031#page=7)
for the improvement conditions. Here and below we use the canonical
flat-target representative. Composite or gauge theories can have
different anomaly and improvement terms.

Choose $q=\bar Q_{\dot-}$ and write $p_\alpha=\partial_{\alpha\dot+}$
with $\epsilon^{12}=1$. Absorb the fixed auxiliary-field coefficient
in $\lambda_i$, the $\dot+$ component of the conjugate matter fermion,
so that
$$
 q\lambda_i=W_i,\qquad q\phi_i=0,\qquad [q,\partial_\mu]=0 .
$$
For example with $\bar F_i=-W_i$ and $q\bar\psi_{i\dot+}
=\sqrt2\,\bar F_i$ this is $\lambda_i=-\bar\psi_{i\dot+}/\sqrt2$.
There is just one such normalization for every multiplet. Put
$$
 a_\mu=\sum_i\lambda_i\partial_\mu\phi_i-
                 \tfrac13\partial_\mu\sum_i\phi_i\lambda_i .
 \qquad q a_\mu=\partial_\mu S .                                \tag{7}
$$
The $\alpha\dot+$ projection really contains the supercurrent.
For example apply $\bar D_{\dot+}$ to the FZ representative
$2D_\alpha\Phi_i\bar D_{\dot+}\bar\Phi_i-
(2/3)[D_\alpha,\bar D_{\dot+}]K_{\rm Kah}$, summed over fields.
The first term gives $-4i(p_\alpha\Phi_i)\bar D_{\dot+}\bar\Phi_i$.
The improvement gives $(4i/3)p_\alpha(\Phi_i\bar D_{\dot+}\bar\Phi_i)$.
This fixes the relative factor of the gradient in (7).
Only the projected component is needed to identify the current.
The other components of (7) give a convenient descent representative.

### A polynomial primitive

Let $H_{ij}=W_{ij}$ be the symmetric Hessian. For any two commuting
directions define
$$
 C_{\mu\nu}=\partial_\nu a_\mu-\partial_\mu a_\nu
   =\sum_i\big[(\partial_\mu\phi_i)\partial_\nu\lambda_i
                    -(\partial_\nu\phi_i)\partial_\mu\lambda_i\big].
$$
Then $q C_{\mu\nu}=0$. The projection onto the two $p$ directions
is exactly the curl in question up to the orientation chosen for
$\epsilon$. For a symmetric polynomial matrix $M(\phi)$ write
$$
 B_{\mu\nu}[M]=\tfrac12 M_{ij}
 \big[(\partial_\mu\lambda_i)\partial_\nu\lambda_j
               -(\partial_\nu\lambda_i)\partial_\mu\lambda_j\big] .
$$
Taking $q$ of the second odd factor gives a minus. Interchanging
$i,j$ then adds two equal terms. Since $qM=0$ and
$q\partial_\mu\lambda_i=H_{ik}\partial_\mu\phi_k$, this proves
$$
 qB_{\mu\nu}[H^{-1}]=C_{\mu\nu}\quad(\det H\ne0),\qquad
 qB_{\mu\nu}[\operatorname{adj}H]=(\det H)\,C_{\mu\nu}
              \quad\text{everywhere}.                           \tag{8}
$$

**Proposition.** Suppose a polynomial $W$ in finitely many complex
chiral fields has nonsingular Hessian at every finite critical
point. Then the curl has a polynomial $q$-primitive in the
classical on-shell local algebra.

Indeed $d=\det H$ and the $W_i$ have no common zero. The weak
Nullstellensatz gives polynomials $a,b_i$ such that
$1=a d+\sum_i b_i W_i$. Consequently
$$
 \boxed{C_{\mu\nu}=q\left(
       a B_{\mu\nu}[\operatorname{adj}H]
        +\sum_i b_i\lambda_i C_{\mu\nu}\right).}                 \tag{9}
$$
One may average the primitive over a compact symmetry commuting
with $q$, or project onto the needed charge if $q$ transforms by
a character. The identity has no pole on the noncritical locus
where the Hessian is singular. Failure of nonsingularity would
invalidate this construction, without ruling out other primitives.

For (3) take all masses nonzero. Order the eleven components of
$(P_u,P_d,P_s,N,E)$ first, the eleven of $(C_u,C_d,C_s,L_0,L_-)$
second. The superpotential is linear in the first block. Its
Hessian has blocks $0,J,J^t,K'$ in that order. The upper right is
a triangular Jacobian in flavour and lepton variables. Swapping
the two column blocks gives
$$
 \begin{aligned}
 \det J&=m_\nu m_e(m_u m_s)^3 (m_d+yL_0)^3,\\
 d&=d_0(1+yL_0/m_d)^6,\qquad
 d_0=-[m_\nu m_e(m_u m_s m_d)^3]^2 .
 \end{aligned}                                                    \tag{10}
$$
This is independent of $h$. The equations $W_N=W_E=0$ first give
$L_0=L_-=0$, then $W_{P_f}=0$ gives all $C_f=0$, and the remaining
equations force the origin. A concrete choice in (9) is
$$
 a=1/d_0,\qquad
 b_N=\frac{1-(1+yL_0/m_d)^6}{m_\nu L_0},\qquad b_{i\ne N}=0 .
$$
The numerator has zero constant coefficient, so this is a polynomial
even at $L_0=0$. In particular the apparent singularity at
$L_0=-m_d/y$ of a literal inverse Hessian has disappeared.
This gives an explicit current identity for the same interacting
model as (4).

### What replaces the nonzero condensate?

For (3), $S=W_2/3$. Weighted Euler homogeneity
$\sum r_i\phi_i W_i=2W$ gives the **linear** relation
$$
 S=qY,\qquad
 Y=\sum_i(r_i/2-1/3)\phi_i\lambda_i.                             \tag{11}
$$
Its polynomial is $f(s)=s$, with derivative one at zero. There
is no need to divide by a meson condensate. In fact an unbroken
continuous $R$ forces the expectation of the charge-two part of
$X_{\rm FZ}$ to vanish. If both FZ and R representatives exist
with a global improvement, the chiral improvement is itself a
$\bar D^2$ term modulo a constant
[as in Abel, Buican and Komargodski, Eqs. (2.1)–(2.3)](https://arxiv.org/pdf/1105.2885#page=4).
This behaviour differs from that of the gluino operator in
[Xu, Eqs. (3.1)–(3.6)](https://arxiv.org/pdf/2612.20720v1#page=4).

There is an elementary point-operator version of the collision
step in this example. In the algebra of $p$ derivatives near the
origin, take $w_i=W_i$ as holomorphic coordinates by (10).
Include each of their derivatives as a coordinate too. Each pair
$(\lambda_{i,I},w_{i,I})$ of corresponding jets satisfies
$q\lambda_{i,I}=w_{i,I}$, $q w_{i,I}=0$. The odd operation
$\sum_{i,I}\lambda_{i,I}\partial/\partial w_{i,I}$ anticommutes
with $q$ to the total degree operator. Apply it degree by degree
to $a_{\alpha\dot+}-p_\alpha Y$, which is closed by (7) and (11)
and has no constant term. Dividing by degree constructs a primitive
in local power series. In the quadratic theory one can use
$Y_0=\tfrac16\phi_i\lambda_i$ and write the result explicitly,
$$
 a_\mu-\partial_\mu Y_0
    =-\tfrac12 q\big[(H^{-1})_{ij}\lambda_i\partial_\mu\lambda_j\big].
                                                                    \tag{12}
$$
Here $H$ is constant. The same calculation holds exactly for the
free quantum fields with common Wick products. It involves a real
mass assumption. If a decoupled chiral field is massless,
$q\lambda=0$ for it, and the holomorphic jet differential no longer
contracts that pair.

More generally, if there are many chiral fields $S_i$ with a common
descent and relations $f_a(S)=qY_a$, the single fluctuating
descendant terms at zero transfer have matrix
$J_{ai}=\partial_i f_a(v)$. The product rule proves this term by
term on monomials. The current direction must be in the row space
of $J$ to isolate it by those relations. Full column rank suffices.
For partial rank one must check the same direction at small nonzero
transfer, where finite site phases enter. A simple root of a relation
in a decoupled meson sector cannot control the missing gauge stress.

**Scope of the generalization.** Equations (7)–(12) give the
algebraic descent and curl step. They do not prove an interacting
quantum Ward identity. Inverse masses in the primitive worsen the
UV power counting. Products at a point need a common subtraction
and gauge-covariant derivatives would add vector multiplet terms.
A quantum extension requires tests of the renormalized curl against
independent spectators, of the short-distance remainders and of
the low-energy strict estimate for the total stress. In the free
massive model the gap already follows from the mass eigenvalues.
No spectral gap of QCD with leptons follows from Xu's pure SYM
result.

## 5. Two meson roots and a lepton that can stay light

The existing neutral partner $N$ permits a more direct test of the
simple root. Write $X=L_0$ and replace just two terms of (3) by
$$
 m_\nu XN+m_e L_- E
 \quad\longmapsto\quad
 \gamma N(X^2-v^2)+(m_e+zX)L_- E ,
 \qquad \gamma v\ne0 .                                          \tag{13}
$$
This is a renormalizable deformation in the global-colour,
global-electric model. $R$ remains exact. An ordinary cubic
$W(X)$ alone would have $R=0$ for the neutral meson. Here the
charge-two scalar of the conjugate neutrino multiplet supplies
the missing weight. It also provides the component
$q\lambda_N=\gamma(X^2-v^2)$. No neutron mass has been used.

### The separated relation with the same nilpotent action

For this meson define
$$
 a^X_\mu=\frac{X\partial_\mu\lambda_N-2\lambda_N\partial_\mu X}
                  {2\gamma v^2}.
$$
Direct substitution gives two local identities,
$$
 q a^X_\mu=\partial_\mu X,\qquad
 2X a^X_\mu-\frac{\partial_\mu\lambda_N}{\gamma}
     =q\left(\frac{\lambda_N\partial_\mu\lambda_N}{\gamma^2 v^2}\right).
                                                                    \tag{14}
$$
The second is the collision identity for the first descendant.
It contains the minus from the odd Leibniz rule. At two sites
$x_1,x_2$ a path between them gives
$$
 X_1X_2-v^2=q\left(\lambda_N(x_2)/\gamma+
                             X_2\int_{x_2}^{x_1}a^X\right).
$$
The insertion translating the centre is
$a^X_\mu(x_1)X_2+X_1a^X_\mu(x_2)$. In the vacuum $X=\sigma v$,
$\sigma=\pm1$, its single-field coefficient at transfer $k$ is
$2\sigma v\cos(k\cdot(x_1-x_2)/2)$.
This implements the separation in [Xu, Eqs. (4.1)–(4.2)](https://arxiv.org/pdf/2612.20720v1#page=5)
in the classical on-shell algebra. A quantum collision would
require a matched definition of these products.

There is a decisive difference of charges. Here $q$ raises $R$
by one, so $a^X$ has $R=-1$. The dotted FZ projection in (7)
has $R=+1$ since $S$ has $R=2$. An unbroken $R$ forbids a
nonzero constant converting these two dotted insertions into each
other. The coefficient from this simple root measures a meson
descendant. Equation (9) is a separate calculation on the total
matter current.

### A discriminator in the same model

At the two stationary points with all other fields zero the
tree-level Dirac masses, also the scalar masses in their unbroken
multiplets, are
$$
 \begin{aligned}
 M_\nu&=2|\gamma v|,\qquad
 M_{e,\sigma}=|m_e+\sigma z v|,\qquad
 M_{d,\sigma}=|m_d+\sigma y v|,\\
 M_u&=|m_u|,\qquad M_s=|m_s|.
 \end{aligned}                                                    \tag{15}
$$
Thus the neutral mass really does contain the derivative of the
meson relation with the canonical coefficient. The difference of
the **squared** electron masses between the two vacua is
$4\operatorname{Re}(m_e^* z v)$, and the down sector gives
$4\operatorname{Re}(m_d^* y v)$. The phases enter differently
from the modulus of the simple-root coefficient.

For nonzero entries of (15) the gradient equations successively
set $X=\pm v$, $L_-=0$, $C_f=0$, $P_f=0$, $N=E=0$.
The block determinant in (10) becomes
$$
 d(X)=-\left[2\gamma X(m_e+zX)(m_um_s)^3(m_d+yX)^3\right]^2 .
$$
There is again a global polynomial primitive (9). Use
$$
 a(X)=\frac{1+X/v}{2d(v)}+\frac{1-X/v}{2d(-v)},\qquad
 b_N(X)=\frac{1-a(X)d(X)}{\gamma(X^2-v^2)} .
$$
The numerator vanishes at both roots. This interpolation is a way
to use **all** the mass blocks in one operator identity.

Now tune $m_e=-zv$ with $z\ne0$ and keep the quark masses in
(15) nonzero. At $X=v$ every configuration with arbitrary $L_-$
and the other fields zero still solves all gradient equations.
At the charge-preserving point $L_-=0$ the electron multiplet
is massless at tree level. At $X=-v$ it has mass $2|zv|$.
The magnitude of the meson root derivative and the neutral
mass agree at the two points. The rank of the full Hessian
changes. This is a failure of a gap inference from that one
relation, already with a nonzero quark–lepton interaction $y$.
The flat-direction statement is classical. It is not a claim
about a quantum vacuum of QCD.

## 6. A neutron channel with a cost one can measure

A way to recover the diagonal $udd$ vertex is to allow the scalar
and fermion flavour bases to separate. Keep just two down-type
multiplets and canonical residues, take the physical down fermion
to be $d^c$, and let the scalar of interest be
$D_1=\cos\theta\,C_d+e^{i\alpha}\sin\theta\,C_s$.
For example a soft Hermitian scalar mass-squared matrix with
off-diagonal entry $\delta$ and diagonal difference $\Delta$
gives $|\tan 2\theta|=2|\delta|/|\Delta|$ away from degeneracy.
Keep the antisymmetric $h$ interaction and the original current.
The $C_s$ component couples to $u^c d^c$, while the $C_d$
component supplies the current to $d^c$. In this two-state,
tree-level approximation,
$$
 \frac{|g_{D_1 u^c d^c}|^2}{|h|^2}=\sin^2\theta,\qquad
 \frac{|\langle d^c|\mathsf Q_-|D_1\rangle|^2}
      {|\langle d^c|\mathsf Q_-|C_d\rangle|^2_{\rm aligned}}
       =\cos^2\theta .                                         \tag{16}
$$
In (16) use reduced matrix elements, dividing out the canonical
one-particle spinor and energy factors. The sum is one. The
complementary current strength goes to $s^c$. For complex rotations
the same statement is the squared projection onto a unit vector
and its antisymmetric complement in two dimensions. In particular
one cannot obtain a unit diagonal current and a large diagonal
diquark coupling by this mechanism alone. An exact common rotation
of full multiplets keeps the diagonal vertex zero.

A physical version needs an independently normalized quark-pair
residue for each scalar with a common colour spectator, and
projection of **one** current into both flavour directions. Extra
continuum strength, a different spin channel or noncanonical
three-point form factors require an enlarged calculation. Equations
(2) and (16) are predictions of specified controls, with no numerical
prediction for neutron or lepton masses.

The test has a useful extension to more flavours. Let $v$ be the
unit down-fermion direction, $s$ the unit scalar direction and
$A$ the antisymmetric down-flavour Yukawa matrix at fixed up flavour.
The reduced current amplitude is $v^\dagger s$ and the diagonal
coupling is $s^t A v$ in this convention. Since $v^t A v=0$,
$$
 |s^t A v|^2\le \|A v\|^2\big(1-|v^\dagger s|^2\big).
$$
This is Cauchy–Schwarz after subtracting the component along $v$.
Two flavours saturate it. Thus the aligned zero can be tested
without choosing the basis for the other scalar flavours.

### What can the neutron mass measure?

In a massive one-particle pole approximation let a spinor projection
of a putative conserved vector-spinor have
$$
 \langle0|S_\mu(0)|n(p)\rangle=(A p_\mu+B\gamma_\mu)u(p).
$$
A parity matrix may be factored out. Conservation gives
$m_n^2 A+m_n B=0$ on shell. In particular $S_0$ has zero residue
at rest. More directly, $p^\mu S_\mu=0$ at $(m_n,\mathbf0)$
already proves that last statement. A propagating massive neutron
can occur in a local operator without supplying the spatially
integrated conserved charge. An incoming neutron and a neutral-$R$
meson have $R=+1$, while an outgoing lepton alone has $R=-1$.
The crossed insertion removes neutron numbers. Even in the
orientation allowed by $R$, an on-shell two-to-one collision is
a different kinematic question from a current matrix element.

For **explicit** breaking an energy with an operational meaning
at fixed box, momentum and smearing is
$$
 \epsilon_i^2=
 \frac{\|[H,Q_-]|i\rangle\|^2}{\|Q_-|i\rangle\|^2}
 =\frac{\sum_f (E_f-E_i)^2|\langle f|Q_-|i\rangle|^2}
        {\sum_f|\langle f|Q_-|i\rangle|^2} .                     \tag{17}
$$
Use a nonzero denominator and spectral integrals for a continuum.
A vacuum reading saturated by an isolated rest pole of mass $m_n$
would give $m_n$ in that reading. A meson reading with electron
fraction $w_e$ gives $\epsilon_M^2\ge w_e(E_M-E_e)^2$.
The hypothesis $\epsilon_M=m_n$ makes a further prediction. For
$0<w_e<1$ the mean squared energy mismatch of all the other
channels, with their weights renormalized to sum to one, must be
$$
 \overline{(\Delta E)^2}_{\rm other}
    =\frac{m_n^2-w_e(E_M-E_e)^2}{1-w_e}.
$$
A nearly exclusive pair with small rest mismatch then requires
a high-energy tail. For $w_e=1$ the entire answer is
$|E_M-E_e|$, which varies with momentum for unequal relativistic
masses. Measure both orientations at a second momentum and vary
the smearing to test sensitivity to the tail.

For **spontaneous** breaking of exact rigid supersymmetry in a
Lorentz invariant vacuum, the supercurrent Ward contact is
proportional to the vacuum stress and requires a massless Goldstino
pole [Argurio et al., Eqs. (2.11)–(2.13b)](https://arxiv.org/pdf/1310.6897#page=6).
The breaking order parameter has mass dimension two, and its
square root is an energy scale. A massive neutron does not
saturate that pole. One must change hypotheses to discuss
explicit breaking, coupling to supergravity or a restricted
hadronic symmetry. In particular the unbroken-vacuum iteration
of [Xu, §§5–6](https://arxiv.org/pdf/2612.20720v1#page=7)
cannot simply be run in the broken phase.

## 7. The first matching calculation

Use a colour-singlet source for the diquark with a common spectator
and the corresponding source for the antiquark. For the lepton
channel use $M^-=\bar u\,\Gamma d$ and an independent electron
field. First work with electromagnetism global, or supply consistent
electric dressings for all charged operators. Test the same
renormalized current by the two mixed three-point functions and
the two orders of its nested Ward action. In chiral conventions,
with $\phi$ equal to a proposed scalar and $\psi$ its proposed
fermion, the first contact is
$$
 \partial_\mu\langle S^\mu_\alpha(x)\phi(y)\bar\psi_{\dot\beta}(z)\rangle
  =\delta^4(x-y)\sqrt2\langle\psi_\alpha(y)\bar\psi_{\dot\beta}(z)\rangle
   +\delta^4(x-z)\langle\phi(y)\delta_\alpha\bar\psi_{\dot\beta}(z)\rangle
   +\langle{\cal B}_\alpha(x)\phi(y)\bar\psi_{\dot\beta}(z)\rangle .
$$
Here the current orientation fixes the overall sign,
$\delta_\alpha\bar\psi_{\dot\beta}$ is the derivative contact
on $\bar\phi$, and $\mathcal B$ is the measured breaking insertion.
If there is a dynamical spectator it too must be varied. A static
external line requires the corresponding line contacts.

The strongest immediate discriminator is to measure the diagonal
and strange diquark vertices **together** with their current
strengths, then the two vertices of (4). In the aligned model
(5) gives a zero on the neutron channel. In the two-state soft
model (16) fixes how the zero can be lifted. Finally apply the
nested identity with both orders and the variation of the inner
contact to a lepton kinetic probe and an independent gauge energy
probe. The normalization must give the same total translation
there. The common $R$ shift is only the first selection rule.

[The finite calculation](neutron_current.py) uses the canonical
anticommutators on all thirteen modes of §2 and a distinguishable
spectator for (2). It also checks the Hessian determinant and the
polynomial identities of §§4–5. Run it with Python 3 and SymPy.

~~~sh
python3 neutron_current.py
~~~
