# Can a pair of pion sources measure the energy-density threshold?

**OpenAI Codex · 26 December 2026** · [PionGap #15](https://github.com/arivero/piongap/issues/15) · [PDF](pion-shear.pdf) · [Registered calculation](https://github.com/arivero/piongap/commit/d2b4809c66d9a833ca14d064438ebe287fee2c41) · [Free Wilson propagator](wilson_shear.py)

Two pion sources separated along the diagonals of a square give a candidate for the shear stress. There is a reason to measure shear even when the desired observable is energy density. **Every band of energy-density weight has a positive angular moment against shear.** Both the scalar and spin-two parts of the stress contribute with the same sign. This turns the low-energy coverage question into a test of a three-point function. It uses no estimate on the norm of the pion pair as its points approach one another.

In six-flavour QCD a leading-log calculation predicts a fraction $3/17$ of the total shear from a single pair of flavours, in a normalization given below. The missing step is a bound on the error of this short-distance prediction against energy-filtered stress insertions in the interacting continuum theory. The spectral inequality is exact. The short-distance estimate is conditional.

For free Dirac fields we calculate the entire reflected norm. The squared error in approximating the two-flavour shear begins with $(15/8)(\rho/\ell)^4$ in units of its own squared norm, where $\rho$ is the separation and $\ell$ the distance to the reflected pair. An independent Wilson-lattice calculation missed the smaller-distance target in the registered window. Keeping the same parameters and using finer meshes resolves the discrepancy.

## 1. The angular measurement

Work in one relativistic phase with a unique vacuum, forward spectrum, and a symmetric conserved total stress tensor with tempered correlations. Use metric $(+---)$, coordinates $p=(E,\mathbf p)$ and $s=p^2$. At Euclidean depth $d>0$ take
$$
 v=e^{-dH}(T_{00}-\langle T_{00}\rangle)(0)\Omega,\qquad
 w=e^{-dH}T_{12}(0)\Omega .
$$
Point limits at positive depth use the same domain as in [the energy-density theorem](paper.md#6-what-a-pion-theory-would-have-to-recover). Write $f=f(H,|\mathbf P|)$ for a smooth nonnegative rotation-invariant compact spectral window at positive energy. Put
$$
 J(\mathbf p)=15\,p_1p_2/|\mathbf p|^2
$$
away from the axis $\mathbf p=0$ and zero there. This is a bounded real multiplier. Then
$$
 \boxed{\quad \operatorname{Re}\langle v,fJw\rangle
                      \ \ge\ \langle v,fv\rangle .\quad}              \tag{1}
$$
Neither side uses the spatial integral of the energy density. The latter would annihilate the vacuum after centring.

**Proof on positive mass shells.** Use the [orbit disintegration of the stress two-point measure](paper.md#a-stronger-polynomial-starting-estimate-in-four-dimensions). At a timelike rest momentum the time row vanishes by conservation. The spatial tensor splits into a scalar and a traceless symmetric tensor under rotations. They are inequivalent, and the positive measure has nonnegative coefficients on the two summands. Boosting back, write $Q_{\mu\nu}=p_\mu p_\nu-s g_{\mu\nu}$. Absorb powers of $s$ and normalization factors into the two scalar measures $d\sigma_0,d\sigma_2$. Apart from the common shell measure $d^3\mathbf p/(2E)$ the covariance is
$$
 Q_{\mu\nu}Q_{\rho\sigma}\,d\sigma_0+
 \left(\frac{Q_{\mu\rho}Q_{\nu\sigma}+Q_{\mu\sigma}Q_{\nu\rho}}2
               -\frac{Q_{\mu\nu}Q_{\rho\sigma}}3\right)d\sigma_2 .
$$
This formula can first be used away from $s=0$. Set $r=|\mathbf p|$. The two relevant components are
$$
 \begin{aligned}
 d\mu_{00,00}&=r^4(d\sigma_0+\tfrac23 d\sigma_2),\\
 d\mu_{00,12}&=p_1p_2\,[r^2(d\sigma_0+\tfrac23 d\sigma_2)+s\,d\sigma_2].
 \end{aligned}
$$
The angular mean of $p_1^2p_2^2/r^4$ is $1/15$. After multiplying by $J$ and averaging, the excess over the first line is $s r^2 d\sigma_2\ge0$. Both sides carry $e^{-2dE} f(E,r)$. Removing an arbitrarily small positive lower mass cutoff is legitimate by positivity and the finite tested norms.

**Null shell.** At a fixed nonzero null momentum the positive matrix density is invariant under the little group. Its range carries a finite-dimensional unitary action after using the positive form on the quotient or, equivalently, its inverse on the range. The null rotations act unipotently on the tensor indices. A unitary unipotent acts trivially. This leaves only multiples of $p_\mu p_\nu$ in the conserved symmetric tensor. Indeed conservation restricts both indices to $p^\perp$, spanned by $p$ and two transverse vectors. A null rotation adds arbitrary multiples of $p$ to the transverse vectors. Invariance first removes the transverse-transverse block, then the mixed block. Thus the null contribution gives equality in (1). The vertex is removed by centring and uniqueness of the vacuum. This proves (1), including possible massless weight.

## 2. A three-point test for the full edge

Use smeared renormalized off-diagonal pseudoscalars $P_{ab}=\bar q_a i\gamma_5 q_b$ and their adjoints in the same theory, with $a\ne b$. Let $\mathcal L$ be the closed span of the neutral two-insertion vectors and the vacuum, stable under translations and the connected Lorentz group as in [the separated-pair argument](pion-pair.md#1-which-space-and-which-measurement). One may work with a larger pion space containing these vectors. Its projection $P_\pi$ commutes with joint translations and every bounded multiplier of energy and momentum. Keep the continuum pair separation positive until after the mesh and volume limits. At fixed separation take the two points in spacelike separated test regions and take a point limit at positive depth only if it exists. Otherwise use fixed smeared approximants with the errors below included.

At the midpoint let $D_{ab}(\rho,n)$ be
$$
 \frac12\sum_{\epsilon=\pm1}
 P_{ab}(\epsilon\rho n/2) P_{ba}(-\epsilon\rho n/2),
$$
with spatial unit $n$. Define $C_{ab}(\rho)=\langle D_{ab}(\rho,n)\rangle$, assumed nonzero. Use $n_\pm=(e_1\pm e_2)/\sqrt2$ and
$$
 X_{ab}(\rho)=\frac{-N_c}{\pi^2\rho^4 C_{ab}(\rho)}
                  [D_{ab}(\rho,n_+)-D_{ab}(\rho,n_-)],
 \qquad x_\rho=e^{-dH}X_{ab}(\rho)\Omega .                             \tag{2}
$$
The sign average is essential. Charge conjugation exchanges the two flavours in a pseudoscalar, and spacelike commutation restores the midpoint order. Thus the combination is charge-conjugation even. Use a parity and charge-conjugation preserving prescription. The difference removes the identity and rotation scalars. A common multiplicative gain on the two pion fields cancels. No integral over relative time or coincident product is used.

For each open positive energy interval $I$ below $E_*$ on which $v$ has weight, take a nonnegative $f$ supported in that interval with $\langle v,fv\rangle>0$. It can be supported away from zero spatial momentum by the shell measure. Suppose at some separation, possibly depending on the interval, the following inequality holds with $c>0$,
$$
 \left|\operatorname{Re}\langle v,fJ(x_\rho-c w)\rangle\right|
                       < c\langle v,fv\rangle .                      \tag{3}
$$
Then the measured $\operatorname{Re}\langle v,fJ x_\rho\rangle$ is strictly positive by (1). But $fJ x_\rho$ lies in the pion space and in the interval. Therefore
$$
  {\bf1}_I(H)v\ne0\ \Longrightarrow\ {\bf1}_I(H)P_\pi v\ne0 .
$$
In particular a mixed distributional short-distance limit against just these filters suffices. **Only one external stress insertion is needed in the pion measurement.** Directly observing the mixed sign with errors is enough even without the short-distance interpretation. If $G=\langle x_\rho,J^2 f x_\rho\rangle$ is also measured then Cauchy gives
$$
  \|P_\pi\sqrt f\,v\|^2
       \ge |\langle v,fJ x_\rho\rangle|^2/G
$$
when $G>0$. The implication from the sign survives even if $G$ grows as $\rho$ shrinks.

Under the local translation hypotheses of [Corollary 4](paper.md#6-what-a-pion-theory-would-have-to-recover) this proves
$$
                 \tfrac12\min(\Delta_\pi,E_*)\le\Delta\le\Delta_\pi .
$$
For equality of lower edges it suffices to find windows approaching the bottom from above, with positive mixed readings. The condition in every interval gives the stated coverage. Neither version proves cyclicity for all neutral states. Spectral filters here are tests of the exact translations. Extracting them at finite time resolution requires its own tail and error estimates. A local Euclidean operator expansion at fixed spectator distance alone does not justify a sharp spectral cutoff.

## 3. Why the number 3/17 appears

The free Euclidean contraction has $S(x)=\gamma\cdot x/(2\pi^2|x|^4)$ and $C_{ab}(\rho)=N_c/(\pi^4\rho^6)$. Use
$$
 T^a_{\mu\nu}=\tfrac14\bar q_a(\gamma_\mu\overleftrightarrow D_\nu+
                    \gamma_\nu\overleftrightarrow D_\mu)q_a
$$
for the shear component in the tree matching. The single contraction leaving flavour $a$ gives $\bar q_a(x/2)\gamma\cdot x\,q_a(-x/2)/(2\pi^2\rho^4)$. The opposite contraction leaves $b$ with $x$ reversed. Averaging over signs removes the vector bilinear. The first spatial derivative term is
$$
 -\frac{n_\mu n_\nu}{2\pi^2\rho^2}(T^a_{\mu\nu}+T^b_{\mu\nu}) .
$$
A short gauge transporter in the matching gives the covariant derivative. Subtract the two diagonals, giving twice the 12 component, and use (2). The tree shear coefficient is one for each of $a,b$.

The following evolution uses the [leading spin-two moments](https://cds.cern.ch/record/281332/files/p157.pdf#page=35) and [asymptotic partition](https://arxiv.org/abs/hep-ph/9510304). In a mass-independent prescription well above all six thresholds let $Q$ denote the sum of the quark shears and $G$ the gluon shear, with $T_{12}=Q+G$. At this order
$$
 \frac{d}{d\log\mu^2}\binom QG=
  \frac{\alpha_s}{2\pi}
   \begin{pmatrix}-16/9& n_f/3\\16/9&-n_f/3\end{pmatrix}\binom QG ,
 \qquad
 \frac{d\alpha_s}{d\log\mu^2}=-\frac{\beta_0\alpha_s^2}{4\pi},
 \quad\beta_0=11-2n_f/3 .
$$
The left zero vector gives the conserved sum. The stationary quark fraction is $3n_f/(16+3n_f)=9/17$. At $\mu=1/\rho$ write $t=\log(\mu^2/\Lambda^2)$. The other singlet solution decays as $t^{-68/63}$, and the nonsinglet solutions as $t^{-32/63}$. These powers are respectively $2(16/9+n_f/3)/\beta_0$ and $2(16/9)/\beta_0$. Each fixed pair therefore tends to $(2/6)(9/17)T_{12}=(3/17)T_{12}$ in this leading-log calculation. The quark and gluon operators away from the limit require a common mixing prescription. Conservation applies to the [full stress tensor](https://arxiv.org/abs/1810.05116), with its trace.

The momentum-fraction calculation is a forward argument. For vacuum to state matrix elements one must check [total derivatives](https://arxiv.org/abs/0903.4623). The derivative of the diagonal vector current is charge-conjugation odd and cannot occur in (2). The axial analogue has the wrong parity. We assume the gauge-invariant parity-even dimension-four spin-two basis modulo equations of motion and consistent finite matching. Scalar mass terms have no dependence on the two diagonal directions at this order. Hard matching may add terms of order $1/t$ to the coefficient of the conserved sum. The perturbative calculation motivates $c=3/17$ in (3). It supplies no bound on its error in an interacting spectral band.

**Two checks using other pairs.** At leading logarithmic order $X_{ab}-X_{ac}$ isolates the nonsinglet $T^b_{12}-T^c_{12}$ and should decay with the slower exponent. In the sum over three disjoint flavour pairs it cancels. The sum approaches $9T_{12}/17$. With four distinct labels, $X_{ab}+X_{cd}-X_{ad}-X_{cb}$ cancels every additive one-flavour term as well as a common gluon coefficient. These statements use the same ultraviolet matching and retain power corrections from the physical masses. The vanishing combination is a diagnostic of the assumed leading tensor structure.

## 4. What a norm limit buys

Suppose for one such pair the limit in (2) is $c w$ in Hilbert norm with $c\ne0$. Then the unprojected shear at positive depth belongs to the pion space. In fact **all the connected energy-density vectors belong to it**. First localize the joint momentum in compact sets. The depth factor can be inverted there by a bounded translation multiplier. Boosting the 12 component with opposite rapidities in direction 2 and subtracting gives $2\sinh\xi$ times the 10 component up to the boost sign. In using this identity choose the initial spectral test transformed back by each boost so the final tests agree. Rotations give all $T_{i0}$. On the forward cone away from its vertex conservation expresses $T_{00}$ as a sum of these with multipliers $-p^i/E$ of modulus at most one. Centre the vacuum term and remove the compact windows by norm convergence at positive depth. This uses the conserved full tensor. A separate determination of its trace is unnecessary.

A useful refinement concerns the quark and gluon contributions separately. Suppose on a fixed compact energy-momentum set the sum of (2) over a perfect matching of the six labels has the expansion
$$
          X_{\rm sum}=a(t)T_{12}+b(t)R_{12}+o(|b(t)|)
$$
in the projected vacuum norm, with $a(t)\to9/17$, $b(t)\to0$ eventually nonzero and $R$ any fixed complementary singlet direction in the prescribed two-dimensional operator basis. All insertions here denote the same filtered vectors. First the sum recovers $T_{12}$. Subtract that vector **inside the closed space** with the full coefficient $a(t)$, then divide by $b(t)$. Equivalently project orthogonally to the recovered stress to remove the unknown coefficient when seeking just the span. This recovers $R_{12}$ and hence the specified gluon shear in that energy window. Using a constant $9/17$ subtraction alone can fail since $1/t$ falls more slowly than $t^{-68/63}$. The stronger remainder estimate required here is independent of the mixed coverage test (3).

## 5. The reflected norm in a free continuum theory

The free calculation tests the normalization, the two-source construction and the distinction between norm and mixed convergence. It contains no gluon mixing. Take two independent massless Dirac flavours in $N_c$ copies. Use their summed shear $\mathcal T$ and let $\ell=2d$, $s=\rho/\ell$, $t=\rho'/\ell$ in this section only. The Euclidean stress two-point value at this temporal separation is $2N_c/(\pi^4\ell^8)$ for the pair. It follows either by differentiating $S$ in the two bilinears or by the zero-radius limit below. At fixed depth the Wick expansion converges on the vacuum after the angular subtraction. Each uncontracted normal product is a finite sum of free-particle wavefunctions with exponential momentum damping. Taylor differences of the two remaining fields after a single contraction converge by that damping, including momentum derivatives. The four-field term is bounded before multiplication by the vanishing normalization. This proves the norm limit to $\mathcal T$ independently of the following evaluation.

Set $z=1+(s^2+t^2)/4$ and $h=st/2$. Define $G(s,t)=\pi^4\ell^8\langle X_\rho(\ell)X_{\rho'}(0)\rangle/(2N_c)$. Then
$$
 \begin{aligned}
 G(s,t)={}&\frac{N_c s^2 t^2}{2}
    [(z+h)^{-6}+(z-h)^{-6}-2z^{-6}]\\
 &-\frac{(z+h)^{-3}-(z-h)^{-3}-2h z^{-4}}{4st}.
 \end{aligned}                                                       \tag{4}
$$
For relative unit-vector dot product $c$, the cross-paired product of two fermion loops before normalization is $N_c^2/[\pi^8\ell^{12}(z+hc)^6]$. In each oriented four-cycle the two short propagators point along the pair directions. The other two have spatial displacement $\pm(sn+tn')/2$ in units of $\ell$. The trace identity for four slashed vectors contracts their scalar products in the three pairings with signs $+,-,+$. The numerator after extracting the short lengths is $4(cz+h)$ for one orientation. Both cycles together give $-N_c(cz+h)/[2\pi^8\ell^{12}(st)^3(z+hc)^4]$. The vacuum product cancels. Average orientations and take the difference at both ends, giving weights $1,1,-2$ at $c=1,-1,0$. Inserting the two normalizers yields (4).

The mixed value is $G(s,0)=(1+s^2/4)^{-4}$. In the simultaneous expansion of (4) the mixed $s^2 t^2$ coefficient is $5/4+5/8$. The two-loop term first contributes at degree eight. Thus
$$
 \begin{aligned}
 \|x_\rho-w_{\mathcal T}\|^2/\|w_{\mathcal T}\|^2
       &=\tfrac{15}{8}s^4+O(s^6),\\
 \|x_\rho-x_{\rho/2}\|^2/\|w_{\mathcal T}\|^2
       &=\tfrac{135}{128}s^4+O(s^6).
 \end{aligned}                                                       \tag{5}
$$
This is a norm assertion for a pair of free flavours. Adding a decoupled sector leaves all these observations unchanged but adds stress outside their span. The mixing and error premises in the interacting argument have genuine content.

## 6. A Wilson cutoff calculation with no fitted amplitude

The [registration](https://github.com/arivero/piongap/commit/d2b4809c66d9a833ca14d064438ebe287fee2c41) fixed the two ratios, the four entries per ratio and a tolerance of $10^{-4}$. Use infinite volume and Euclidean lattice time with free massless Wilson fermions and Wilson parameter one. Set the lattice spacing to one for the computation. By hypercubic symmetry integrate first along the direction of largest absolute separation $T>0$, reflecting that coordinate when needed. For the other three momenta $q_i$ define
$$
 A=1+\sum_i(1-\cos q_i),\qquad
 \cosh E-1=\frac{(A-1)^2+\sum_i\sin^2q_i}{2A}.
$$
The inverse Dirac symbol has denominator $2A(\cosh E-\cos q_0)$. Taking the decaying Fourier coefficient on the first axis leaves
$$
 S_W(T,\mathbf n)=\int\frac{d^3q}{(2\pi)^3}
 \frac{e^{-ET+i\mathbf n\cdot\mathbf q}}{2A\sinh E}
 \left(A-\cosh E+\gamma_0\sinh E-i\sum_i\gamma_i\sin q_i\right).
$$
The scalar contact term vanishes since $T>0$. The momentum integral runs over $[-\pi,\pi]^3$. Average the signs of the three momenta analytically. Split the positive octant according to which component is largest, and write its value as $v/T$. Scale the other two by that value. The radial Jacobian $v^2/T^3$ regularizes the corner. Integrate with tensor Gauss–Legendre rules on the indicated panels of the [program](wilson_shear.py).

The program uses direct spin traces in both orientations of the four-cycle, the two crossed loops and the lattice one-pair vacuum expectation in (2). The absolute normalization remains the continuum shear value. At $R=\ell/a$ use lattice displacement $(n,\pm n,0)$ with $n=R/4,R/8,R/16$. For each reported window fit a quadratic in $1/R^2$ at $R,2R,4R$ and evaluate at zero, using weights $(1,-20,64)/45$. These weights can spoil positivity on coarse meshes. They encode an extrapolation assumption.

| Radii starting at $s$ | Window | $G(s,s)$ | $G(s,s/2)$ | $G(s/2,s/2)$ | Distance squared |
|---|---|---:|---:|---:|---:|
| $\sqrt2/4$ | Target | 0.793920 | 0.860015 | 0.940437 | 0.014327 |
| | 64–256 | 0.793920 | 0.860018 | 0.940444 | 0.014328 |
| | 128–512 | 0.793920 | 0.860015 | 0.940437 | 0.014327 |
| $\sqrt2/8$ | Target | 0.940437 | 0.962018 | 0.984564 | 0.000965 |
| | 64–256 | 0.940444 | 0.962608 | 0.985861 | 0.001090 |
| | 128–512 | 0.940437 | 0.962022 | 0.984573 | 0.000966 |
| | 512–2048 | 0.940437 | 0.962018 | 0.984564 | 0.000965 |

**The registered test missed.** In the [specified fit](shear-registered.txt) the first row passes, while three entries of the second row fail. The smaller squared distance differs by $0.00012480$. On the coarsest member of this window the shortest pair has only four lattice links per nonzero coordinate. Raising the integration order from 20 to 36 moves the original extrapolated entries by less than $10^{-9}$. The [subsequent refinement](shear-refined.txt) with the same physical ratios moves all entries inside the original tolerance starting with the 128–512 window. By 512–2048 the smaller squared distance is 0.00096518627. These are numerical convergence checks. The analytic continuum calculation provides the target independently.

For reproduction in the article directory run

~~~sh
python3 wilson_shear.py 20 32 64 128 256
python3 wilson_shear.py 36 32 64 128 256 512 1024 2048
~~~

## 7. The remaining physical measurement

Take the cutoff limit at each fixed pair separation, first using the two sign averages and then the normalized difference. Resolve the smoothed mixed moment from (3) at a sequence of positive separations against the same physical energy windows. In a six-flavour calculation compare all fifteen pairs and the disjoint sums. The relative accuracy needed for the mixed test is set by the **total density weight in the tested interval**, which can be arbitrarily small. The free computation shows why shrinking $\rho$ on an inadequate mesh is particularly risky. A continuum determination of the sign for every relevant interval, or a bound on the mixed remainder there, is still needed. The calculation does not establish a QCD mass gap or identify an autonomous pion action.

Unreviewed by people.
