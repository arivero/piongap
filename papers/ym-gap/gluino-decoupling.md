---
title: "Can a supersymmetric theory supply a gap test for pure Yang–Mills?"
subtitle: "A chiral source calculation and a finite-volume gluino decoupling criterion"
date: "15 December 2026 · Revised 1 January 2027"
---

[PDF](gluino-decoupling.pdf) · [Finite controls](gluino_decoupling.py) · [Subsequent mixed-response estimates in YM-gap](https://github.com/arivero/ym-gap/blob/4a3985558ed40750bc3d8025e7739af476731620/notes/baryon-charge.md)

## What needs to survive decoupling?

For four-dimensional $SU(3)$ at $\theta=0$ the shortest path starts
with pure $\mathcal N=1$ super Yang–Mills (SYM). It has a gauge field
and one adjoint Majorana fermion, the gluino. No quark or squark is
needed. Give the gluino a **positive explicit soft mass** and remove
it. This avoids introducing a massless Goldstino through spontaneous
breaking. The endpoint is pure Yang–Mills, also called pure-glue QCD.

There are two different strategies. One can try to retain a quantitative
spectral bound at large mass. Alternatively, the
[YM-gap one-box argument, Eqs. (1)–(9)](https://github.com/arivero/ym-gap/blob/7f3ec87ca3851f3992b869af6d792c942b2e132c/notes/box-purity.md)
suggests transporting a **single finite-volume partition-function
ratio**. We derive a sufficient estimate of the second kind. The
calculation separates a protected chiral contribution, a mixed
susceptibility, a mass response and a final lattice error. The last
error can be bounded explicitly. The interacting estimates in the
middle remain open.

### The spectral route

[Xu, arXiv:2612.20720v2, §8 and Appendix E.2](https://arxiv.org/pdf/2612.20720v2)
uses unbroken supersymmetry in a single pure vacuum, conditional on
a continuum theory with specified operator identities and bounds.
When the mass is added the current Ward identity acquires a
[breaking insertion](https://doi.org/10.1140/epjc/s10052-020-8113-5). The proof does not give a lower bound along this path.
Restricting to gauge observables at zero mass still leaves the gluino
Pfaffian in the measure.

Hold the **target** Yang–Mills scale fixed. At one loop the coefficients
of $-g^3/(16\pi^2)$ are $9$ in SYM and $11$ in pure Yang–Mills.
Continuity at the adjoint Majorana threshold gives, to leading
logarithmic order,
$$
 \Lambda_{\rm YM}^{11}=m_{\tilde g}^2\Lambda_{\rm SYM}^9,\qquad
 \frac{\Lambda_{\rm SYM}}{\Lambda_{\rm YM}}
       =\left(\frac{\Lambda_{\rm YM}}{m_{\tilde g}}\right)^{2/9}.
                                                                    \tag{1}
$$
See [Harlander, Mihaila and Steinhauser, Eq. (14)](https://arxiv.org/pdf/hep-ph/0509048#page=8).
Even a mass-independent positive bound in units of $\Lambda_{\rm SYM}$
can disappear in target units. Matching beyond (1) and the existence
of the limiting correlation functions are separate requirements.

One could start earlier with pure $\mathcal N=2$ gauge theory.
Giving its adjoint chiral multiplet a mass $\mu_A$ preserves
$\mathcal N=1$. In the [Seiberg–Witten $SU(2)$ example](https://arxiv.org/pdf/hep-th/9407087#page=32)
one sees a gap around the selected vacuum of the small-deformation
effective theory. The generic undeformed Coulomb vacuum has a
massless photon. For $SU(3)$ in the hierarchical heavy-threshold
regime, [adjoint matching, Eq. (1.3)](https://arxiv.org/pdf/hep-th/9603042#page=7)
with no flavours gives $\Lambda_{\rm SYM}^9=\mu_A^3\Lambda_2^6$.
Thus $\Lambda_{\rm YM}^{11}=m_{\tilde g}^2\mu_A^3\Lambda_2^6$
at leading log. This adds a second interpolation to control.

For a precise sufficient condition use $C_{m,A}(t)=
\langle A\Omega_m,e^{-tH_m}A\Omega_m\rangle$ for a common family
of matched, time-padded gauge words, with zero vacuum energy. Suppose
these correlators converge to the pure ones at the three times
$0,u,2u$ for a fixed physical $u>0$ along a sequence of heavy masses.
For every linear combination on a dense limiting span require one
common $q<1$, $q>0$, with
$$
 \liminf_{m\to\infty}
 \left[q C_{m,A}(0)-(1+q)C_{m,A}(u)+C_{m,A}(2u)\right]\ge0 .    \tag{2}
$$
In the limit the polynomial is $(1-x)(q-x)$ for $x=e^{-uH}$.
Positivity on a dense span excludes $q<x<1$ by the spectral theorem,
hence gives $\Delta\ge-\log(q)/u$ in the selected sector.
The polynomial removes the entire zero-energy space. Vacuum
uniqueness requires its own input. Compare the
[phase-transfer argument](https://github.com/arivero/OpenAI-YM-20261028/blob/092b65de3f6e6f3fff59f1410aa38833cec3966d/independent-review/reports/qcd-phase-gap-transfer.md).
Only a heavy subsequence is needed. Pointwise positivity of the gap
at every finite mass is too weak. For example $H_m=\operatorname{diag}
(0,1/(1+m))$ has a collapsing excitation. To see the failure with a
unique limiting vacuum, use instead $0\oplus(k+1/(1+m))$ acting on
$\mathbb C\oplus L^2(0,1;dk)$, where the second entry is multiplication.
All fixed-time matrix elements converge but the limiting spectrum
reaches zero continuously.

## 1. A fixed box can replace the spectral interpolation

Set $\hbar=c=1$. Fix a physical $T>0$ with spatial side $2T$ and
compare Euclidean time lengths $T$ and $2T$. Denote the smaller
four-volume by $V=8T^4$. Define
$$
 P=2\log Z_T-\log Z_{2T}.                                      \tag{3}
$$
A common local vacuum-energy density cancels. At the pure Wilson
endpoint $Z$ is the unnormalized Haar integral, and $e^{-P}$ is
the transfer purity. Under the hypotheses of the
[one-box criterion](https://github.com/arivero/ym-gap/blob/7f3ec87ca3851f3992b869af6d792c942b2e132c/notes/box-purity.md#2-a-rate-as-a-function-of-one-measured-number),
$$
 \liminf_{R\to\infty}\liminf_{a\downarrow0}P_{\rm YM}(a,R;T)
          \le\log(20/19)
 \quad\Longrightarrow\quad
 \Delta_\alpha\ge1/(5T)                                         \tag{4}
$$
in every selected phase. Here $a$ is the spacing and $R$ the
returning period. The two boxes must use the **same bare coupling
of that returning history**. The implication uses transfer positivity,
enlargement in all directions, and matching of the limiting observables.
We take that working derivation as an input. An arbitrary small-box
spectrum at an unrelated coupling cannot be substituted in (4).

Use periodic fermions in all directions for the auxiliary SYM
calculation. Thus $Z_t$ represents a graded trace. At zero mass
take the untwisted $SU(3)$ index $Z_t=3$ in the usual sign
convention, after any common vacuum subtraction
[Witten, §§3–4](https://arxiv.org/pdf/hep-th/0006010#page=14).
Consequently $P(0)=\log3$, much larger than the target
$0.051293\ldots$. The ordinary thermal purity also cannot exceed
$1/3$ if at least three ground states are present. Even a gap in
each pure vacuum would leave this obstacle. Along the periodic
interpolation $P$ is **not** a purity and can be negative.
We apply (4) only after all fermions are gone.

## 2. What the chiral relation actually fixes

Let $S$ be the chiral gluino bilinear in a convention with the
source term $-\int(uS+vS^\dagger)\,d^4x$ in the Euclidean action.
$u,v$ are independent analytic sources of dimension one. On the
real ray write $u=v=m/2$ and set the normalization of $S$ accordingly.
Choose the phase so that the chiral relation is $S^3=\Sigma^3{\bf1}$
in cohomology, $\Sigma>0$ of dimension three. The usual ring relation
is [Cachazo, Douglas, Seiberg and Witten, Eq. (2.13)](https://arxiv.org/pdf/hep-th/0211170#page=11).
Exactness modulo a sum over dotted supercharges does not by itself
give the single-charge collision prescription used below.

**Torus assumptions.** Use a common continuum prescription on both
boxes. Assume unbroken Ward identities at the origin with the
discrete chiral symmetry in the full index trace. Assume the
descent and collision relation of
[Xu v2, Eqs. (4.3)–(4.6) and Appendix A](https://arxiv.org/pdf/2612.20720v2)
on these periodic boxes, and the conjugate relations. For the
integrated products assume a source scheme in which extra same-chirality
contacts are absent or exponentiate into a common local volume term.
Require convergence of the generating series to the sources used below.
These are extra finite-volume hypotheses. They are not consequences
of a gap in one infinite-volume phase.

At distinct sites the normalized trace of $j$ chiral fields is
position independent. Indeed their derivatives are exact for the same
nilpotent action that kills the other insertions. Move three together,
use the local finite part and remove the exact term in the trace.
This reduces $j$ by three with multiplier $\Sigma^3$. For the
one- and two-field remainders discrete chiral symmetry gives zero.
Thus, writing $\omega=e^{2\pi i/3}$ and $V_t=t(2T)^3$,
$$
 \frac{Z_t(u,0)}{Z_t(0,0)}
  =\sum_{j\ge0}\frac{(u\Sigma V_t)^{3j}}{(3j)!}
  =\tfrac13\sum_{k=0}^2e^{u\Sigma V_t\omega^k}                  \tag{5}
$$
modulo the indicated local volume term. The conjugate axis gives
the conjugate expression.

A large source on just one axis does not remove a physical gluino.
For example a paired nonzero Dirac mode has a determinant factor
of the form $\lambda^2+uv$ after a choice of mass units. A chiral
source alone leaves that factor massless. We have to move off
the protected axes.

### Subtract the three branches before estimating the mixed product

Introduce the explicitly known reference
$$
 B_t(u,v)=\sum_{k=0}^2
       \exp\{\Sigma V_t(u\omega^k+v\omega^{-k})\},\qquad
 P_b=2\log B_T-\log B_{2T}.
$$
For real nonnegative $u,v$ the sum is positive, as seen by
expanding in powers and retaining terms with powers congruent
modulo three. We **define** this reference also off the axes.
There it need not equal the interacting partition integral.

Put $\mathcal E=P-P_b$. Assume a twice differentiable logarithm on the
source square $[0,h]^2$, or use $\log|Z|$ with the corresponding
real parts on a nonvanishing family. The fundamental theorem of
calculus in the two variables gives
$$
 \mathcal E(h,h)=\mathcal E(h,0)+\mathcal E(0,h)-\mathcal E(0,0)+
              \int_0^h\!\!\int_0^h \partial_u\partial_v\mathcal E\,du\,dv .
                                                                    \tag{6}
$$
The three axis terms vanish under (5) and the index normalization.
At cutoff retain their signed sum as an error. For linear sources
$\partial_u\partial_v\log Z_t$ is the integral over **both** sites
of the connected $S(x)S^\dagger(y)$ correlator. For nonlinear
counterterms include the negative expectation of the mixed action
derivative. Common bulk counterterms proportional to $V_t$ cancel
in (3). Use the same subtractions in the two boxes.

The first unprotected term is already explicit at the origin,
$$
 \partial_u\partial_v\mathcal E(0,0)=
 2\!\int_{T}\!\langle SS^\dagger\rangle_c
   -\!\int_{2T}\!\langle SS^\dagger\rangle_c+2(\Sigma V)^2,      \tag{7}
$$
where the integral notation includes both positions and matched
contacts. Each reference susceptibility at zero is $(\Sigma V_t)^2$.
The subtraction removes a contribution quadratic in the volume
from mixing the vacua. Exponential clustering of local operators in
one vacuum suggests an extensive connected remainder. To use it
here needs control of the finite torus, the mixed insertions,
the contacts and the entire small source square.

For example, set $h=2/(\Sigma V)$, $\Lambda_*=\Sigma^{1/3}$.
If $|\partial_u\partial_v\mathcal E|\le C\Lambda_*^2 V$ on the square, the
integral in (6) costs at most $C/[2(\Lambda_*T)^4]$.
This is one possible quantitative use of a supersymmetric gap.
The desired bound concerns a subtracted susceptibility and remains
to be proved.

A lattice test of (7) must include fermion contractions. For
$W=\operatorname{Pf}(CD)$, off its zeros,
$$
 \partial_u\log W=\tfrac12\operatorname{Tr}(D^{-1}D_u),\quad
 \partial_v\partial_u\log W=\tfrac12\operatorname{Tr}
     (D^{-1}D_{uv}-D^{-1}D_vD^{-1}D_u).
$$
The mixed derivative of $\log Z$ includes the average of the
second expression as well as the covariance of the two first
derivatives. A histogram of the first derivative alone misses
a term. For an example of a **different** torus prescription
see [Anber and Poppitz, Eqs. (1.6)–(1.7) and §6](https://arxiv.org/pdf/2509.00157).
A twist projection selecting one electric sector would need
a further comparison to the full untwisted Wilson box.

## 3. A numerical margin for the real mass path

For $u=v=h$, let $x=3h\Sigma V$. The reference gives
$$
 P_b(h,h)=2\log(1+2e^{-x})-\log(1+2e^{-2x}).                     \tag{8}
$$
This has the interpretation $x=T\,\Delta E_{\rm vac}$ for the
three linear branches with energy densities
$-m\Sigma\cos(2\pi k/3)$. See the small-mass result and the
continuity assumption in [Gaiotto et al., Eqs. (2.25)–(2.27)](https://arxiv.org/pdf/1703.00501#page=17).
The familiar three-branch expression is used here as a
subtraction. No exact three-state truncation is made.

The reference alone passes (4) when
$$
 1-76 e^{-x}-36e^{-2x}\ge0,\qquad
 x\ge\log(38+2\sqrt{370})=4.33690855\ldots .
$$
At $h=2/(\Sigma V)$, $x=6$, $P_b=0.00987822\ldots$. The
corresponding real mass parameter $m_*=4/(\Sigma V)$ is small in
units of $\Lambda_*$ if $T\Lambda_*$ is large. There is no need
to follow the two unfavoured vacua to infinite mass.

From this point choose any differentiable path of actions with
real gluino mass ending at the heavy lattice point of §4.
The two periods always use identical parameters. Include the
mass, gauge coupling, vacuum subtractions and any improvement
coefficients in the derivative. For path coordinate $s$ put
$$
 r_t(s)=\frac{1}{V_t}\partial_s\log |Z_t(s)|,\qquad
 P'(s)=2V\,[r_T(s)-r_{2T}(s)] .                                 \tag{9}
$$
For example the insertion on the gauge integral is
$\tfrac12\operatorname{Tr}(D^{-1}\dot D)-\dot S_g$ in the
Pfaffian representation, with a real part if necessary.
This formula assumes a nonzero partition integral and appropriate
differentiability. At zeros of individual Pfaffians differentiate
the integral directly. An uncontrolled zero of $Z$ would block
this particular interpolation.

**Sufficient condition.** On a common admissible refinement and
period sequence, let
$$
 \begin{aligned}
 E_{\rm start}&=|\mathcal E(h,0)+\mathcal E(0,h)-\mathcal E(0,0)|
       +\int_{[0,h]^2}|\partial_u\partial_v\mathcal E|\,du\,dv,\\
 E_{\rm path}&=2V\int_{s_*}^{s_H}[r_T(s)-r_{2T}(s)]_+\,ds ,
 \qquad [y]_+=\max(y,0).
 \end{aligned}
$$
Use the actual regularized functions throughout, including any
difference from the index. The endpoint must use the returning
pure Wilson action apart from the heavy Pfaffian. Suppose the
ordered upper limits on the same sequence satisfy
$$
 E_{\rm start}\ \le 0.010,\qquad E_{\rm path}\ \le 0.025 .       \tag{10}
$$
For the final step §4 gives $E_{\rm end}<0.0062$. Combining
(6), (8) and (9) gives
$$
 \limsup_R\limsup_a P_{\rm YM}
 \ \le\ 0.009879+0.010+0.025+0.0062
 \ <\ \log(20/19).                                               \tag{11}
$$
Thus the hypotheses of (4) would give a pure-theory gap at least
$1/(5T)$. The split in (10) is one choice. The total allowed
increase above (8) is $0.04141506\ldots$. A signed estimate for
the integral can improve the positive-part bound. Separate lower
limits of favourable estimates on unrelated sequences would not
suffice.

This is a fixed-volume test. It allows decreases of $P$ along
the path and requires no lower bound on every intermediate
infinite-volume gap. It still requires a genuine estimate,
independent of the unknown pure endpoint, of the excess response
between the two periods. Integrating a derivative and substituting
the unknown endpoint back into it would just restate (4).

**A weaker target than an exponential estimate.** Parameterize the
remaining path by a dimensionless $s$. For example, suppose for
arbitrarily large admissible $T$ on a common matched family that
$$
 [r_T-r_{2T}]_+\le T^{-4} f_T(s),\qquad
               \int_{s_*}^{s_H} f_T(s)\,ds=o(1).
$$
Then $E_{\rm path}=o(1)$ since $2V=16T^4$. A power saving
$f_T(s)\le(\Lambda_*T)^{-\epsilon} f(s)$ with $\epsilon>0$
and $f$ integrable uniformly over the paths would suffice.
Pointwise smallness at fixed mass leaves open a peak moving
with $T$ or the cutoff. The weaker integrated estimate also
requires care with the continuum limit. Under the extensive
bound after (7) and vanishing axis errors, one can then choose
one large **fixed** $T$ satisfying (10) before returning to the
infinite-volume problem. The existence of such a family of
bounds is open.

### A positive-trace alternative

If the graded trace is inconvenient after $s_*$, one can switch
to the ordinary thermal trace at that point. For a common
Hamiltonian let $p_t$ be its probability of odd parity in the
ordinary trace and suppose $p_T,p_{2T}<1/2$. Then
$$
 P_{\rm ordinary}-P_{\rm graded}
   =\log(1-2p_{2T})-2\log(1-2p_T)\le-2\log(1-2p_T).
$$
Count this cost in (11) and use antiperiodic time in the
remaining comparisons. In a differentiable Hamiltonian family
$P'_{\rm ordinary}=2T(\langle\dot H\rangle_{2T}
-\langle\dot H\rangle_T)$. Equivalently, writing
$w_i=e^{-T E_i}$ and $Z_t=\sum_i e^{-tE_i}$,
$$
 P'_{\rm ordinary}=
 -\frac{2T}{Z_T Z_{2T}}\!
 \sum_{i<j} w_i w_j(w_i-w_j)(\dot E_j-\dot E_i).                  \tag{12}
$$
The spectrum is ordered increasingly. At degeneracies take
one-sided slopes in the eigenbasis of the compressed variation.
The expression follows by pairing the two sums. Only shrinking
level separations can give a positive summand of the derivative.
No such sign rule follows from supersymmetry at the starting point.

## 4. A rigorous final step on the lattice

Use the unimproved Wilson operator in the adjoint representation,
with Wilson parameter one, $d_A=8$, and
$$
 D_\kappa=1-\kappa H,\quad
 H=2\sum_{\mu=1}^4(P_\mu^- U_\mu+P_\mu^+ U_\mu^\dagger),
 \quad P_\mu^\pm=(1\pm\gamma_\mu)/2,\quad
 \kappa=(8+2a m_0)^{-1}.
$$
Here $U_\mu$ denotes a unitary covariant shift with the boundary
sign included. See [Montvay, §§2–3](https://arxiv.org/pdf/hep-lat/0112007#page=9)
and the [Wilson–clover convention with the clover term set to zero](https://arxiv.org/pdf/1806.10894#page=6).
Normalize the Pfaffian to one at $\kappa=0$. Each sum of the two
projected shifts is unitary, so $\|H\|\le8$. For $\rho=8\kappa<1$
the real Pfaffian never vanishes and stays positive by continuity
from zero hopping. This argument makes no sign assertion near
the interacting critical Wilson mass.

On a box of $N$ lattice sites with all sides even and at least
six, odd hopping traces vanish by bipartiteness. The two-hop
trace vanishes by $P_\mu^-P_\mu^+=0$. Therefore
$$
 \begin{aligned}
 \log W_\kappa&=-\tfrac12\sum_{j\ge4}
                   \frac{\kappa^j}{j}\operatorname{Tr}H^j,\\
 |\log W_\kappa|&\le \frac{d_A N}{2}\frac{\rho^4}{1-\rho^2}.
 \end{aligned}                                                    \tag{13}
$$
The leading term is
$8\kappa^4\sum_p\operatorname{tr}_{\rm adj} U_p$ for unoriented
plaquettes counted once. Each plaquette has eight oriented starts,
spin trace $\operatorname{tr}(P_\mu^-P_\nu^-P_\mu^+P_\nu^+)=-1/2$
for $\mu\ne\nu$, a factor $2^4$ and coefficient $-1/8$.
After this term the analogous tail bound is
$d_A N\rho^6/[3(1-\rho^2)]$.

The pointwise log bound also bounds the log of the Wilson
expectation of $W_\kappa$. For $n=T/a$ the two site counts are
$N=8n^4$ and $2N$. With the same gauge law as in (4),
$$
 |P_\kappa-P_{\rm YM}|\le 2d_A N\frac{\rho^4}{1-\rho^2}
 \ <\ 0.0062\qquad\text{if}\quad \rho\le\frac{1}{12n}.           \tag{14}
$$
This applies with either spin structure. It is an inexpensive
bound on a very heavy final segment, where $am_0$ itself grows
with $n$. The comparison does not describe the physical
threshold region $\Lambda_{\rm YM}\ll m_{\tilde g}\ll1/a$.
Compare the analogous distinction in the
[Wilson sea-quark decoupling calculation](https://github.com/arivero/OpenAI-YM-20261028/blob/092b65de3f6e6f3fff59f1410aa38833cec3966d/independent-review/reports/heavy-quark-decoupling.md).
All adjustment of the gauge coupling to its final value must
already be included in (9).

### A less restrictive endpoint with a matched plaquette term

The cutoff dependence in (14) can be weakened if the path in (9)
is allowed to change one additional coefficient. End that path at
the gauge action $S_{\rm W}+8\kappa^4\sum_p\operatorname{tr}_{\rm adj} U_p$
with the heavy Pfaffian still present. The extra term in the action
cancels the full fourth-order contribution to the logarithm of the
integrand on every configuration. Let $P_{\rm adj}$ denote (3) at
this modified endpoint. The remainder estimate following (13) gives
$$
 |P_{\rm adj}-P_{\rm YM}|
 \le \frac{4d_A N}{3}\frac{\rho^6}{1-\rho^2}
 \le \frac{256}{3\cdot5^6}\frac{1}{1-1/(25 n^{4/3})}
 <0.0055,\qquad \rho\le\frac{1}{5n^{2/3}} .
 \tag{15}
$$
Here $n\ge6$ is even. The factor four counts two short boxes
and the double volume of the long one. The last inequality follows
already from $n^{4/3}>10$. In particular $am_0=4(\rho^{-1}-1)$
can grow as $n^{2/3}$ instead of $n$. This variant replaces the
endpoint specification in (10). Include the derivative of the added
term in the path cost. Positivity of the final Wilson transfer is
used only after both modifications have been removed. Nothing here
establishes a positive transfer for the modified action or reduces
the cost of crossing the physical mass threshold.

## 5. A control that preserves all the chiral data

Here is a test of the logical use of the chiral calculation.
Tensor the three reference branches with a boson and a fermion
oscillator. In units of a fixed energy $M$, take
$$
 E_b/M=(1+uv/M^2)^{-1},\qquad E_f/M=1+uv/M^2 .
$$
At zero source these oscillators form an exact supersymmetric
pair with excitation energy $M$. On both chiral axes the
oscillators cancel identically in the graded trace. At real positive
mass the extra factor is
$(1-e^{-tE_f})/(1-e^{-tE_b})$. Its contribution to (3) is
$$
 \log\coth(TE_b/2)-\log\coth(TE_f/2).
$$
It starts at zero and grows without bound as the fermion
decouples and the boson softens. Replacing $E_b$ by the constant
$M$ leaves the axes unchanged and gives a gapped boson instead.
These finite-volume models isolate the missing estimate. They
are not proposed gauge theories. In a separate field-theory
example a small periodic circle can actually undergo a centre
transition as the adjoint fermion mass is changed
[Poppitz, Schäfer and Ünsal, Eqs. (2.36)–(2.39)](https://arxiv.org/pdf/1205.0290#page=14).
For the same group as our proposal, [Poppitz, Schäfer and Ünsal,
§3 and Figs. 4–5](https://arxiv.org/pdf/1212.1238#page=13) find a first-order
centre transition in the small-circle $SU(3)$ effective potential at
$\theta=0$. Neither compactified calculation decides the transition
question on $\mathbb R^4$ or the finite-box estimate (10).

### What would change the status?

The first calculation is the subtracted susceptibility (7)
on both periods in one normalization, with a bound on its
continuation across $0\le u,v\le2/(\Sigma V)$. Even success
there leaves the **excess** gluino and gauge-action response (9)
on the remaining real path. The most useful quantity to control
is the upward variation of the period difference. Large
volume-proportional terms in either one-point function need
never be bounded separately. A gap at the supersymmetric origin
supplies no known estimate of that variation.

The [subsequent YM-gap study, §§1, 4 and 4A](https://github.com/arivero/ym-gap/blob/4a3985558ed40750bc3d8025e7739af476731620/notes/baryon-charge.md#1-check-of-the-starting-calculation)
identifies the December draft by its digest and develops sufficient
bounds for the first cost in (10), conditional on extra local and
thermal estimates. Its labels G5–G11 match (5)–(11) here. The second
cost in (10) still needs an independent estimate along the matched path.

The [reproduction script](gluino_decoupling.py) checks (5)–(8)
in the reference model, the thermal pair identity, the Wilson
projector traces, the constants in (14) and the two oscillator
controls. Equation (15) follows directly from the sixth-order remainder. It makes no measurement of the Yang–Mills gap.

~~~sh
python3 gluino_decoupling.py
~~~
