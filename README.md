# PionGap

**Can we start with pions alone, remove the short-distance cutoff, and recover the same physics as a theory of quarks and gauge fields? Where would that argument need a mass gap?**

There are three different achievements here. We can construct a continuum pion theory without quarks. We can sometimes show that pion measurements reproduce an entire sector of a quark theory. And we can sometimes determine the lowest excitation from pion measurements. Each requires its own proof. In particular **an interacting, autonomous four-dimensional continuum theory of the standard nearest-neighbour chiral action remains open here**. So does the pure Yang–Mills gap.

**The main gap reduction.** In a relativistic vacuum where the total energy density generates translations of every local field, let $M_{00}$ be the exponential rate of its connected correlation at the same spatial point. We derive $M_{00}/2\le\Delta\le M_{00}$. Proving $M_{00}>0$ would suffice for the [full Yang–Mills gap](#one-measurement-equivalent-to-positivity-of-the-full-gap). The estimate does not require the energy density to create every state.

[First example](#one-example-to-keep-in-mind) · [Continuum proofs](#what-each-continuum-proof-establishes) · [Four dimensions](#what-changes-in-four-dimensions) · [Yang–Mills reduction and open estimate](#how-the-pion-proofs-could-help-with-yang-mills) · [Models by gauge group](models/README.md) · [Teaching notes and exercises](#reading-guide) · [Open questions](NEXT.md)

The [signed Astra 6.3 edition of 12 December 2026](releases/2026-12-12/README.md) collects thirteen manuscripts, the original prediction and the supporting calculations. The [Yang–Mills research handoff](https://github.com/arivero/ym-gap) takes up the open Wilson estimate for the total energy density.

## A first reading of the proofs

A **pion** can be a coordinate in an action specified from scratch, or a measurement made in a microscopic theory, such as a smeared pseudoscalar quark bilinear. The second definition already assumes the microscopic theory exists. Restrict its vacuum correlations to pion measurements and positivity follows automatically. Constructing the first theory independently and then matching the two is the harder direction.

Throughout, **ultraviolet** means the short-distance limit and **infrared** means the long-distance limit. A continuum ultraviolet construction needs a definition at every resolution. A positive gap asks whether there is an empty energy interval directly above the vacuum. These two limits can behave quite differently in the same model.

Our simplest independent example has one matrix per lattice site,

$$
 U_x=\sigma_x\,1+i\boldsymbol\tau\cdot\boldsymbol\pi_x,\qquad
 \sigma_x^2+|\boldsymbol\pi_x|^2=1 .
$$

Here $\boldsymbol\tau$ are Pauli matrices. The three pion coordinates and the sign of $\sigma$ specify a point of $SU(2)$. This group describes the possible values of a field. There are no colour links or quarks in the integral. The simplest bond favours neighbouring spins pointing the same way. A source $h\sigma$ selects a direction. The continuum measurements average these spins over **fixed physical regions** and rescale their amplitudes as the spacing $a$ tends to zero.

To read a proof, ask four questions.

1. **What survives at short distance?** Remove $a$ at fixed physical measurements. A model can reproduce low-energy data at one cutoff and still lose all interactions as the cutoff rises.
2. **Do the pions interact?** Subtract the three products of two-point functions from a centred four-pion correlation. A nonzero remainder at separated points distinguishes the fields from Gaussian fields. Proving scattering requires additional work.
3. **Which states can the measurements create?** A *history* is a product of fields inserted at different times. Matching every inner product makes the dictionary an isometry. It covers the target sector only if the resulting states span it after closure.
4. **How low does the spectrum go?** Take the vacuum energy to be zero. The mass gap $\Delta$ is the infimum of the positive energies. Check the box size and the time direction. A discrete spectrum at fixed length can develop arbitrarily low excitations as the length grows.

The vacuum here has zero matter density. Comparing iron and nickel by binding energy **per nucleon** presupposes baryons. Nuclear ground states at fixed baryon number and the onset of matter at a chemical potential answer different questions from the first excitation above this vacuum. [Where nuclear mechanics enters](#from-fields-to-nuclei)

### One example to keep in mind

For a vacuum-subtracted state $v$, Euclidean time gives

$$
 C_v(t)=\langle v,e^{-tH}v\rangle=\int e^{-tE}\,d\nu_v(E),\qquad
 -\lim_{t\to\infty}\frac{\log C_v(t)}{t}=\inf\operatorname{supp}\nu_v .
$$

The slowest exponential present wins. A state of energy one that has zero overlap with $v$ contributes nothing, even if a state of energy two is easy to see. A measured rate therefore gives an **upper bound** on the full gap. Proving a lower bound means ruling out every lighter state, including those invisible to this measurement.

In [two-dimensional electrodynamics](papers/schwinger-pions/paper.md#6-a-positive-pion-threshold-hiding-a-gapless-theory) two massless Dirac flavours give a relative field of mass $\mu$ and a singlet of mass $M$. Close the singlet gap at fixed $\mu>0$. One pion density still decays with threshold $\mu$. A centred **pair** of pion densities has a $t^{-4}$ tail, exposing the gapless sector. Now close the relative gap at fixed $M>0$. The one-field theory still reproduces every state and every projected pion insertion below the first singlet energy, even though the large-volume gap vanishes. It is the energy of the **omitted** states that protects this description.

[Interactive lesson with two mass sliders and exact correlations](papers/schwinger-pions/lesson.html) · [Check the formulas and controls](papers/schwinger-pions/check_lesson.py)

Try $M=0.3$ and $\mu=1.5$ in the [standalone HTML file](https://raw.githubusercontent.com/arivero/piongap/main/papers/schwinger-pions/lesson.html). The full gap is $0.3$, the lowest energy visible to all pion histories is $0.6$, and the one-density rate is $1.5$. Moving $M$ to zero leaves the one-density rate unchanged. The pair now has no exponential gap. The lesson runs offline in a browser after download.

## What each continuum proof establishes

$D$ counts space **and** time. A continuum construction, a formula for the gap if a limit exists, and a finite-box energy calculation have different scopes.

### Starting from compact pion fields alone

| Action and limit | What is proved | What the result leaves open |
|---|---|---|
| [Quantum rotor in $0+1$ dimensions](lattice/pion-spin/paper.md#7-a-non-gaussian-continuum-trajectory-in-one-dimension) | At finite stiffness the same compact action has a non-Gaussian continuum limit and a positive gap. With the second-moment mass set to 2 on a unit circle the computed vacuum gap is about 1.924. | A mass from a finite-period Fourier ratio differs from an energy on an infinite time axis. There is no spatial scattering in quantum mechanics. |
| [Nearest-neighbour action with divergent stiffness](lattice/pion-spin/paper.md#2-a-direct-continuum-construction-with-divergent-stiffness), any $D$ | An explicit large-alignment trajectory gives a free massive triplet. Its cylinder gap tends to $m$ and the subsequent infinite-space limit retains that gap. | The pion interaction disappears. In $D>2$ taking $m$ to zero after the volume limit gives gapless free fields. |
| [Nearest-neighbour transfer on an infinite-time cylinder](lattice/pion-spin/gap.md#5-a-direct-lower-bound-and-an-equivalence-with-susceptibility), finite spatial graph | One transverse pion sum gives the full gap, including the scalar sector. On homogeneous tori at fixed temporal coupling a uniform gap is equivalent to bounded transverse susceptibility. | This is a regulated theorem. In physical units the rate must be divided by the time spacing. Ordinary susceptibility need not stay bounded under refinement. |
| [After removing the cutoff](lattice/pion-spin/gap.md#8-the-gap-of-the-limiting-field-from-one-local-pion), any $D$ under the spin hypotheses | For a reflection-positive limit with common normalization, bounded local moments and a nonzero pion state, **one fixed nonnegative pion smear** gives the full spin-field gap. At exactly zero source the even excited spectrum starts at least twice as high. | This identifies the rate to prove. It allows a zero rate and assumes the limiting field theory. It gives no such single-field assertion for gluons. |
| [Nearest-neighbour action at finite stiffness](lattice/pion-spin/paper.md#5-removing-the-volume-cutoff-as-well), fixed and growing physical boxes | There are subsequential reflection-positive field limits. The ratio $R=\chi_L/\chi_T$ of longitudinal and transverse susceptibilities tends to one precisely when the limiting fields are Gaussian. A surviving deficit gives a connected four-pion correlation on separated supports. | A physical gap requires a positive exponential moment of the time displacement in the limiting pion covariance. The ratio alone gives no such tail bound. Full rotation invariance and uniqueness of the continuum limit are separate issues. |
| [Longer positive bonds, Theorem 1](papers/pion-range/paper.md#3-finite-stiffness-and-a-gaussian-continuum-theory), $D\ge2$ | A quark-free route to a **free** massive continuum triplet with finite two-point stiffness and gap $m$. The full spin law also has an independent scalar of mass $m$. In $D>2$ taking $m$ to zero afterwards gives gapless free pions. | The three pions alone miss the scalar states even though they have the right gap. |
| [Mass generation from the constraint, Theorem 2](papers/pion-range/paper.md#4-a-mass-from-the-spin-constraint-including-in-four-dimensions), $D>2$ | With $b=B/a$ and zero bare quadratic mass, the full regulated gap tends to $\sqrt{c_D}/B$. In $D=4$ this is $0.39361579\ldots/B$, even at zero source. The limit is Gaussian. | $B$ sets a physical scale. The bond length grows in lattice sites while shrinking in physical units. This changes the ultraviolet prescription. |
| [Interacting construction, Theorems 3 and 4](papers/pion-range/paper.md#5-a-nonzero-coupling-in-two-dimensions), $D=2$ | With a different mass adjustment the same spin variables give the four-component Wick-ordered quartic field. At weak coupling the plane limit has a unique reconstructed vacuum, a positive gap and a nonzero connected four-pion function. | A collective longitudinal field survives. The construction proves an interaction of the fields and does not compute a scattering matrix. |

The [matched comparison](papers/pion-range/paper.md#7-matching-a-mass-and-a-stiffness-while-changing-the-interaction) makes the distinction concrete. An interacting and a free theory can have the **same positive gap and stiffness**. A four-pion measurement distinguishes them. The estimates also cover [other spheres](papers/pion-range/paper.md#appendix-c-other-numbers-of-pion-coordinates), including the five transverse fields of the two-colour doublet symmetry pattern.

[Nearest-neighbour study PDF](lattice/pion-spin/paper.pdf) · [Gap proof PDF](lattice/pion-spin/gap.pdf) · [Continuum constructions PDF](papers/pion-range/paper.pdf) · [Numerical checks and reproduction](papers/pion-range/)

### Can pions recover the scalar that appears in the limit?

In the free triplet example, the scalar is independent. At zero source in the interacting example, a reflection reverses the scalar while fixing the pions, so every odd scalar state stays hidden. At weak positive coupling **and** nonzero source in the two-dimensional quartic limit, the answer changes. The [local reconstruction proof](papers/longitudinal-pion/paper.md) first recovers the scalar square from a nearby pair of pion insertions. Splitting two such squares and subtracting the known short-distance terms recovers the scalar itself. At most four pion factors suffice for a single scalar insertion. Arbitrary histories then span the full vacuum Hilbert space.

The proof uses the field equation and short-distance estimates. It needs no positive lower bound on the gap. Within that model family, separated pion two- and four-point measurements determine the quartic coupling, reference mass and magnitude of the source. Its sign is a choice of longitudinal orientation. [PDF](papers/longitudinal-pion/paper.pdf) · [Subtraction checks](papers/longitudinal-pion/checks.py)

The [spin-block comparison](lattice/pion-spin/paper.md#appendix-when-is-the-ultraviolet-problem-literally-a-scalar-one) gives another way to relate these models. Several unit spins can fluctuate in their **sum** even though each has fixed length. Taking the number of spins per cell to infinity first yields a four-component quartic scalar measure and its finite-box transfer spectrum in any dimension. This extra limit is why proving a result for the scalar measure would still leave work for the one-spin chiral action.

### Starting from quarks, gauge fields or prescribed microscopic moments

| Theory | Continuum conclusion | Limit on the gap inference |
|---|---|---|
| [$1+1$ dimensional $U(1)$](models/u1_nf1_2d_schwinger/) and [$U(1)\times U(1)$](papers/schwinger-pions/paper.md#three-different-thresholds) | Bosonization identifies the stated charge and flux sectors. One massless Dirac flavour gives the anomalous scalar of mass $e/\sqrt\pi$. With two massless flavours and $M,\mu>0$, the bulk full gap is $\min(M,\mu)$ and the neutral pion-history gap is $\min(2M,\mu)$. | These are bosonic representations of specified microscopic theories. Boundary conditions, winding numbers and projections matter. |
| [Open one-flavour $SU(3)$ colour chain](papers/fixed-box-continuum/paper.md), $1+1$ | At fixed length the regulated excitation energies converge to a Hamiltonian with compact resolvent. At zero quark mass the [exact charge tower](papers/fixed-box-continuum/massless-charge-tower.md) gives a neutral excitation at $\pi/L$ and the [lowest baryon](lattice/staggered-hadrons/light-chain.md) costs $3\pi/(2L)$. In a growing box at fixed $mg^2L^3$ the [neutral meson window](papers/fixed-box-continuum/meson-window-coverage.md) converges to a two-body problem whose levels finitely many density modes detect. | The neutral gap is **at most** $\pi/L$ at zero mass. A fixed-length proof supplies no positive bulk gap at positive quark mass. This one-species model has no flavour triplet. |
| [Four-dimensional six-flavour pseudoscalars](papers/pion-uv/paper.md#4-a-four-dimensional-answer-for-actual-pseudoscalar-fields) | Restricting the specified continuum quark theory gives an all-scale pion subtheory without a gap assumption. A [Ward identity](ward-spectral-weight.md) excludes a massless atom and suppresses soft weight. | Arbitrarily small positive masses are still allowed. Identifying this subtheory with an independent pion action requires a field dictionary. |
| [Free Dirac cycles](papers/pion-loops/paper.md), $D\ge2$ | If all connected pion moments have the specified cycle form, positivity restricts the allowed copy counts. At least three flavours force an integer. The massive neutral free threshold is $2m$ and the massless one is zero. | This reverse implication uses the complete moment formula. Neither a gap nor consistent bosonic fields alone force a microscopic gauge connection. |

## What changes in four dimensions?

With a fixed physical mass and stiffness the quartic scalar coupling is marginal in $D=4$. The same loop integral that is ultraviolet finite below four dimensions grows logarithmically in four. For the [specified positive longer bonds](papers/pion-range/paper.md#appendix-a-how-much-can-the-bonds-be-shortened) we can prove more than power counting. For $b=a^{-\alpha}$ with $2/3<\alpha<2$, **every matched branch** has a Gaussian limit. The result requires a range diverging in lattice sites. The nearest-neighbour action is still a separate problem.

**A restriction on an interacting limit.** In the [nearest-neighbour study](lattice/pion-spin/paper.md#6-a-spectral-obstruction-which-starts-in-four-dimensions), a relativistic non-Gaussian limit with the stated positive mass and stiffness conditions requires the cumulative pion and longitudinal spectral weights to reverse their ordering somewhere. The difference of the two position-space propagators has a uniform bound. A light pion pole and a heavier scalar pole of equal residue would violate it logarithmically in four dimensions. In two and three dimensions their difference stays finite at short distance.

**What the simulations test.** Measure a dimensionless connected four-pion coupling $g_4$ while reducing the lattice spacing at fixed physical size. On a box six correlation lengths wide, the coarsest to finest change was $+0.013\pm0.004$ in 2D, $-0.039\pm0.021$ in 3D and $-1.468\pm0.105$ in 4D. The last decrease is substantial. The data do not determine the limiting coupling. The [matched ensembles, errors and code](lattice/pion-spin/) keep finite-size variations separate from refinement.

In a [separate four-dimensional prediction](https://github.com/arivero/piongap/blob/b4177f05d0dd645240fb02804975aa532c4afb13/lattice/pion-spin/prediction.json), the physical box was two correlation lengths wide. Starting at $24^4$, the leading logarithm predicted $g_4(48)=4.467\pm0.044$, while no change predicted $4.847\pm0.052$. The [measurement](lattice/pion-spin/paper.md#what-the-separate-four-dimensional-run-tests) gave **$4.457\pm0.127$**. This favours weakening on that step. The errors are statistical and do not include higher orders or lattice artefacts.

![Four-pion measurements for boxes four and six correlation lengths wide, with an independent Fourier test.](lattice/pion-spin/volumes.png)

A different test asks whether the short-distance correlations are even compatible with the proposed quark fields. In the [specified six-flavour comparison](papers/pion-uv/paper.md), the normalized alternating four-point function for two real pion directions approaches $-1391/331776$. The direct spin-coordinate moment is nonnegative. At one common short-distance scale the pion words recover $9/17$ of the total shear norm squared. The order of taking the limit and closing the span matters. [Spin traces](papers/pion-uv/shear.py) · [PDF](papers/pion-uv/paper.pdf)

Four dimensions also supply a third spatial spin axis and change whether a two-body state binds. In the [leading two-colour electric model](papers/four-dimensions/paper.md) the bound state disappears at an interplane hopping ratio of $0.26574534\ldots$. This threshold concerns two-body dynamics at fixed cutoff. [PDF](papers/four-dimensions/paper.pdf) · [Rational threshold test](papers/four-dimensions/binding.py)


## How the pion proofs could help with Yang-Mills

Pure Yang–Mills has **no quark flavours and no pion triplet**. A proton, a nucleus and a quark bilinear all belong to other problems. The part worth transferring is the way the proofs handle invisible states, field normalization and long times.

### One measurement equivalent to positivity of the full gap

There is a way to narrow the Yang–Mills problem considerably. Use the **total energy density** $T_{00}$ whose spatial charge generates time translations of every local field. For the [continued stress in the Wilson construction](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/VacuumReconstruction.lean#L52-L88), take the Euclidean time-time component $T^E_{44}$ in the same vacuum phase. Measure at the **same spatial point**, keeping all spatial momenta. Write

$$
 C_{00}(t)=\langle T^E_{44}(t,\mathbf0)T^E_{44}(0,\mathbf0)\rangle
                  -\langle T^E_{44}\rangle^2,\qquad
 M_{00}=-\lim_{t\to\infty}\frac{\log C_{00}(t)}t .
$$

[A momentum window for the vacuum energy gap](papers/sharp-support/paper.md) proves the factor two directly with displaced Fourier cones. At any fixed momentum resolution the total energy density detects positivity of the full gap. [Article PDF](papers/sharp-support/paper.pdf) · [Checks](papers/sharp-support/check.py) · [External review](https://github.com/arivero/piongap/issues/7)

**Review status (17 December 2026).** New result, reviewed by models only: Fable 5.2 and Opus 5.5 found the window theorem, the older factor-two theorem below and the half-window supplement correct under their stated hypotheses ([consolidated record in #7](https://github.com/arivero/piongap/issues/7)). The causal support lemma is of Jost–Lehmann–Dyson and Asgeirsson type ([Kuckert, arXiv:math-ph/0002040, §2.2](https://arxiv.org/abs/math-ph/0002040); [Bros and Epstein, arXiv:hep-th/0204118, Property A](https://arxiv.org/abs/hep-th/0204118)). The search found no earlier bound of the full gap by half the energy-density threshold. No human expert has reviewed these papers.

[Half the window suffices for a state at rest](papers/sharp-support/half-window.md) is a supplement by Fable 5.2 xmax. Keeping the whole region where the second ordering vanishes, no joint spectral point has $E\lt M_\Lambda/2$ and $E+\lvert\mathbf a\rvert\lt2\Lambda$. The theorem above is the case $\lvert\mathbf a\rvert\le E$, and under boost invariance every mass obeys $m\ge\min(2\Lambda,M_\Lambda/2)$. One step of the argument is new; a [second reading by Opus 5.5](https://github.com/arivero/piongap/issues/7#issuecomment-7782989125) found it correct. [Geometry check](papers/sharp-support/half_window_check.py)

Our [energy-density threshold theorem](papers/energy-density-gap/paper.md) gives

$$
                \boxed{\quad M_{00}/2\le\Delta\le M_{00}.\quad}
$$

Thus **a strictly positive exponential rate in this one correlation is equivalent to a positive physical gap**. The deduction uses locality, the relativistic spectrum and the released local translation identity in infinite space. A finite periodic lattice alone lacks the required boost symmetry. Proving that rate on the four-dimensional Wilson trajectory remains open. [Proof PDF](papers/energy-density-gap/paper.pdf) · [Causal geometry and checks](papers/energy-density-gap/geometry.py)

Why can this field detect a problem that an ordinary pion or a glueball probe could miss? Suppose a local word had weight at positive energies below $M_{00}/2$. In a suitable frame, locality and the forward energy cone would force the commutator of that word with the energy density, tested against a low-energy packet, to have no frequency support near zero four-momentum. But the spatial integral of the commutator generates the time derivative of the word. It cannot vanish on every such excitation. [The proof of this step](papers/energy-density-gap/paper.md#2-a-causal-support-lemma) includes spatially extended measurements.

The factor of two is necessary. A free scalar of mass $m$ and the theory restricted to its even fields have identical energy-density correlations starting at $2m$. Their full gaps are $m$ and $2m$ respectively. Even a perfect measurement of this correlation need not give the exact value of the full gap. Two details matter in applications.

* The [stress trace](glue-trace-matching.md) can miss a massless traceless sector. The theorem uses the component implementing **time translations**. Integrating over space to project onto exactly zero spatial momentum can also kill the vacuum transition.
* In a theory with quarks, [Corollary 4](papers/energy-density-gap/paper.md#6-what-a-pion-theory-would-have-to-recover) gives a sufficient target for pion equivalence. If the pion histories detect every open energy interval below $E_\ast$ where the total energy density has weight, then $\Delta\ge\min(\Delta_\pi,E_\ast)/2$. This could transfer a gap without reconstructing every charged state. The interval-by-interval coverage remains to be proved for QCD.

### A test that works without a local translation density

Pick the physical gauge-invariant vacuum space and let $v_j$ be a countable total family of states prepared by smeared gauge-invariant field histories, with the entire ground space projected out. Combine their positive autocorrelations into a function with a finite positive spectral measure,

$$
 C_*(t)=\sum_{j\ge1}\frac{2^{-j}}{1+\lVert v_j\rVert^2}
                      \langle v_j,e^{-tH}v_j\rangle .
$$

For a nontrivial excited space the following are [equivalent gap tests](lattice/pion-spin/gap.md#7-after-cutoff-removal).

* The physical spectrum has a gap $\Delta>0$.
* For **one** $\mu>0$, the integral of $e^{\mu t}C_\ast (t)$ over positive time is finite.
* All $b_n=\int_0^\infty t^{2n}C_\ast (t)\,dt/(2n)!$ are finite and the ratios $b_{n+1}/b_n$ have a **common** finite upper bound. Their supremum then equals $1/\Delta^2$.

Why use a total family? Positive spectral weights cannot cancel. Every open energy interval containing states contributes to one of these readings. The pion proof earns the right to use one field by controlling the scalar and all other sectors. For pure gauge theory even a successful gap calculation in the [stress trace](glue-trace-matching.md) needs a coverage argument before it can replace the whole family.

**What a new proof would have to supply.** The [November Wilson construction](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/README.md) removes the cutoff at fixed volume and takes an admitted infinite-volume subsequence. Its [low-energy and Euclidean-time estimates](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/EveryPhase/Extension.lean#L44-L68) bound the positive weight below $u$ by $C_v u^2$ and the vacuum-subtracted reading by $C'_v/t^2$ for the stated words. A density proportional to $E\,dE$ near zero obeys both bounds and has no gap.

The longer-bond pion proof gives a strategy. It first bounds fluctuations inside a finite region, then controls a covariance between distant regions, and finally proves that the decay rate remains positive in physical units. A gauge calculation has to do this on the actual Wilson measure, with Gauss's law and the same order of limits. The positive curvature estimate for the spin integral uses a single-site potential that the plaquette action does not share. The [finite-volume spectral test](spectral-matching.md#2-a-certificate-in-the-physical-hilbert-space) gives a second route if an independent heat trace can bound the weight missed by the chosen operators.

### Three sufficient Wilson estimates and one exact vacuum criterion

The [Wilson gap study](papers/ym-gap/paper.md) develops three sufficient routes for pure $SU(N)$. The [energy-density version](papers/energy-density-gap/paper.md#a-sufficient-estimate-with-one-type-of-lattice-insertion) needs only one matched field label and pays the factor of two in the lower bound. All three use the same physical time direction as the continuum reconstruction. **The estimates needed on the weak-coupling four-dimensional trajectory remain unproved.** [PDF](papers/ym-gap/paper.pdf) · [Finite checks](papers/ym-gap/checks.py)

1. **Control slow fluctuations of the links.** The pion construction converts a bound on derivatives in configuration space into decay between spatially separated measurements. For Wilson links, [Theorems 1 and 2](papers/ym-gap/paper.md#3-a-locality-estimate-for-configuration-space-derivatives) give a precise replacement. With the action and metric in the paper, a lower bound $c\beta a^2$ on the Langevin generator for gauge-invariant functions with zero time-translation average would imply a physical gap of at least $\tfrac12\sqrt{cN/6}$. The Langevin evolution is an auxiliary probability calculation. Only the resulting decay concerns the physical Hamiltonian. A weaker test asks whether the matched time differences have vanishing projection on the slower modes.
2. **Predict the missing time slices.** Keep every other slice of spatial links at physical spacing $h$ between neighbouring slices. Predict a centred reading on the even slices from the odd ones. If the best prediction retains at most a fraction $q^2<1$ of its variance uniformly for the [specified class of readings](papers/ym-gap/paper.md#6-an-alternative-using-only-conditional-distributions-of-time-slices), the gap is at least $\operatorname{arcosh}(1/q)/h$. This can be proved on a [pure $SU(2)$ Wilson circle in $1+1$ dimensions](papers/ym-gap/paper.md#the-two-dimensional-wilson-circle). Optimizing the time spacing recovers the exact $3g^2 L_s/8$ at fixed spatial circumference $L_s$. The surviving degree of freedom there is a holonomy. Four dimensions have local propagating modes as well.
3. **Resample whole regions conditionally.** An exact heat bath draws new links inside a region with the outside fixed. [Theorem 5 and Corollary 6](papers/ym-gap/paper.md#9-exact-conditional-updates-on-links-and-overlapping-blocks) show that the square-root conversion works here too. A single-link threshold proportional to $a^2$ can give a positive physical rate. For blocks of fixed physical size use overlapping updates. Otherwise two sites on opposite sides of a boundary can almost determine one another and suppress the relaxation of a genuine massive signal. [Proposition 7](papers/ym-gap/paper.md#an-exact-test-of-the-interfaces) computes the full auxiliary gap in a massive Gaussian chain. In the continuum limit the disjoint gap vanishes, while updating each pair of neighbouring cells at rate $1/2$ gives $(1-1/\cosh(m\ell))/2$ for cell length $\ell$. Whether the required slow weight disappears in four-dimensional Wilson theory remains open.

**Which version is actually equivalent?** In the [reconstructed vacuum](papers/ym-gap/paper.md#7-an-exact-alternating-time-criterion-in-the-vacuum), put arbitrary prepared physical states at the time labels and form linear sums on each grid. The largest normalized overlap between even and odd sums is exactly $1/\cosh(h\Delta)$. It is strictly below one precisely when the gap is positive. Allowing arbitrary nonlinear functions of many slices in the periodic Wilson test above makes that test stronger. A [finite counterexample](papers/ym-gap/paper.md#why-the-bound-is-sufficient-and-can-be-too-strong) shows why the distinction matters.


### Research context on 12 December 2026

The [December 12 update to `openai/math`](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026) added twelve manuscripts with results reported on transcendence, Diophantine problems and zeros of Dedekind zeta functions. The [last manuscript's statement](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L87-L108) concerns zeros in a complex strip. The Wilson estimate we need concerns the support of a physical energy measure. The new manuscripts supply no such estimate, and none of our proofs depends on the new arithmetic claims.

The directly relevant comparison in the same catalogue is the earlier [family 215](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/overview.tex#L525). Here the numeral in $O(N)$ counts **spin components**. Both models live in **two spacetime dimensions**. The [three-component manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/massive-continuum-o3.pdf) reports a non-Gaussian massive continuum theory. The [four-component manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/exact-mass-o4.pdf) reports the full zero-field lattice gap $m_{\rm lat}\sim32e^{\pi/4-1/2}\sqrt{\beta}\,e^{-\pi\beta}$. Its finite-graph comparison is an input to the method in our [smeared-field proof](lattice/pion-spin/gap.md#8-the-gap-of-the-limiting-field-from-one-local-pion). A mass asymptotic specifies how to choose a physical spacing. Convergence of all renormalized fields is an additional construction.


## Three tests of pion–quark equivalence

| Test | Result | Scope |
|---|---|---|
| Can an independently specified pion action reproduce all states below a cutoff? | The relative scalar of two-flavour electrodynamics does so below the first singlet energy, even when the pion gap closes. A single pion insertion and a pair see different thresholds. [Derivation](papers/schwinger-pions/paper.md) · [PDF](papers/schwinger-pions/paper.pdf) | Continuum $1+1$, massless Dirac fields, $U(1)$ and $U(1)\times U(1)$, specified flux and flavour sectors. |
| Can a pion Hamiltonian predict an interaction? | In the maximal-isospin two-pair band, $SU(3)$ gives repulsion. For $SU(2)$ the diquark channel gives attraction. The bound pair survives in one and two spatial dimensions. In three the shift vanishes as inverse volume. [Derivation](papers/two-pion-energy/paper.md) · [PDF](papers/two-pion-energy/paper.pdf) | Electric lattice Hamiltonian at weak hopping in $1+1$, $2+1$ and $3+1$. The particle numbers are conserved separately. |
| Do local pion densities and all their products at different times generate the neutral quark theory? | The equal-mass triplet suffices in three spatial dimensions. In one and two a symmetry hides states. Splitting the masses or adding the singlet restores completeness in the stated cases. [Proof](papers/pion-algebra/paper.md) · [PDF](papers/pion-algebra/paper.pdf) | Spatial Wilson Hamiltonian with compact $U(1)$ or fundamental $SU(c)$, fixed spacing. The large-volume theorem covers two and three spatial dimensions under its stated hypotheses. |

![A central electric energy changes the sign of the two-pion shift on a bond. On larger two-colour lattices the leading binding survives in one and two spatial dimensions.](papers/two-pion-energy/crossing-and-binding.png)

**What remains open in four-dimensional QCD.** Reconstructing the neutral theory from all microscopic pion measurements does not identify a particular chiral Lagrangian with it. We still need a continuum operator dictionary, a bound on omitted states or their couplings, and control of the errors in the same physical limit. The November 2026 massive-QCD construction supplies one microscopic starting point. The physical mass gap remains open.

## Reading guide

**Start here for students.** The teaching edition of *From Dirac gauge theories to mesons and baryons* develops the distinction between confinement, a spectral gap and completeness of the hadronic states. Its 39 solved exercises and five figures lead from positronium and diquarks to the nuclear tensor force and an explicit test of five-flavour field matching. [A4 teaching PDF](papers/gauge-to-hadrons/teaching/paper-a4.pdf) · [Read online](papers/gauge-to-hadrons/teaching/paper.md) · [Editable source bundle](papers/gauge-to-hadrons/teaching/paper-a4-source.zip) · [Companion study guides in mathematical physics](https://lxbifi11.bifi.unizar.es/research-guides/)

Choose a gauge group, number of dynamical flavours and dimension in the [model directory](models/). It covers Abelian mesons and mass mixing, one- and two-flavour two-colour theory, gauged electric charges on the colour doublets, and the three-colour chains and continuum targets.

[One-time measurements](#one-time-measurements) · [Light quarks and baryons](#light-quarks-and-baryons) · [Four-dimensional flavour tests](#four-dimensional-flavour-tests) · [Heavy-meson bands](#heavy-meson-bands) · [Mass-gap question](#the-matching-test)

## One-time measurements

**A fixed spatial probe at arbitrary quark mass.** After removing the cutoff at each length, the ground-state free excitation energy per unit length is at most $\pi g^2$. A smooth density of fixed physical support keeps a positive fraction in a fixed positive energy band for an arbitrarily large fraction of its translates. Narrow packets in disjoint intervals give a number of independent directions proportional to the length. [Proof and thermal version](papers/fixed-box-continuum/bulk-density.md) · [PDF](papers/fixed-box-continuum/bulk-density.pdf)

**A density sum rule at every mass and coupling.** The first energy moment of a spatially smeared density is fixed by the derivative of its profile. In a finite box the second moment stays bounded. A three-time inequality also gives a test for a single spatial slice of a Wilson transfer. [Derivation](papers/fixed-box-continuum/single-slice-density.md) · [PDF](papers/fixed-box-continuum/single-slice-density.pdf) · [Open pure-gauge question](https://github.com/arivero/navstokgap/issues/18)

**How much of a charge band can one small interval see?** With densities alone, the best position of a short interval tends to 19.04% of the box length from the nearer wall for the first two grades and 26.69% for the first three. Adding the bond current gives a dense span on the charge tower. [Exact calculation](papers/fixed-box-continuum/local-density.md) · [PDF](papers/fixed-box-continuum/local-density.pdf) · [Interval bounds](papers/fixed-box-continuum/local_density_bounds.py)

![Worst projection by position of a density probe spanning one tenth of the box. Thick curves give the least visible direction.](papers/fixed-box-continuum/local-density.png)

**How a quark mass reveals a hidden neutral line.** At zero mass, one direction at twice the fundamental frequency is invisible to every single density. The first derivative of its amplitude is strictly positive. At small nonzero mass two cosines and a hopping current cover a three-state band at $gL=8$. [Proof](papers/fixed-box-continuum/density-response.md) · [PDF](papers/fixed-box-continuum/density-response.pdf)

**The fixed-box continuum limit of the open staggered colour chain** controls the vacuum-subtracted ultraviolet electric energy uniformly as the spacing shrinks at fixed quark mass and coupling. Every finite-box excitation energy converges. A cosine-weighted sum of the on-site quark numbers has inelastic strength at arbitrary coupling, and its first mode sees the lightest neutral meson at weak coupling. At length eight and mass two the initial slope of that meson's energy in $g^2$ is $2.11202627$. [Manuscript](papers/fixed-box-continuum/paper.md) · [PDF](papers/fixed-box-continuum/paper.pdf) · [Independent finite-chain check and continuum enclosure](papers/fixed-box-continuum/check_meson.py)

**Real-time density correlations in the fixed colour box** converge uniformly on compact time intervals, including for a degenerate ground space. A triangular observation window gives an error bound on the residue matrix at an isolated excitation and a sufficient test for the rank of the projected sources. [Proof](papers/fixed-box-continuum/real-time-density.md) · [PDF](papers/fixed-box-continuum/real-time-density.pdf)

## Light quarks and baryons

**Light quarks in the open colour chain.** At ten sites two neutral gap exponents are close to $3/5$, while the baryon exponents fall well below it. The calculation encloses energies, charge profiles and wall and interior residues at 24 settings. A massless continuum box gives an exact baryon gap of $3\pi/(2L)$. [Study](lattice/staggered-hadrons/light-chain.md) · [PDF](lattice/staggered-hadrons/light-chain.pdf) · [Energy certificates](lattice/staggered-hadrons/results/light-chain.json) · [Profiles and residues](lattice/staggered-hadrons/results/light-profiles.json)

**A baryon supercurrent in a massless box.** At baryon chemical potential $\pi/(2L)$ one normalized odd current exchanges the first density mode and the lowest baryon exactly. They exhaust the first excitation for $gL\le15$. A separate electric-energy probe tests where the symmetry ends. [Proof](papers/fixed-box-continuum/charge-supercurrent.md) · [PDF](papers/fixed-box-continuum/charge-supercurrent.pdf) · [Colour gap bounds](papers/fixed-box-continuum/color_bounds.py)

**A local charge vertex and two ordered contacts.** A centre insertion gives a supersymmetric deformation with a fixed-box norm resolvent limit. Its doubled harmonic needs a spatial phase to preserve the doublet. A reflected calculation and a low-energy Ward test explain why the bulk gap remains open. [Derivation](papers/fixed-box-continuum/charge-descent.md) · [PDF](papers/fixed-box-continuum/charge-descent.pdf) · [Checks](papers/fixed-box-continuum/charge_descent.py)

**How many sites does a baryon source need?** At fixed polynomial degree, every sublogarithmic diameter loses the entire bounded-energy fraction on refinement. A logarithmic diameter recovers a pure charged line at zero mass, even at nonzero coupling. [Proof](papers/fixed-box-continuum/baryon-resolution.md) · [PDF](papers/fixed-box-continuum/baryon-resolution.pdf) · [Filter](papers/fixed-box-continuum/baryon_filter.py) · [Certified four-mesh comparison](lattice/staggered-hadrons/folded-baryon.md) · [Comparison PDF](lattice/staggered-hadrons/folded-baryon.pdf)

**The baryon current at positive mass.** The squared norm of the bare mode grows as $3(mL/\pi)^2\log(N+1)/4$. Its strength spreads uniformly in log energy. Rotating the signed orbitals restores a finite meson–baryon transition. [Spectral law and order of limits](papers/fixed-box-continuum/massive-determinant.md) · [PDF](papers/fixed-box-continuum/massive-determinant.pdf) · [Free calculation](lattice/staggered-hadrons/massive_determinant.py)

**A bilinear and a four-quark probe in the massless box.** Complementary colour minors have identical colour dynamics. Their charge oscillators give a positive sum of shifted copies of the bilinear spectrum, with a calculable wall term. [Derivation and mesh prescription](papers/fixed-box-continuum/complementary-minors.md) · [PDF](papers/fixed-box-continuum/complementary-minors.pdf)

**Testing mild SUSY breaking at a meson–baryon crossing.** At eight finite-chain crossings we vary a local odd operator, test its energy mismatch in both directions and measure the fraction of its strength on the degenerate pair. Fixing the transition amplitude exposes solutions with small mismatch but negligible pair weight. [Calculation](lattice/staggered-hadrons/susy-crossing.md) · [PDF](lattice/staggered-hadrons/susy-crossing.pdf) · [Reproducer](lattice/staggered-hadrons/susy_crossing.py)

**Equal energies and equal mass response.** Tuning length and quark mass produces a tangent meson–baryon crossing on four through ten sites. Two nearby crossings separate as the square root of the length change. On ten sites, the best local pair share remains below one half. [Calculation](lattice/staggered-hadrons/tangent-crossing.md) · [PDF](lattice/staggered-hadrons/tangent-crossing.pdf) · [Four sizes](lattice/staggered-hadrons/results/tangent-crossings.jsonl)

## Four-dimensional flavour tests

**Which mesons can share a charge with the neutron?** One product of three fermions of an $SU(5)$ family contains the four arrows from diquarks to antiquarks and from mesons to leptons. Its spin ratios follow from one recoupling. If the Hamiltonian is the square of the charge and conserves $B$ and $L$, the two parts are compatible exactly when they share no chiral quark field, and the pion is never the partner of a lepton doublet. The product and the anomaly matching for one family were known. The flavour rule is new to our knowledge, and the text is unreviewed. [Derivation](papers/charged-supercurrents/two-currents.md) · [PDF](papers/charged-supercurrents/two-currents.pdf) · [Checks](papers/charged-supercurrents/two_currents.py)

**Can a neutron-like charge also turn a meson into a lepton?** A finite operator fixes a crossed transition. A chiral model gives a flavour test and a polynomial primitive for the curl of the supercurrent. Identifying its scalars with quark composites remains open. [Derivation](papers/charged-supercurrents/neutron-current.md) · [PDF](papers/charged-supercurrents/neutron-current.pdf) · [Checks](papers/charged-supercurrents/neutron_current.py)

**What two pions reveal about a diquark pair.** In two-colour theory with equal Dirac masses, two pion-pair correlators determine the neutral diquark-pair correlator and its mixing with the pions. In a positive vacuum theory the two diagonal pair sources have the same spectral support. A four-dimensional Wilson calculation tests Gaussian factorization on 19,456 replayed configurations. The fifth component supplies an independent orientation test. [Derivation and data](models/su2_nf2_4d_wilson/fiveplet.md) · [PDF](models/su2_nf2_4d_wilson/fiveplet.pdf) · [Reproduction](models/su2_nf2_4d_wilson/README.md#reproducing-the-pair-test)

**Can two baryon-charged supercurrents translate the full theory?** The massless interval gives an exact doublet. In four dimensions the cubic flavour anomaly tests a symmetric endpoint, while a five-pion amplitude and a thermal inequality test proposed massless partners. [Analysis](papers/charged-supercurrents/paper.md) · [PDF](papers/charged-supercurrents/paper.pdf) · [Checks](papers/charged-supercurrents/checks.py) · [DualSM current test](https://github.com/arivero/dualsm/blob/c084cd667c4334e32b3e3c155f97aed751f79abc/papers/paper-3-emergent-susy-lattice/FERMION-WARD.md)

**Reading the cubic anomaly from two neutral poles.** Two external vector sources and a specified axial combination cancel the first chiral correction on the positive $1:4:9$ ray. The level is also accessible at two spacelike momenta. [Derivation](models/su3_nf3_4d_chiral/anomalous-residues.md) · [PDF](models/su3_nf3_4d_chiral/anomalous-residues.pdf)

**Neutral mixing from two axial currents.** At a calculable Euclidean time the light and heavy poles have equal kinematic weights. Their mixed correlator then tests a sign-definite one-loop prediction, with a second two-mass test on the same boxes. [Derivation](models/su3_nf3_4d_chiral/axial-volumes.md) · [PDF](models/su3_nf3_4d_chiral/axial-volumes.pdf) · [Three-Goldstone calculation](models/su3_nf3_4d_chiral/axial_volumes.py)

**Five meson masses in three periodic boxes.** For three positive sea masses in the ratio $1:4:9$, a one-loop calculation predicts a limiting ratio of volume differences of $2.86579469$. A projection over three mass scales removes the order-six terms. The covariance calculation shows the precision cost. [Derivation](models/su3_nf3_4d_chiral/positive-volumes.md) · [PDF](models/su3_nf3_4d_chiral/positive-volumes.pdf) · [Pole calculation](models/su3_nf3_4d_chiral/positive_volumes.py) · [Precision budget](models/su3_nf3_4d_chiral/volume_precision.py)

**A one-loop mass relation on the three-flavour Dashen boundary** gives a combination of neutral squared masses independent of the order-four couplings after retuning the charged poles and the neutral zero. The test uses a negative up-quark mass with electromagnetism switched off. [Derivation](models/su3_nf3_4d_chiral/dashen_boundary.md) · [PDF](models/su3_nf3_4d_chiral/dashen_boundary.pdf) · [Symbolic check](models/su3_nf3_4d_chiral/dashen_boundary.py)

## Heavy-meson bands

**Which states do hadronic operators miss?** compares hadron operators against independently counted bands. For both meson-string orientations the sharp common physical radius is $12/5$ across five meshes at length eight. It covers the entire neutral band below 7.4 with certified worst squared projection above 0.09. At twelve sites the forward sources miss at least seven of the 27 dimensions. Adding their adjoints at the same endpoints gives a certified lower bound of 0.134. [Manuscript](papers/hadron-coverage/paper.md) · [PDF](papers/hadron-coverage/paper.pdf)

**A one-link meson band at every volume** proves that one forward string per bond covers the entire neutral band below 7.4 for sufficiently weak hopping at mass two and unit electric coefficient. The worst squared overlap is at least $1-Ct^2$ uniformly in the length of the open chain. A two-quark insertion on the same link cancels the leading leakage, and the lightest meson energy shifts by $t^2/8$ at second order. [Manuscript](papers/one-link-meson-band/paper.md) · [PDF](papers/one-link-meson-band/paper.pdf)

**How a reverse one-link source creates a three-link meson** derives the order-$t^2$ amplitude from two virtual pairs and proves uniform coverage of the one- and three-link band at weak hopping. On the six-site physical path up to hopping $3/8$, the corrected sources have certified worst squared projection above 0.995 on all eight excitations and above 0.986 on the upper triplet. Every corrected intensity stays between 0.923 and 1.001 times its leading prediction. [Manuscript](papers/reverse-link-meson/paper.md) · [PDF](papers/reverse-link-meson/paper.pdf) · [Path verifier](papers/reverse-link-meson/verify_path.py)

**Heavy meson spectral measures at every chain length** derives the two-body Hamiltonian seen by Wilson strings on the interacting vacuum when $t^2/(mK)$ is fixed and $m/K$ grows. Below ratio $2/3$, strings of each fixed odd length $d$ produce a fraction tending to one of $N-d$ independent projected directions, uniformly in chain length. At ratio $1/3$ their limiting band intensity is at least $8/9$ in static units. [Manuscript](papers/heavy-meson-spectral-measure/paper.md) · [PDF](papers/heavy-meson-spectral-measure/paper.pdf)

**Counting the complete heavy meson band at every volume** proves that each fixed odd length $d$ contributes exactly $N-d$ neutral levels in its separated heavy-meson window for every even chain admitting that length. At fixed $t^2/(mK)<2/3$, a single sufficiently large $m/K$ works at every volume. The full physical gap has a volume-uniform lower bound. At $t^2/(mK)=1/3$ the limiting worst squared overlap with the original length-$d$ strings is at least $8/9$, and every ordered energy in the band approaches its two-body value. [Manuscript](papers/heavy-meson-band-count/paper.md) · [PDF](papers/heavy-meson-band-count/paper.pdf)

**A wall baryon and an interior threshold in the open colour chain.** After cutoff removal, a heavy limit separates two spectral windows of the same singlet Hamiltonian. The wall source selects a lower energy than an interior wave packet. A resolved diquark gives an additional force test. [Derivation](papers/fixed-box-continuum/baryon-wall.md) · [PDF](papers/fixed-box-continuum/baryon-wall.pdf) · [Checks](papers/fixed-box-continuum/baryon_wall_checks.py)

## From fields to nuclei

**From Dirac gauge theories to mesons and baryons** reviews the microscopic and low-energy Lagrangians in four dimensions, from positronium and muonium through two colours, general and infinite colour, QCD and QCD plus QED. It gives explicit tests for an all-orders low-energy expansion and for an exact dual, and a Lean-checked meson–baryon selection rule on the massive-QCD release. [Review](papers/gauge-to-hadrons/paper.md) · [PDF](papers/gauge-to-hadrons/paper.pdf) · [Formal result](lean/HadronSelection.lean)

**When two continuum field theories exist and their fields fail to match** compares an elementary scalar, a Dirac bilinear and a generalized free scalar in four dimensions. Two fields can have identical two-point distributions and different connected four-point functions. Six solved exercises cover charge, spectral thresholds, reconstruction and matter parity. [Paper](papers/field-matching-counterexample/paper.pdf) · [TeX source](papers/field-matching-counterexample/paper.tex)

**From hadrons to nuclei and electrons** takes the next step to a quantum mechanics of coupled nuclear channels. A specified rest-frame Hamiltonian with relativistic kinetic energies and bounded interactions has a self-adjoint realization. The alpha channel can already open at the parent’s rest energy. Predicting its lifetime requires a transition amplitude. [Particle action and continuum proof](nuclear-mechanics.md) · [PDF](papers/nuclear-mechanics.pdf) · [Lean results](lean/NuclearDynamics.lean)

## What has already been constructed

The released Lean theorem `YM.Massive.interacting_six` supplies one Wilson construction with six positive, distinct **fitted** quark masses in its specified calibration scheme. In the same witness it supplies a scaling hierarchy of gauge-invariant fields, off-diagonal axial and vector identities, reflected Euclidean correlators, and a Wightman reconstruction in a selected vacuum. It also supplies a nonzero odd baryon field with a specified flavour character. These are concrete interpolating fields on which a matching estimate can be stated. A fitted mass in a Ward identity and a spectral mass measured by the time decay of a state are different observables. [Proved endpoint](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Plata/Massive.lean) · [Quantifiers and limits](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Statement.lean) · [Meson and baryon fields](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Physics.lean) · [Mass and current normalization assessment](https://github.com/yang-mills-group/QCD/blob/9b2971888b9d525431bdb398ae2cb3ac33bf28e5/docs/mass-current-normalization.md)

The pure Yang–Mills release constructs a separate Wilson history and a physical gauge-invariant field hierarchy. It supplies a useful glue-sector comparison, including the stress trace, positive energy and requirements for passing limits. Adding sea quarks changes the measure through the determinant. The pure-gauge and massive-QCD Hilbert spaces require their own matching. A pure Yang–Mills gap also remains open. [Pure Yang–Mills endpoint](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Existence.lean) · [November combined manuscript, parts I–VI](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf)

[Compiled client of the OpenAI theorem](lean/ReleaseChannels.lean) · [Release interface and normalization](openai-wilson-interface.md) · [Positive bare Wilson masses and flavour-sector thresholds](wilson-charged-sectors.md)

[Printable release interface](papers/openai-wilson-interface.pdf) · [Spectral matching PDF](papers/spectral-matching.pdf) · [Gauge extensions PDF](papers/gauge-extensions.pdf) · [Charged-sector PDF](papers/wilson-charged-sectors.pdf)

## A spectral consequence for the released density fields

The calibrated off-diagonal pseudoscalar satisfies a smeared real-time operator identity with the axial current and a strictly positive fitted mass sum. Combining this identity with Wightman positivity and Lorentz covariance excludes a massless atom in the pseudoscalar invariant-mass measure and gives $\int_{0<s<s_0}s^{-2}\,d\rho_P(s)<\infty$. The zero-spatial-momentum correlation consequently decays faster than $t^{-3}$. A local counterexample satisfying this spectral and Ward structure has arbitrarily small positive invariant masses. The construction thus distinguishes **suppression of soft weight** from a positive gap on the full physical space. [Written proof and counterexample](ward-spectral-weight.md) · [PDF](papers/ward-spectral-weight.pdf) · [Compiled Ward identity](lean/WardProbe.lean)

There is a second way to reuse the vacuum decomposition. A common exponential bound on positive, vacuum-filtered mixed correlators for a phasewise total family would exclude an open soft band even in zero-measure phases. The proof uses continuity and full support of the phase measure. A single averaged signed inequality for one hadron cannot do this. [Quantitative phase-transfer argument](https://github.com/arivero/OpenAI-YM-20261028/blob/19eeb2b/independent-review/reports/qcd-phase-gap-transfer.md) · [Lean components](https://github.com/arivero/OpenAI-YM-20261028/blob/19eeb2b/independent-review/reader/checks/QCDPhaseTransfer.lean)

The [pure Yang–Mills trace calculation](glue-trace-matching.md) uses the conserved stress tensor and the release’s short-distance coefficient on a single volume refinement. It gives an infrared inverse moment and fixes the total hadronic scalar residue in high invariant-mass bins. A decoupled massless photon leaves this trace unchanged, illustrating why even exact agreement here cannot certify the full spectrum of an enlarged gauge theory. [PDF](papers/glue-trace-matching.pdf) · [Lean client of the pure-gauge theorem](lean/PureTrace.lean)

## The matching test

Fix a physical time step $\ell>0$, use units $\hbar=c=1$, and set $T=\exp(-\ell H_{\rm QCD})$. For the mass-gap application the target is a $q<1$ such that $T\le qI$ on the complement of the full ground space. It gives the physical energy bound $\Delta\ge-\log(q)/\ell$. Colour labels the microscopic fields used to construct observables. A colour-singlet baryon or meson can have electric charge. An isolated coloured quark pole is unnecessary for the comparison.

One direction of inference runs from equivalence to a gap. If a separate pion Hamiltonian is unitarily identified with the entire physical band below $E_\ast$, a gap $\Delta_\pi$ in that model gives $\Delta_{\rm phys}\ge\min(E_\ast,\Delta_\pi)$, with the ground spaces identified. In infinite volume, neutral observations can sometimes test charged states by separating a particle and its charge reverse. Under the generation, symmetry and clustering hypotheses of [Theorem 4](papers/pion-algebra/paper.md#10-detecting-a-gap-even-when-a-single-state-is-invisible), the gap seen by all pion histories satisfies $\Delta_\pi/2\le\Delta_{\rm loc}\le\Delta_\pi$, where $\Delta_{\rm loc}$ includes the local charged fields. This conclusion needs no one-particle pole. It excludes sectors requiring an external flux or infinite dressing.

A candidate hadron theory must predict more than matching correlators for a few operators. For example, take its isometric direct sum with a state of energy $\delta>0$ orthogonal to all the matched fields. Every one of those correlators agrees at every time as $\delta$ is lowered. A successful construction needs a lower overlap bound on **every** low QCD state, an independent energy bound on the invisible complement, or a completeness result up to a stated energy. The bounds have to survive cutoff removal and volume growth in the order admitted by the same QCD witness.

- [Spectral matching and an electric-lattice example](spectral-matching.md) gives a finite-volume certificate using three Euclidean matrices and an independent physical heat trace. In a number-conserving $SU(3)$ Hamiltonian with quark hopping, the certificate can be closed on a whole band of mesons, baryons, antibaryons and two-meson states.
- [Extra gauge groups and the neutral pion source](gauge-extensions.md) computes which thresholds are visible with an extra $U(1)$, and how lepton-pair states enter a Higgsed $SU(4)$ colour model. An exactly massless photon already makes the global infinite-volume gap zero. Flavour or other superselection sectors can pose different gap questions. A fourth-colour model must specify its breaking field, the surviving group and the lepton masses before a spectral comparison.

This application to the released construction uses positive quark masses. Exact isospin, a two-flavour specialization, a chiral limit, electromagnetism and lepton–colour unification each change a hypothesis of the six-flavour theorem. The corresponding models are identified explicitly in each calculation.

## Finite-volume experiments

The [open staggered colour chain](lattice/staggered-hadrons/README.md) counts the whole low band across baryon sectors. At twelve sites its physical Hilbert space has 67,329,992 states, of which 23 excitations are below the first specified cutoff and 125 below the second. A [two-stage certificate](lattice/staggered-hadrons/README.md#two-stage-count-beyond-24-sites) decides the count at 26 sites, which the first method left open: exactly $2N-1$ excitations lie below the first cutoff at every tested size up to $N=40$. On the fixed-length refinement the [operator-coverage test](staggered-hadron-coverage.md) identifies precisely when the one-string family first spans the measured low band. [Coverage PDF](papers/staggered-hadron-coverage.pdf) · The [four-dimensional Wilson box](wilson-determinant-box.md) compares matched charged and neutral probes on the quenched and exactly two-flavour determinant-reweighted ensembles. Temporal images and fluctuations in the determinant weights enter the quoted limits. [Wilson-box PDF](papers/wilson-determinant-box.pdf)

## Research contributions of 11–12 December 2026

**Astra 6.3** contributed the [Dashen boundary calculation](https://github.com/arivero/piongap/commit/59411ccb9de4cb1ce7581a50f859e7c6597dfc8a), [real-time density and residue test](https://github.com/arivero/piongap/commit/09f834cae8b4d9cf5af769437b10aea8012d2311), [wall and interior baryon comparison](https://github.com/arivero/piongap/commit/4e263c4ca287f87aaa18ba13c88de16b6fd4c384), [odd transition at eight crossings](https://github.com/arivero/piongap/commit/cf87e89f639960219239a78c1fb434730a1d892c) and [tangent meson–baryon crossing calculation](https://github.com/arivero/piongap/commit/788fd51fc42e3b179553777aac4a3f6b1f8d1c21). The two crossing studies compare energy agreement with the matrix element of a proposed fermionic transition.

## Companion calculations

- [Open slabs and a periodic heat trace](https://github.com/arivero/chatpublic/blob/f99c6d0/discussions/2026-11-27-fixed-time-yang-mills-gap/open-slab-heat-trace.md) use the total trace to bound the states missing from an arbitrary trial space. On a two-link Wilson circle the ground-state vector and first excitation can both lie outside the trial span.
- [Static strings with dynamical staggered quarks](https://github.com/arivero/qcdstring/blob/8604a8c/outputs/2025-where-the-flux-lives/staggered-string-mixing.md) give a controlled comparison of Hamiltonians. In one finite box the static-source avoided-crossing gap is about a millionth of the electric unit while the source-free neutral gap exceeds five such units.
- [Fourth-colour exchange on a chiral interval](https://github.com/arivero/conneskk/blob/bcd8cce/results/111_fourth_colour_current_on_the_chiral_interval.md) computes the relative electron and neutrino transfer strengths in a geometric model. Lifting its photon requires an additional scalar boundary mode and an expectation value; the original electroweak roots retain electromagnetism.
- [Conditional variance on four-dimensional Wilson rows](https://github.com/arivero/navstokgap/blob/64bd47d/notes/dobrushin-uniqueness-wilson.md#all-spatial-momenta-reduce-to-one-homogeneous-susceptibility) gives a positive loss for each fixed-support spatial plaquette sum in pure gauge theory. Extending the matched upper bound to all spatial plaquette coefficients reduces to one homogeneous susceptibility. The dynamical fermion determinant changes these conditional laws. For pure-gauge operators on one sharp time slice, increasing the trial list while keeping every word's diameter and link representations fixed in lattice units still leaves a polynomial lower bound on its equal-time variance. On histories satisfying the source-matching estimates, the normalized span loses bounded thermal energy-difference weight at fixed physical separation. Trial words with growing microscopic support or nonzero time extent require their own calculation. [Fixed microscopic words and the scope of the estimate](https://github.com/arivero/navstokgap/blob/223bc9f/notes/dobrushin-uniqueness-wilson.md#fixed-microscopic-wilson-words-on-a-slice)
