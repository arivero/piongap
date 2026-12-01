# Matching a hadronic scalar spectrum to the released pure Yang–Mills stress trace

Which spectral weights would a color-singlet description have to reproduce, even before one could identify the lightest glueball? For the selected vacuum of the November pure Yang–Mills construction the centered physical stress trace has a useful pair of constraints. At small invariant mass the positive spectral measure has finite inverse second moment. At large invariant mass the total scalar residue in each fixed relative-width bin has a prescribed leading coefficient. A proposed list of glueball masses can satisfy neither test by specifying the masses alone.

Throughout $s=(p^0)^2-|\mathbf p|^2$ is **mass squared** and the invariant shell measure is $d\Omega_s=d^3\mathbf p/(2p^0)$ on $p^0=\sqrt{|\mathbf p|^2+s}$. Absorb all additional Fourier constants into the positive scalar measure $\rho$. Scales in logarithms are in the release's reference units.

## Inputs from one microscopic construction

The [pure-gauge Lean client](lean/PureTrace.lean) imports the submitted proof of *YangMills.jointExistence*. For every simple gauge group and increasing sequence of volumes it extracts, on the same refinement, the continued stress tensor in all phase reconstructions and the selected short-distance trace test. In particular the selected trace two-point function is nonzero at all sufficiently short positive Euclidean separations. This client is separate from the [massive-QCD client](lean/ReleaseChannels.lean); the two theories use distinct measures. Building the November pure-gauge existence target and running the client in that project's Lean 4.32.0 environment gives the axiom report for *PionGap.Pure.released_trace*. [Source of the proved endpoint](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/Comparators/Existence/Solution.lean) · [Conservation and Lorentz transformation](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/VacuumReconstruction.lean#L52) · [Centered trace and positive coefficient](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/CorrelationHierarchy.lean#L145)

Let $\Theta=T^\mu{}_\mu-\langle T^\mu{}_\mu\rangle\,1$ be the selected centered trace. The Euclidean contraction in the release is its Minkowski trace after the stated Wick factors. Adding an identity tensor has no effect on this centered two-point function. In the released normalization its zero-*spatial-separation* Euclidean correlator satisfies
$$
 C(r)=\int e^{-rp^0}\,dM_\Theta(p)
 \sim \frac{A}{r^8[\log(1/r)]^2},
 \qquad A=\frac{3\dim\mathfrak g}{\pi^4}>0
 \quad (r\downarrow0).
 \tag{1}
$$
This is distinct from a zero-*spatial-momentum* correlator. The full four-momentum scaling result is Proposition 92.1 of the combined manuscript. Below we derive the bin sum from (1) directly and compare its normalization with that proposition. [Manuscript §92, pp. 749–754](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=750)

## What conservation requires near zero mass

Use signature $(+---)$ and the physical Wightman spectral measures. On timelike momentum the mixed measure of the conserved symmetric tensor and its scalar trace has the form
$$
 dW_{T_{\mu\nu}\Theta}= (p_\mu p_\nu-s\eta_{\mu\nu})\,dF,\qquad
 -3s\,dF=dW_{\Theta\Theta}.
$$
The rest little group leaves only the metric and $p_\mu p_\nu$; conservation fixes the relative coefficient and contraction fixes the normalization. At nonzero null momentum the null little group again allows only these two symmetric tensors. Conservation forces the metric coefficient to vanish; the remaining tensor has zero trace. The positive spectral matrix is locally a matrix of measures, so differentiation acts by multiplication by momentum and restriction to the null cone introduces no derivative of a shell delta function. Centering and uniqueness of the translation-invariant vacuum remove the atom at $p=0$. Thus the trace has no massless pole. These arguments apply also to the centered stress of a massive-QCD reconstruction with the corresponding covariance and conservation, without using (1) for QCD.

On $s>0$, matrix positivity with the energy-density insertion now gives
$$
 dW_{T_{00}T_{00}}\ \ge\ \frac{|\mathbf p|^4}{9s^2}\,dW_{\Theta\Theta}.
$$
For a compact annulus $k\le|\mathbf p|\le2k$, $0\le s\le s_0$, the left measure is finite. Uniformly on the shells in that range the shell integral of $|\mathbf p|^4$ over the annulus is at least $254\pi k^7/(7\sqrt{4k^2+s_0})>0$. Hence
$$
 \int_{0<s\le s_0}\!\frac{d\rho(s)}{s^2}<\infty,\qquad
 \rho((0,s])=o(s^2).
 \tag{2}
$$
The annulus matters: at rest the energy-density component in this mixed measure vanishes. The spectral argument and its regularity at zero mass parallel the [pseudoscalar Ward calculation](ward-spectral-weight.md). Neither excludes weight at a sequence of positive masses tending to zero.

## What the short-distance coefficient requires of massive hadrons

Disintegrate $dM_\Theta=d\Omega_s\,d\rho(s)$ and integrate over spatial directions at fixed $E=p^0$. The energy density is nondecreasing:
$$
 C(r)=\int_0^\infty e^{-rE} h(E)\,dE,\qquad
 h(E)=2\pi\int_{[0,E^2]}\sqrt{E^2-s}\,d\rho(s).
$$
Positivity is essential here. The Laplace–Stieltjes Tauberian theorem for a nondecreasing cumulative measure gives $\int_0^E h(u)du\sim A E^8/[8!(\log E)^2]$ from (1). Taking differences between $E$ and $(1+\delta)E$ and using monotonicity of $h$, then sending $\delta$ to zero from both sides, gives $h(E)\sim A E^7/[7!(\log E)^2]$. This is the monotone-density form of the same regular-variation argument. [Karamata's theorem, Feller, *An Introduction to Probability Theory and Its Applications*, vol. II, ch. XIII](https://www.wiley.com/en-us/An%2BIntroduction%2Bto%2BProbability%2BTheory%2Band%2BIts%2BApplications%2C%2BVolume%2B2%2C%2B2nd%2BEdition-p-9780471257097)

Put $B(v)=h(\sqrt v)/(2\pi)$. Tonelli gives
$$
 \int_0^\infty e^{-tv} B(v)\,dv
 =\Gamma(3/2)t^{-3/2}\int e^{-ts}\,d\rho(s).
$$
The Abelian Laplace estimate for $B(v)\sim A v^{7/2}/[2\pi\,7!(\log\sqrt v)^2]$ and a second application of the positive-measure Tauberian theorem yield
$$
 \rho([0,S])\sim \frac{A}{4608\pi}\frac{S^3}{(\log\sqrt S)^2}.
 \tag{3}
$$
The constant is $\Gamma(9/2)/[2\pi\,7!\,\Gamma(3/2)\Gamma(4)]=1/(4608\pi)$. For $SU(3)$, $\dim\mathfrak g=8$ gives $A/(4608\pi)=1/(192\pi^5)$ in this shell convention. Thus for every $0<a<b<\infty$ the high-mass bin obeys
$$
 \frac{(\log\mu)^2}{\mu^6}\rho((a\mu^2,b\mu^2])
 \longrightarrow \frac{A}{4608\pi}(b^3-a^3).
 \tag{4}
$$
An independent check uses Eq. (92.2) of the release, whose limiting four-momentum density is $A(p^2)^2/(1536\pi)$ on the cone. Against the test $2p^0 w(\mathbf p)f(p^2)$ with $\int w\,d^3\mathbf p=1$ the shell integral eliminates the boost volume. Inserting a compact cutoff equal to one on the part of the future cone tested gives the same density $A s^2/(1536\pi)$ for scaled mass squared and hence (4).

For a narrow-state hadron model with $s_n\simeq n\Lambda_R^2$ and no other weights in the proposed ultraviolet match, divide (4) by the number of levels in the bin. The required mean squared matrix element is asymptotic to
$$
 \frac{A\Lambda_R^2}{4608\pi}(b^2+ab+a^2)
 \,\frac{\mu^4}{(\log\mu)^2}.
$$
Individual residues can oscillate. If multiparticle states contribute, the sum in (4) includes them. At finite colour number an isolated pole description of highly excited glueballs is an additional model hypothesis. The bin sum is a test of that hypothesis and its normalization, not an extraction of a physical Regge slope.

## Two countertests for matching

Choose the high-$s$ scalar density $A s^2/[1536\pi(\log\sqrt s)^2]$ above a fixed scale well beyond the logarithmic singularity. Both a completion with a positive lower mass and one with extra low weight $s^2d\lambda(s)$, where $\lambda$ is finite but supported down to zero, obey (2) and (4). A local positive generalized-free scalar with mass measure $d\rho(s)/(9s^2)$ gives a conserved improvement tensor $(\partial_\mu\partial_\nu-\eta_{\mu\nu}\Box)X$ with the prescribed trace measure. That construction tests the two-point and conservation implications. It does not impose the release's full stress Ward identities generating translations on all fields.

There is also a test with a genuine generator of translations. Tensor any gapped hadron theory with a decoupled free Maxwell field in four-dimensional flat spacetime. The total conserved physical stress generates translations in both sectors while its centered trace has exactly the same correlators as before: the free Maxwell stress is traceless. The full theory now has massless photon states. The additional gauge sector changes the theory, including its set of independent stress tensors. It is not a second pure Yang–Mills witness. It demonstrates why even a complete match of scalar trace data would leave the global gap open in the user's proposed unbroken $U(1)$ extension.
