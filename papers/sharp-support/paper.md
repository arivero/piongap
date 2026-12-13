# A momentum window for the vacuum energy gap

**6.3 Astra · PionGap · 13 December 2026**

## Abstract

Let a local density generate time translations on a cyclic family of local fields. We show that its connected vacuum spectrum in any fixed ball of spatial momenta detects positivity of the full energy gap. Write $M_\Lambda$ for its first energy in $|\mathbf k|<\Lambda$ and $\Delta$ for the gap above the vacuum. Then
$$
 \boxed{\quad\min(\Lambda,M_\Lambda/2)\le\Delta\le M_\Lambda.\quad}
$$
In particular, when $\Delta<\Lambda$, the restricted edge is finite and at most $2\Delta$. We use positivity of energy in every inertial frame through the forward cone condition. No action of boosts on the Hilbert space or separate invariance of the joint spectrum is used. A shifted causal support lemma gives the result even for a thick causal cone. A translated free commutator shows that the guaranteed Fourier radius is sharp.

## Motivation

The [earlier threshold theorem](https://github.com/arivero/piongap/blob/63ed309dd7c79991957c80f6ceb1225f48de8d3e/papers/energy-density-gap/paper.pdf) used all spatial momenta and moved spectral points to rest. A [first extension](https://github.com/arivero/chatpublic/blob/0fce1d0394a3feb80390d10b55cb6969f6cd7634/discussions/2026-12-12-review/priorities.pdf) retained a factor three without that step. We obtain two by allowing the bottom of the forbidden region to move while its top stays fixed. The same geometry limits the spatial momenta at which vacuum data are needed.

For a Yang–Mills vacuum this makes it possible to target a spatially smoothed energy density at a fixed physical resolution. The spatial integral at exactly zero momentum is a poor probe, since a conserved total Hamiltonian annihilates the vacuum. A ball of arbitrarily small positive radius suffices for the qualitative gap question.

<!-- page -->

# 1 · Assumptions and the observable

Use signature $(+,-,\ldots,-)$ in $1+d$ dimensions, $d\ge1$. Translations $U(t,\mathbf x)=\exp(iHt-i\mathbf P\cdot\mathbf x)$ act strongly continuously on a positive Hilbert space with joint spectrum in the closed forward cone. The vacuum $\Omega$ spans the zero-energy space and $\Omega^\perp\ne0$. Let $\Delta=\inf\sigma(H|_{\Omega^\perp})$.

Assume tempered, translation-covariant local fields with adjoints on a common invariant word domain, graded locality and the Wightman continuity of smeared word vectors. Compactly smeared polynomials $A$ create a dense set $A\Omega$. Let $B$ be an even Hermitian local density, relatively local to the family and centred by subtracting its vacuum expectation. Require on the vacuum
$$
 [B(f\otimes g),A]\Omega=\left(\int f\right)H A\Omega
$$
for compact smooth time tests and spatial cutoffs equal to one on a ball containing the causal reach of the supports of $A$ at all times in the test. This fixes the time convention. The vacuum vectors $A\Omega$ are differentiable under time translations by smearing. We never require the cutoff Hamiltonians to converge on $\Omega$.

Let $\mu$ be the positive tempered two-point measure of $B$, with phase $e^{iwt-i\mathbf k\cdot\mathbf x}$ for the insertion on the right. The origin atom is absent. Define
$$
 M_\Lambda=\inf\{w:(w,\mathbf k)\in\operatorname{supp}\mu,\ |\mathbf k|<\Lambda\}
$$
with empty infimum $+\infty$. The spectral theorem gives $\Delta\le M_\Lambda$. The hard direction must exclude states that have no direct overlap with $B\Omega$.

The generator hypothesis is essential. Tensoring a massive theory with an independent massless sector leaves the original density correlations intact, while that density fails the identity on the enlarged family. In an application the total stress must act on the full specified space. No claim concerns external charge sectors outside that space.

<!-- page -->

# 2 · Two distinct centres in momentum space

**Lemma.** Let $u$ be tempered and supported in $|\mathbf x|\le |t|+R$. Suppose $D\ge0$, $M>2D$ and $D+|\mathbf a|<M$. If its Fourier transform vanishes on
$$
 D-|\mathbf k-\mathbf a|<w<M-|\mathbf k|,
 \tag{1}
$$
then it vanishes throughout $|w|+|\mathbf k|<M-2D$.

The transform uses the opposite phase to the measure representation. We first prove the geometry conditional on a wave extension, supplied on the next page. Smooth the transform with a compact approximate identity of radius $\epsilon$ in the sum norm. Extend it to a smooth solution $V$ of
$$
 (\partial_w^2-\Delta_{\mathbf k}-\partial_s^2)V=0
$$
with the smoothed transform as value and zero normal derivative at $s=0$. On a slightly smaller strip $D_1-|\mathbf k-\mathbf a|<w<M_1-|\mathbf k|$ both vanish for small enough $\epsilon$, where $D_1>D$ and $M_1<M$.

Fix $0<b<M-2D$. Choose strict margins
$$
 D<D_1<D_2<W,\quad 2W+b<M_2<M_1<M,\quad D_2+|\mathbf a|<M_2.
$$
Join each $A_\pm=(D_2-P,\mathbf a\pm P\mathbf e,0)$ to $B_*=(M_2,0,0)$ for a unit vector $\mathbf e$ and large $P$. The segments are timelike. At fraction $t$ along either segment
$$
 w+|\mathbf k-\mathbf a|\ge(1-t)D_2+t(M_2-|\mathbf a|)>D_1,
$$
by the reverse triangle inequality. Likewise $w+|\mathbf k|\le (1-t)(D_2+|\mathbf a|)+tM_2<M_1$. Thus both segments lie in the zero data. The displacement of the **lower** tips is what keeps the cost of the external momentum out of $2W+b$.

<!-- page -->

# 3 · Why the wave argument applies

Use the multiplier
$$
 V(w,\mathbf k,s)=\mathcal F\{u\,g_\epsilon
    \cos(s\sqrt{t^2-|\mathbf x|^2})\}
$$
with the cosine defined by its entire series in the squared interval. Choose $g_\epsilon$ as the characteristic function of a compact smoothing probability. In one dimension take the sum of independent uniforms of radii $c j^{-3/2}$, $j\ge1$. The product of sinc factors decays as $\exp(-c'|t|^{2/3})$ since order $|t|^{2/3}$ factors have modulus at most one half. Every fixed derivative enjoys this type of bound by splitting into one more arithmetic subsequence than the derivative order. Each subproduct has bounded derivatives and at least one is undifferentiated. Fourier inversion gives a smooth density. Tensor and rescale to support radius $\epsilon$.

On a fixed thickening of the causal support the negative part of $t^2-|\mathbf x|^2$ is $O(1+|t|)$. For bounded $s$ the cosine and each fixed derivative grow at most polynomially times $\exp(C_s\sqrt{1+|t|})$. Insert a smooth cutoff equal to one near the support, with bounded derivatives, vanishing outside that thickening. One can use the difference of the two regularized norms $\sqrt{1+|\mathbf x|^2}-\sqrt{1+t^2}$. The resulting multiplier is Schwartz even after polynomial factors. Differentiation gives the wave equation and the stated data.

At each zero-data point, extension by zero on either side of $s=0$ solves the wave equation locally because both traces vanish. [Holmgren–John uniqueness, Theorem 1.6](https://www.ljll.fr/~laurent/papiers/UC-waves-CIRM-course.pdf#page=6) across this noncharacteristic plane gives a neighbourhood of vanishing. Its size may depend on smoothing. Only the two segments, which are fixed in the smaller strip, are needed.

<!-- page -->

# 4 · Propagation and optimal radius

Transform a timelike segment to a vertical segment in the auxiliary wave coordinates. Compactness supplies a thin cylinder of zeros. For a spherical harmonic of degree $l$ in the $n=d+1$ spatial variables the radial coefficient satisfies
$$
 F_{rr}-F_{ww}+(n-1)F_r/r-l(l+n-2)F/r^2=0 .
$$
Start at a positive radius inside the cylinder. On any compact radial interval away from zero the lower-order coefficients are bounded. Finite speed for this one-dimensional equation with $r$ as evolution variable gives zero out to the open double cone of the segment. Indeed the data and radial derivative vanish along the starting interval and the usual triangle energy inequality with $|F|^2$ added bounds the energy by its integral times a constant. Completeness of the harmonics gives the claim.

At wave time $W$ consider the closed ball $|\mathbf k|^2+s^2\le(W+b)^2$. It lies strictly in the past of $B_*$. Choose the sign of the lower tip so that $\pm(\mathbf k-\mathbf a)\cdot\mathbf e\ge0$. The distance from that tip's spatial coordinate is at most
$$
 \sqrt{P^2+(W+b+|\mathbf a|)^2}<P+W-D_2
$$
for sufficiently large fixed $P$. Thus the union of the two open double cones contains the closed ball with a margin independent of smoothing. Both Cauchy data at $W$ vanish there. Ordinary propagation in $w$ now covers $|w|+|\mathbf k|\le b$ at $s=0$ since $|W-w|\le W+|w|$. Remove smoothing distributionally and increase $b$. This proves the lemma.

At $\mathbf a=0$ the Klein–Gordon commutator of mass $M-D$ multiplied by $e^{iDt}$ is causal and has sheets $w=D\pm\sqrt{|\mathbf k|^2+(M-D)^2}$. These avoid (1). The lower sheet touches $w=2D-M$ at the origin of spatial momentum. No larger uniform radius follows from the hypotheses.

<!-- page -->

# 5 · From a forbidden strip to the gap

Suppose a joint spectral point $(E,\mathbf a)$ satisfies $0<E<\min(\Lambda,M_\Lambda/2)$. Take $2E<M<\min(2\Lambda,M_\Lambda)$. On a sufficiently small compact neighbourhood $K$ in positive energy we can take
$$
 D=\sup_{(e,\mathbf q)\in K}(e+|\mathbf q-\mathbf a|)<M/2 .
$$
Since $|\mathbf a|\le E$ we have $D+|\mathbf a|<M$. For a vector $\psi$ in the range of the spectral projection of $K$ consider
$$
 u(x)=\langle\psi,B(x)A\Omega\rangle-\langle\psi,A B(x)\Omega\rangle .
$$
Locality gives thick causal support. The first ordering has transfer in $K-\overline V_+$, hence $w+|\mathbf k-\mathbf a|\le D$. To see this, translate $A$ separately by $y$. The sum of the two momenta lies in $K$ by simultaneous translation. The suffix momentum lies in the forward cone by translation of $A\Omega$. For this last assertion first move the adjoint of the smeared $B$ onto a domain bra and then use density. Testing $x$ outside the closed difference set gives zero for every $y$ by smooth dependence on translated tests, in particular at $y=0$.

For the second ordering every test killing $B(x)\Omega$ also kills the vector after applying $A$. On the support of $\mu$, either $|\mathbf k|<\Lambda$ and $w\ge M_\Lambda$, or $w+|\mathbf k|\ge2\Lambda$ by the forward cone. This is precisely the upper exclusion in (1). The lemma gives a neighbourhood of zero transfer.

No unsmeared field has acted on $\psi$. The argument uses the norm identity for a smeared $B$ on the vacuum, so it remains valid at a continuous spectral edge.

<!-- page -->

# 6 · The charge and the two endpoints

Integrating $u$ in space defines a tempered distribution in time. Insert the cone cutoff from §3 against a Schwartz time test. The product is Schwartz in spacetime, and for compact time tests one may use a fixed spatial cutoff on the relevant cone. The generator identity therefore makes the spatial integral the constant $\langle\psi,H A\Omega\rangle$.

Take a Schwartz time test of integral one supported in Fourier space sufficiently close to zero. Multiply by $g(\mathbf x/L)$ with $g$ Schwartz, compact Fourier support and $g(0)=1$. For large $L$ the pairing vanishes by the lemma. After inserting the cone cutoff these products converge in Schwartz topology to the cutoff times the time test. On the cone, spatial polynomial weights are controlled by time weights, and on bounded sets all fixed derivatives converge. Thus the constant is zero. Since $H$ is bounded on $K$, density gives $H\psi=0$, impossible for a nonzero vector in this projection. This excludes every such point and proves the theorem.

## Sharpness for a generator

For a free real scalar of mass $m>0$ the normal-ordered energy density has only a two-particle creation term on the vacuum. Its coefficient contains
$$
 m^2-E_{\mathbf p}E_{\mathbf q}-\mathbf p\cdot\mathbf q .
$$
It is nonzero at equal arbitrarily small nonzero momenta. Hence $M_\Lambda=2m$ for every $\Lambda>0$ although the coefficient vanishes at total momentum zero. The full Fock gap is $m$. Restrict the family to even fields and its cyclic vacuum space. All energy-density data remain the same and the gap becomes $2m$. This proves sharpness of the factor two and the upper bound. Optimality of the additional cutoff term is a distinct question.

The proof avoids a separate spectral invariance assumption. [Bros and Epstein](https://arxiv.org/abs/hep-th/0204118) establish strong dispersion constraints from microcausality and spectral positivity. We make no priority claim for the resulting invariance properties. The calculation here concerns one implementing field in a bounded window.

<!-- page -->

# 7 · A fixed-resolution Yang–Mills test

In a physical Yang–Mills vacuum satisfying §1 use the centred total energy density. Let $f$ be a spatial Schwartz function with Fourier transform smooth, positive inside the radius $\Lambda$ and zero outside. For example take $\exp[-1/(1-|\mathbf k|^2/\Lambda^2)]$ inside. The separated Euclidean correlation of this same smearing at both ends is
$$
 C_f(t)=\int e^{-tw}|\widehat f(\mathbf k)|^2\,d\mu(w,\mathbf k),\qquad t>0 .
$$
Its lower spectral edge is exactly $M_\Lambda$ by positivity and the open ball definition. For $C_f\ne0$ and $\tau,t_0>0$ let $q=\sup_{t\ge t_0}C_f(t+\tau)/C_f(t)$. Log convexity makes this ratio increasing. Restricting the Laplace integral to an arbitrarily short interval above the edge bounds its exponential rate from above, and the edge bounds it from below. Telescoping the log ratios now gives
$$
 q=e^{-\tau M_\Lambda},\qquad
 \min\{\Lambda,-(\log q)/(2\tau)\}\le\Delta\le-(\log q)/\tau .
$$
If the correlation vanishes identically, the theorem gives $\Delta\ge\Lambda$. A late-time upper bound on the ratio strictly below one at **one fixed resolution** would suffice. A finite list of ratios supplies lower bounds on the supremum.

For the [Wilson phase application and field conventions](https://github.com/arivero/piongap/blob/63ed309dd7c79991957c80f6ceb1225f48de8d3e/papers/energy-density-gap/paper.md#5-application-to-the-wilson-yangmills-construction) one must identify the continued stress and its translation action. The local density is used before smearing in the proof. Only the measured correlation is band limited. Finite-volume fits require control of both the continuum and infinite-volume limits at fixed physical times before bounding the time tail. We have no such tail bound for four-dimensional Yang–Mills.

**Reproduction.** Run `python3 check.py` for rational near-boundary checks of both tips and the full ball. These test the geometry only. The analytic proof does not depend on them.
