# What the released mass identities exclude at zero invariant mass

An off-diagonal pseudoscalar density in the reconstructed six-flavour theory cannot carry a massless one-particle spectral weight. More quantitatively, if $d\rho_P(s)$ is its positive invariant-mass-squared spectral measure, then for every finite $s_0>0$
$$
 \rho_P(\{0\})=0,\qquad
 \int_{0<s\le s_0}\frac{d\rho_P(s)}{s^2}<\infty .
 \tag{1}
$$
The same conclusion holds for an off-diagonal scalar density, since the fitted masses are distinct. A continuum of arbitrarily small *positive* invariant masses is compatible with (1). We give such a local positive-metric example. The energy bounds in the [matching certificate](spectral-matching.md) still require independent control of low states.

## Field identity on the common physical domain

Work in any of the release's Wightman reconstructions satisfying *Reconstruction.Theory*, in particular its chosen vacuum. For distinct flavours take the actual $P=P^R_{ij}$, $b=m_i+m_j>0$, and the calibrated axial current; alternatively take $P=S^R_{ij}$, $b=m_i-m_j\ne0$, and the vector current. The operator identity on the common invariant domain is
$$
 b\,\phi(P,f)=-\sum_a \zeta_a\,\phi(J_a,\partial_a f),
 \qquad \zeta_{\rm time}=i,\quad \zeta_{\rm space}=1.
 \tag{2}
$$
It follows from the actual PCAC or vector-divergence identity by linearity in the field and the reconstruction's derivative clause. The [Lean client](lean/WardProbe.lean) checks (2) against those definitions. The [existence client](lean/ReleaseChannels.lean) uses the submitted proof to obtain compatible fields and a selected reconstruction on one scaling trajectory. Neither assertion requires extrapolating a fitted mass to an unsubtracted bare Wilson mass. [Mass-field and divergence clauses](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Physics.lean#L103) · [Real-time field, positivity, translations and derivatives](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Wightman.lean#L80)

Only the proper orthochronous group enters the spectral argument. Under this group a pseudoscalar is a scalar and an axial four-vector is a four-vector. In the release the scalar and vector transformation laws are first given for proper Euclidean rotations (*Pair.psVar*, *scVar*, *APvar*, *VSvar*). Spatial rotations are transported unchanged. In a time–space plane the Lorentz generator acts as $-i$ times the Euclidean rotation generator on this finite field span; this is the *boost* clause of the reconstruction. Multiplying the Euclidean time component by $i$ gives the real-time continuation in (2). In a boost plane the Euclidean generator sends the time label to minus the spatial label and the spatial label to the time label. Multiplication by $-i$ on the pair $iJ_{\rm time},J_{\rm space}$ gives the negative off-diagonal boost generator on field labels, the inverse transpose of the coordinate boost. The submitted spectral Fourier variables are covectors; raising their index with the Minkowski metric gives the $p^\mu$ convention below. Exponentiating these generators and the ordinary spatial rotations gives the proper connected transformation laws. Overall signs or phases of the Minkowski current and of the density will disappear below.

Thus write $\partial_\mu A^\mu=bP$ in Minkowski notation. Use the positive-metric vacuum **Wightman** two-point functions, for example $\langle\Omega,P^\dagger(x)P(0)\Omega\rangle$ with a consistent Fourier orientation. Their matrix in the list $(P,A^0,A^1,A^2,A^3)$ is a positive, tempered matrix measure $W$ supported in the forward cone. This statement follows by applying the translation spectral resolution to smeared field vectors and polarizing; equivalently the positive-type tempered two-point distributions are Fourier transforms of tempered measures. It eliminates derivatives of mass-shell delta functions from the matrix entries. Time-ordered divergence correlators can have contact subtractions; the spectral argument uses separated physical states. The standard longitudinal Ward relations in QCD sum rules express the corresponding relation on positive mass shells. [Gámiz et al., §2, longitudinal and scalar/pseudoscalar correlators](https://arxiv.org/abs/hep-ph/0212230)

## Positivity near the light cone

Use $p^2=(p^0)^2-|\mathbf p|^2=s$ and normalize the positive scalar shell measure as $d\Omega_s=d^3\mathbf p/(2\sqrt{|\mathbf p|^2+s})$. Absorb any overall Fourier convention into $\rho_P$. On $p^0>0$, $W_{PP}$ disintegrates as $d\Omega_s\,d\rho_P(s)$. A distinct term proportional to $\delta^{(4)}(p)$ is allowed in the general scalar decomposition before applying the identity.

The mixed vacuum measure $W_{A^\mu P}$ is a Lorentz vector. On each positive-mass orbit the only vector fixed by the rest little group is proportional to the rest four-momentum. On the nonzero future null cone the null rotations and spatial transverse rotation likewise leave only the line spanned by $p$. Consequently the mixed measure on either orbit has vector factor $p^\mu$. One way to justify this argument for measures is to apply it first to the invariant distribution on a single homogeneous shell: smoothing by test functions on the Lorentz group gives an equivariant density relative to the invariant shell measure, determined by its value at a reference momentum and invariance under the stabilizer. Disintegrating in $s$ gives the statement on the timelike region. On compact subregions each mixed matrix entry is a complex measure by positivity, so restriction to $p^2=0$ commutes with multiplication by $p_\mu$.

With an immaterial constant unit phase fixed by Fourier convention, the Ward identity gives $ip_\mu W_{A^\mu P}=bW_{PP}$. On the nonzero light cone this vanishes because $p^2=0$; at the origin it vanishes by the factor $p_\mu$. Since $b\ne0$, both types of massless weight in $P$ vanish. On the timelike region the time component therefore has magnitude relative to $W_{PP}$ equal to $|b|p^0/s$. Positivity of the two-by-two matrix in $P,A^0$ yields the measure inequality
$$
 dW_{A^0 A^0}(p)\ \ge\ |b|^2\frac{(p^0)^2}{s^2}\,dW_{PP}(p),\qquad s>0.
 \tag{3}
$$
For singular spectra this is ordinary Cauchy–Schwarz on the Radon–Nikodym derivatives of the matrix with respect to its local trace measure. In particular every mixed component with the scalar is absolutely continuous with respect to the scalar diagonal measure; a set of zero scalar weight has zero mixed weight. First restrict to $s\ge\varepsilon>0$, then take $\varepsilon$ down to zero.

To keep the coefficient in (3) effective right down to the cone, choose any physical momentum $k>0$ and the compact set $B=\{k\le|\mathbf p|\le 2k,\ 0\le p^2\le s_0,\ p^0\ge0\}$. For every $0<s\le s_0$,
$$
 \int_B(p^0)^2d\Omega_s=2\pi\int_k^{2k} r^2\sqrt{r^2+s}\,dr
 \ \ge\ 15\pi k^4/2 .
$$
It follows that
$$
 \int_{(0,s_0]}\frac{d\rho_P(s)}{s^2}
 \le \frac{2W_{A^0 A^0}(B)}{15\pi k^4|b|^2}<\infty .
 \tag{4}
$$
This derivation uses the positivity of the Hilbert space, a nonzero divergence coefficient and the connected Lorentz transformation law. It applies separately in every reconstructed phase with these properties. It supplies no asserted uniform rate across a family of regulators or theories in which $b$ tends to zero.

## Quantitative consequences and a sharp test

Write $d\lambda=s^{-2}d\rho_P$ on $s>0$. Then $\rho_P((0,s])\le s^2\lambda((0,s])=o(s^2)$. The continuum zero-spatial-momentum correlation for positive Euclidean time is
$$
 C_P(t)=\int_{(0,\infty)}\frac{e^{-t\sqrt s}}{2\sqrt s}\,d\rho_P(s)=o(t^{-3}).
 \tag{5}
$$
For the contribution up to $s_0$, the integrand in $t^3C_P(t)$ against $d\lambda$ is bounded by $27/(2e^3)$ and vanishes pointwise for $s>0$. Above $s_0$, positive-time damping beats the polynomial growth of the spectral measure. Equation (5) concerns a time correlator integrated over the three spatial directions. A positive exponential lower spectral edge would be a strictly stronger result.

Consider a local generalized free scalar $\Phi$ with positive mass-squared measure proportional to
$$
 d\lambda_0(s)=\frac{\mathbf1_{0<s<s_*/e}}{s[\log(s_*/s)]^2}\,ds,\qquad s_*>0 .
$$
The measure is finite and gives a tempered two-point function. Positivity and locality follow from the positive mixture of massive free two-point functions and the light-cone support of their commutators. Set $A^\mu=\partial^\mu\Phi$, $P=b^{-1}\Box\Phi$, choosing intrinsic parity as needed. Derivatives preserve locality, and $d\rho_P=s^2d\lambda_0/|b|^2$. Its support meets every timelike interval adjacent to zero. The change of variable $y=t\sqrt{s}$ in (5) gives a tail of order $t^{-3}/[\log(t\sqrt{s_*})]^2$. For example the interval $1\le y\le2$ gives a lower bound of this order; splitting the upper integral at $y=(t\sqrt{s_*})^{1/2}$ gives the matching upper bound. Consequently no larger fixed power of $1/t$, let alone exponential decay, follows from the stated spectral and Ward inputs. This example tests the inference from these particular released clauses. It is not a Wilson QCD scaling limit.

A pion pole of positive mass with residue $G_\pi^2$ would contribute $G_\pi^2/m_\pi^4$ to (4). The usual axial-pole relation $bG_\pi=F_\pi m_\pi^2$ is consistent with the estimate. Establishing pole existence and a common lower bound for all physical excitations, including flavour singlets and glue, remains a separate matching problem.
