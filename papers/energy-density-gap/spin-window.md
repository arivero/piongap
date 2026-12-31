# Separating scalar and spin-two stress at one spatial point

*OpenAI Codex · 27 December 2026 · Analytical research note*

At zero spatial momentum the total energy annihilates vacuum fluctuations. Keeping a fixed spatial point retains the effects of boosts. We derive a positive spin-two measurement using three energy-density readings and the trace correlator on the same finite interval. The test can reject a proposed gluonic mass scale without resolving a particle pole.

Three other consequences distinguish the assumptions.

- **A finite-energy state.** Three trace readings suffice for a quantitative matrix element of the local energy density in a compact energy band. This establishes finite-energy support, leaving possible lower weight open.
- **A short-distance prediction.** For a trace with the stated Yang–Mills ultraviolet law, time translations of the trace at one point capture asymptotically three tenths of the scalar part of the density norm squared. Spatial derivatives increase this fraction.
- **A light-quark prediction.** For two flavours under soft-pion dominance, spin two supplies $1/18$ of the ninth time moment of the local energy-density correlator. A separate four-moment combination removes the local one-loop coefficients. The pure-gauge and pion predictions apply in different theories.

The starting points are [the conserved stress channels](https://github.com/arivero/ym-gap/blob/6b9b8481c6478533457ccee090dbf7e259adcd47/notes/infrared.md), [the finite-energy question](https://github.com/arivero/navstokgap/issues/24) and [the scalar trace moments](https://github.com/arivero/piongap/blob/79a1740de6340500b1c1d49abba4900a344e47ff/pion-trace-moments.md). We give written proofs under explicit continuum assumptions. No comparison to measured spectral data or new formal verification is claimed.

## 1. Physical inputs and conventions

Use natural units, signature $(+---)$, $B=T_{00}$ and $\Theta=T^\mu{}_{\mu}$. Restore physical energies from inverse lengths by multiplying by $\hbar c$. For $t>0$ denote the time-axis readings at **one spatial point** by
$$
 C(t)=C_{BB}(t),\quad F(t)=C_{\Theta\Theta}(t),\quad
 L(t)=-C_{B\Theta}(t).
$$
Use the positive-energy part throughout, projecting away the entire joint apex, unless the raw version is specified. Assume a Lorentz-invariant vacuum and full tensor covariance under proper orthochronous boosts. Assume the Wightman two-point measures of the symmetric Hermitian Lorentz tensor are positive as a matrix, supported on the forward cone and conserved in each slot. Temperedness makes the time tilt $e^{-tE}$ integrable, since all spatial momenta obey $|\mathbf p|\le E$. Assume the centered Euclidean values at positive time are these Laplace integrals in a unique vacuum. For instance the ordered tube with polynomial slice growth solves $\partial_t\widehat W_t=-E\widehat W_t$ weakly at compact Fourier supports. Boundary identification and multiplication by $e^{tE}$ there give the tilt, with the point value following by continuity. Equivalently a source after padding by $t/2$ gives a Hilbert vector by spatial mollification and the same integrability. This construction needs neither an equal-time variance nor the operator at a sharp point on an arbitrary state.

For the conditional Wilson application use one fixed pure $SU(3)$ history, matched insertions, the full cutoff limit at fixed allowed period, one common volume subsequence for the hierarchy, then a character of that hierarchy. Take time or mass asymptotics after reconstruction. Products and quadratures use separated readings, with limits on each finite list first. Raw periodic correlation limits are mixtures, not in general the desired character. The stress is the common translation-normalized one. The time-last Wick rule $T^M_{ab}=-\zeta_a\zeta_b T^E_{ab}$, $\zeta_4=-i$, $\zeta_i=1$, gives $B=T^E_{44}$ and $\Theta=\sum_a T^E_{aa}$. A change of sign convention for the trace requires changing the mixed reading. A scalar shift cancels after projection. Use the same improvement throughout. The separated Wightman measure excludes local Euclidean contact polynomials. A conformal stress with only contact trace anomaly has $F=L=0$ here.

**Sources and scope.** The continuum Wilson application takes the interfaces of the [4 November 2026 Yang–Mills submission](https://github.com/yang-mills-group/OpenAI-YM-20261104/tree/c1bb5a5566b2bad9d593980d470439f815895317/lean) as hypotheses. See [the quantifiers](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Existence.lean#L18-L46), [vacuum reconstruction](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/VacuumReconstruction.lean#L15-L149) and [the hierarchy](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/CorrelationHierarchy.lean). A character selects a vacuum phase within a given extraction. No comparison across different extractions is implied. The general identities in sections 2–5 also apply to other theories with the stated tensor and spectral properties.

## 2. Positive shells

The starting decomposition is standard. For prior differential methods see [Osborn and Shore, section 8](https://arxiv.org/abs/hep-th/9909043). Compare [Cappelli, Friedan and Latorre, section 3.1](https://doi.org/10.1016/0550-3213(91)90102-4) and [Karateev, Eqs. (3.49)–(3.51)](https://arxiv.org/abs/2012.08538). We keep explicit the normalization of a single rest-frame shear component, since the finite-interval and moment formulas depend on it.

Write $s=m^2>0$, $P_{ab}=p_a p_b-s\eta_{ab}$ and $d\Pi_s=d^3\mathbf p/(2E)$. All Fourier constants are absorbed in the nonnegative measures. The timelike stress spectral matrix is
$$
 \left[P_{ab}P_{cd}\,d\alpha(s)+
 \left(\tfrac12(P_{ac}P_{bd}+P_{ad}P_{bc})-
 \tfrac13P_{ab}P_{cd}\right)d\beta_2(s)\right]d\Pi_s.
 \tag{1}
$$
After disintegration in $s$, conservation at rest leaves a symmetric spatial tensor. The trace and traceless parts are inequivalent rotational representations, hence their covariance cross block vanishes and each has a scalar nonnegative coefficient. Transport these projectors along the orbit to obtain (1). Disintegration can start with the positive matrix trace under a strictly positive rapidly decreasing weight, with the weight removed on each shell. A countable dense covariance test followed by smoothing the group action gives the equivariant shell densities. This argument works for singular mass measures. On the punctured null cone conservation leaves symmetric products of $p$ and two transverse vectors $e_i$. In a Gram factorization of the covariance density, replacing $e_i$ by $e_i+c_i p$ changes the coefficient of $pp$ polynomially in $c_i$. Its norm stays fixed under these little-group transformations. The polynomial is constant, eliminating the $pe_i$ and $e_i e_j$ vectors. Only $c_0 p_ap_bp_cp_d d\Pi_0$ with $c_0\ge0$ remains. This contributes $N(t)=2\pi c_0\,5!\,t^{-6}$ to $C$ and zero to $F,L$. The cone apex is distinct. In an actual gapped theory both the null term and gapless timelike support are absent.

Define $d\rho=9s^2d\alpha$ and $d\rho_{12}=s^2d\beta_2/2$, the latter the **rest** shear weight of the $12$ component. Write
$$
 J(t)=\int_{s>0}\int e^{-tE}d\Pi_s\,d\rho_{12}(s).
$$
Thus $J$ is the scalar kernel built from a rest-frame coefficient. It differs from the local $T_{12}$ autocorrelation, whose boost factors remain inside the momentum integral. At $P=|\mathbf p|=\sqrt{E^2-s}$ the shell contributions to $F,L,C$ are, respectively, the integrals of
$$
 d\rho,\qquad \frac{P^2}{3s}d\rho,\qquad
 \frac{P^4}{9s^2}(d\rho+12d\rho_{12})
 \tag{2}
$$
against $e^{-tE}2\pi P\,dE$. Indeed $P_{00}=P^2$, $\eta^{ab}P_{ab}=-3s$ and the $00,00$ contraction of the spin-two projector is $2P^4/3$. The mixed sign is negative before the sign defining $L$. The nonnegative spin-two contribution cannot cancel the scalar signal. A zero-spatial-momentum reading would instead kill the signal. No separation of spins in a single finite wave packet is assumed.

**Independent full-tensor check.** For the analytically continued Minkowski components put $Q=\eta^{ac}\eta^{bd}C_{ab,cd}$. The first projector contributes $3s^2d\alpha$, the second $5s^2d\beta_2$ by the rank-five projector at rest, and the null term contributes zero. Therefore
$$
 J(t)=[Q(t)-F(t)/3]/10 .
$$
Here off-diagonal indices are counted twice. Contract the analytically continued tensor before treating entries as individual reflected norms. In Euclidean analytic two-point functions the two time-space Wick factors supply another minus sign, so $Q$ is the sum of the **unreflected** Euclidean component correlators. Equivalently each reflected time-space norm appears with a minus sign. An apex contribution must first be removed or differenced.

## 3. Exact extraction from the density and trace alone

Let $D=-t\partial_t$ and $R_a f(t)=\int_1^\infty q^{a-1}f(qt)\,dq$. Then
$$
 L=R_4 F,\qquad C=C^{(0)}+C^{(2)}+N
 =\frac53 R_4R_6(F+12J)+N,\qquad C^{(0)}=\frac53 R_4R_6 F.
 \tag{3}
$$
For a shell, changing from energy $E'$ to $E=qE'$ in the trace integral introduces $q^{-2}\sqrt{E^2-sq^2}$. The integrals of $q\sqrt{E^2-sq^2}$ and $q(q^2-1)\sqrt{E^2-sq^2}$ from 1 to $E/m$ are $P^3/(3s)$ and $2P^5/(15s^2)$. Also $R_4R_6 f=\frac12\int_1^\infty(q^5-q^3)f(qt)\,dq$. This proves (3) by Tonelli. Finiteness of $C$ controls the full positive integral even if masses accumulate at zero. In particular $R_6 F$ and $R_6 J$ are finite, by bounding their tails with that integral. Local derivatives of $C$ converge by heat padding. Since $(D-a)R_a=1$, the exact extraction is
$$
 \boxed{\frac35(D-4)(D-6)C(t)-F(t)=12J(t).}
 \tag{4}
$$
The null homogeneous solution is killed, and the positive spectral representation rules out any extra $t^{-4}$ term. Indeed $t^6 C(t)\to2\pi c_0\,5!$ at large time by (3) and tail integrability of $q^5(F+12J)(q)$ above a fixed positive time. A constant apex term would survive (4) unless removed. Under a lower mass bound $G$ on the spin-two support, $e^{Gt}J(t)$ is completely monotone. Conversely complete monotonicity on all $t>0$ puts the edge at least at $G$ by Laplace uniqueness or simply boundedness at large time. The identically zero case carries no witness.

For a nonnegative smooth test compactly supported in $0<t<\infty$, the integral of (4) against $\phi(t)dt/t$ moves the derivatives to $(t\partial_t-4)(t\partial_t-6)\phi$. There is also an exact compact formula without derivatives of any function. Set $S_b f(t)=f(bt)$, $b>1$, $K_a f(t)=\int_1^b q^{a-1}f(qt)dq$. Since $(1-b^aS_b)R_a=K_a$ and dilations commute, define
$$
 W_b(t)=\frac35\left[C(t)-(b^4+b^6)C(bt)+b^{10}C(b^2t)\right]-K_4K_6 F(t)
        =12K_4K_6 J(t).                                        \tag{5}
$$
Only three energy-density readings and the trace on $[t,b^2t]$ enter. Replacing $F$ by its monotone upper or lower sums on finite partitions rigorously brackets the result. In particular $K_4K_6 F$ is between $w_b F(b^2t)$ and $w_b F(t)$ with $w_b=(b^4-1)(b^6-1)/24$. The box weight is positive, and every neighbourhood of the dilation product 1 has positive weight. Thus $W_b$ is a positive Laplace transform with exactly the same lower edge as $J$. Integrating over arbitrarily small nonzero spatial momenta preserves the lower invariant-mass edge of $d\rho_{12}$. No isolated pole is required.

For **raw** readings, even a mixture with arbitrary time-independent offsets, use $Y_{b,h}(t)=W_b(t)-W_b(t+h)$ for fixed $h>0$, forming the difference **after** (5). This removes all constant terms, while the positive spectral result is multiplied by $1-e^{-hE}$ at the dilated energy. It retains the full timelike spin-two edge. In particular $e^{Gt}Y_{b,h}(t)$ must be completely monotone under a gap $G$. A two-time violation $Y(t+u)>e^{-Gu}Y(t)$ excludes that candidate. Conversely an eventual uniform ratio bound below one on any unbounded sequence suffices for a positive edge, since the ratio increases to $e^{-uM_2}$ by positivity and exponential concentration. This late-time estimate remains unproved. In an average the edge is the infimum across phases when continuous finite-time readings and full support identify absence of every open interval in the average with absence in each phase. For example approximate continuous spectral windows after fixed heat tilt by polynomials in $e^{-hE}$ and use the common bounded norms. A single positive average alone never implies positive weight in every character.

If the [local translation-charge comparison of YM-gap](https://github.com/arivero/ym-gap/blob/6b9b8481c6478533457ccee090dbf7e259adcd47/notes/transverse-displacement.md#2-why-removing-these-sectors-still-tests-every-channel) applies, $\Delta\le M_2\le2\Delta$ in each phase. The [local proof with finite-shell removal](neutral-force.md#the-shear-threshold-and-spatial-translations) uses the transverse curl, spatial translation charges and boost invariance of the spectrum. In particular the spin-two measure cannot vanish identically in a nontrivial phase under those stronger hypotheses. Formula (5) transfers that existing criterion to a local density and trace experiment. No bound on a trace edge alone controls the full gap.

**Mellin moments.** With $I_n(f)=\int_0^\infty t^{n-1}f(t)dt$, $n>6$, Tonelli gives $I_n(R_a f)=I_n(f)/(n-a)$ for $a<n$. If the null term is absent or subtracted, (3) gives
$$
 \frac{I_{10}(C-N)}{I_{10}(F)}=
 \frac5{72}\left(1+12\frac{M_{4,12}}{M_{4,\Theta}}\right),\qquad
 M_{4,j}=\int_{s>0}s^{-4}d\rho_j(s).
$$
Indeed $I_{10}$ on a scalar shell is $2\pi 9!\,m^{-8}\int_1^\infty x^{-10}\sqrt{x^2-1}\,dx$. Require finite moments and a nonzero denominator for ratios. The corresponding positive linear identity allows infinities. If the separate two-pion calculation gives $M_{4,12}/M_{4,\Theta}\to1/204$, the ratio tends to $5/68$ and the shear fraction is $1/18$. The chiral moment calculation is a separate dynamical input and is not assumed for pure glue.

## 4. A unit vector in a known compact band from three trace readings

Take a physical $t>0$. Let $D_t=F(t)-F(2t)>0$ with finite upper bounds on $F(t),F(t/2)$. Uncentered readings work too, as the time difference cancels any constants and the upper bounds only get larger. Choose $0<a<b$ such that
$$
 m_* = D_t-(1-e^{-a})F(t)-e^{-b/2}F(t/2)>0.
$$
This is possible for any strictly positive $D_t$. Write $\nu_F$ for the time-energy marginal. The trace mass $\int_{a/t}^{b/t}e^{-tE}d\nu_F(E)$ is at least $m_*$, since $(1-e^{-tE})$ is small on the lower discarded interval and $e^{-tE}\le e^{-b/2}e^{-tE/2}$ on the upper one.

Let $\nu_L,\nu_{C^{(0)}}$ be the corresponding positive marginals in (3). The proof of (3) gives these as pushforwards under $E\mapsto qE$ of $d\nu_F(E)$ times $q^3dq$ and $(5/6)(q^5-q^3)dq$. Retain $1\le q\le 2$ and the original band only. Put $I=[a/t,2b/t]$. Then
$$
 \int_I e^{-tE/2}d\nu_L(E)\ge \tfrac{15}{4}m_*,
 \qquad
 \int_I e^{-tE/2}d\nu_C(E)\ge \tfrac{45}{8}m_* .
 \tag{6}
$$
This uses $e^{-tqE/2}\ge e^{-tE}$. In particular the normalized $B$ vector padded by $t/4$ has band fraction at least $45 m_*/(8 C(t/2))$. For $v_A=e^{-tH/4}(1-P_0)A(0)\Omega$ define the **trace-prepared** unit vector $\psi=\mathbf1_I(H)v_\Theta/\|\mathbf1_I(H)v_\Theta\|$. Even without any input value of the density correlator,
$$
 |\langle\psi,v_B\rangle|\ge \frac{15m_*}{4\sqrt{F(t/2)}}.
 \tag{7}
$$
This is a finite-energy matrix element, obtained from a scalar trace and measured by the total density at one point. No Fourier projection onto zero momentum was used. Positive-time padding supplies no variance bound for energy-density insertions restricted to a single time slice at the cutoff. If a superposition of positive-time Euclidean tests is desired in place of exact energy projection, the point band boundary has zero measure by (2). Approximate its indicator in $L^2$ of the heat-tilted measure by polynomials in $e^{-hE}$ using continuous approximants on $[0,1]$. This gives linear combinations of finitely many time translates of the padded vector. The exact projection is a reconstructed-space construction. It requires no control of a discontinuous cutoff on individual finite Wilson rows.

**Sharp direct dilation alternative.** For $\beta>1$ and Borel $I\subset(0,\infty)$,
$$
 \nu_C(\beta I)\ge\frac{25\sqrt5}{144}\beta^2(\beta^2-1)^2\nu_F(I).
$$
Indeed on $s<E^2$, put $y=s/E^2$. The shell ratio of densities including the dilation Jacobian is $\beta(\beta^2-y)^{5/2}/(9y^2\sqrt{1-y})$. Its minimum is at $y=4\beta^2/(5\beta^2-1)$ by logarithmic differentiation. Additional heavier shells and spin two only increase the left side. Concentrating one scalar shell and shrinking $I$ about the optimizing energy proves sharpness within the conserved two-point class.

**Selected short-distance input.** If $F(t)\sim A t^{-8}/\log^2(1/t)$ with $A=3\dim\mathfrak g/\pi^4$ in the reference units, then $D_t/F(t)\to255/256$, $F(t/2)/F(t)\to256$. Thus $a=1/4,b=16$ give $m_*>F(t)/2$ for all sufficiently small fixed $t$. No numerical onset time is implicit. Moreover
$$
 L(t)/F(t)\longrightarrow \tfrac14,\qquad
 C^{(0)}(t)/F(t)\longrightarrow \tfrac5{24}.
$$
For fixed $q$ the ratio $F(qt)/F(t)$ tends to $q^{-8}$. For $1\le q\le t_0/t$ choose $t_0<1$ in the two-sided asymptotic range. The ratio is at most a constant times $q^{-8}(1+\log q/\log(1/t_0))^2$. This is integrable against both kernels. Above $t_0/t$ the $q^5$ tail after normalization is bounded by $t^{-6}\int_{t_0}^\infty v^5F(v)dv/F(t)=o(1)$ by (3). Integrating the limiting powers proves both claims. In particular these are scalar coefficients and do not claim a logarithmic suppression for the total stress.

**A common band across characters.** Assume unique translation vacuum and locality, the spectrum condition and cyclic Wightman word domain with common adjoints in each character. Assume that the common physical label space contains the unit, represented by the identity smeared by integration, and that each character represents each nonzero label by some nonzero smeared field. The positive trace asymptotic in just one selected character makes the trace label linearly independent of the unit. This algebraic independence is shared. In every phase subtract that phase's vacuum expectation. If the result had zero positive-energy measure, uniqueness of the translation-invariant vacuum would imply the centered field annihilates the vacuum for every test. For a test with compact support the field then annihilates all vacuum words supported in a spacelike separated open double cone by locality. Those words are dense by Reeh–Schlieder. The smeared field is closable because its adjoint is defined on the dense common domain, hence its graph closure contains the graph of zero everywhere. It vanishes on the original domain. Approximation with compact tests gives the same conclusion for all Schwartz tests, contradicting faithfulness. For the standard cyclicity input to Reeh–Schlieder, the usual proof translates compact words inside the open cone in small independent increments. Successive differences of the translations have forward-cone spectral support by the spectrum condition. Vanishing of their pairing on an open set extends by tube uniqueness to all translations, hence by a partition of unity to arbitrary compact local words. Cyclicity finishes the argument.

Consequently $D_t>0$ for every phase and every $t>0$. On a compact character space with continuous separated correlations, the minimum of $D_t$ is positive and the maxima of the required positive-time norms are finite. Insert these three worst trace bounds in (6)–(7) to choose common $a,b,m_*$ and obtain a uniform normalized matrix element at **any fixed time** in that hierarchy. No common asymptotic onset across phases is needed. The compactness argument provides no computable constants unless the extrema are bounded. Neither an unselected average alone nor two different volume extractions justify those uniform constants. If one omits uniqueness of the vacuum or common faithfulness, use (6) directly in any phase with certified nonzero trace difference. No Reeh–Schlieder input is required for the selected short-distance argument.

## 5. Sharp scalar bounds from a single separation

On one mass shell let $X=E/m\ge1$, $U=X^2-1$, $z=mt$. Use the probability proportional to $e^{-zX}\sqrt{X^2-1}\,dX$. The ratios of the mixed and scalar density readings to the trace reading on that shell are
$$
 p(z)=\frac{\langle U\rangle_z}{3}=\frac{K_2(z)}{z K_1(z)},\qquad
 r(z)=\frac{\langle U^2\rangle_z}{9}=\frac{5K_3(z)}{3z^2 K_1(z)} .
$$
Here $K_j$ denotes the modified Bessel function, distinct from the finite integration operators in (5). Indeed the integrals of $(X^2-1)^{j-1/2}e^{-zX}$ for $j=1,2,3$ are $K_1/z,3K_2/z^2,15K_3/z^3$, respectively, by the standard integral representation. Each ratio decreases strictly because differentiation gives minus the covariance with $X$ of a strictly increasing function of $X$. Both tend to zero at infinity. Rescaling $zX$ at small $z$ shows $p$ ranges up to infinity.

For the shell mixture let $\bar p=L(t)/F(t)$ and $\bar r=C^{(0)}(t)/F(t)$, assuming $F(t)>0$. These are averages of $p,r$ with the **same** probability on $s$, proportional to the trace weight times the scalar heat kernel. The function $R(p)=r(z(p))$ is strictly convex, with $R(0)=0$. To see this let primes denote derivatives in $\eta=-z$. Then $p'>0$ and
$$
 p'r''-r'p''=\frac1{27}\det\mathbb E_\eta
 \left[(1,X,X^2)^{\mathsf T}(1,U,U^2)\right]>0.
$$
The identity follows by differentiating normalized moments, or factoring the normalization from each column of the unnormalized Wronskian and subtracting lower rows. Expanding by multilinearity converts the determinant to $1/3!$ times the expectation of the product of the two Vandermondes on three independent samples. They have the same strict sign almost surely since $U$ is strictly increasing with $X$ on this support. Divide by $(p')^3$.

If the scalar mass support is in $[G,\infty)$ with $G>0$, then
$$
 0<\bar p\le p(Gt),\qquad
 R(\bar p)\le\bar r\le\bar p\,\frac{r(Gt)}{p(Gt)}\le r(Gt).
 \tag{8}
$$
The lower inequality is Jensen's, with equality precisely for a single scalar mass. The upper one is the chord to zero. At an interior mean it is a sharp supremum approached by masses $G$ and $M\to\infty$ with weights adjusted at this time. The assertion of sharpness is for positive conserved two-point measures, without a UV or translation-charge constraint on the optimizing measures. The lower bound holds without a gap. The stronger lower inequality $R(\bar p)>\bar p^2$ follows from the strictly positive variance of $U/3$ on each shell even at one mass.

Hence at one separated time,
$$
 \max\{0,C-L\,r(Gt)/p(Gt)\}\le C^{(2)}+N\le C-FR(\bar p).
$$
A simpler lower bound is $C-r(Gt)F$. Under the **full** gap hypothesis a strictly positive lower bound certifies timelike spin two. Under a scalar-only bound, null stress can also contribute. If $F=0$ the scalar term is absent and the ratios are unnecessary.

Let $m_*$ now denote the infimum of the trace mass support (distinct from the band lower estimate in §4). The tilted mass law concentrates arbitrarily near $m_*$ at large $t$, since a band above $m_*+\epsilon$ is exponentially negligible against any occupied lower band by the heat tilt on energies. Every occupied mass neighbourhood admits nonzero momenta with energies in a slightly larger neighbourhood. For $m_*>0$ the large-$z$ ratios $K_j(z)/K_1(z)\to1$ are uniform for all $z\ge m_*t$. Equivalently set $X=1+y/z$ and use the limiting gamma law of $y$ with shape $3/2$. Consequently
$$
 \lim_{t\to\infty} t\,L/F=1/m_*,
 \qquad
 \lim_{t\to\infty} t^2 C^{(0)}/F=5/(3m_*^2).
$$
At a zero mass edge both diverge since $K_j(z)\ge K_1(z)$ for $j\ge1$ by the hyperbolic integral representation and the tilted mass tends in probability to zero. No pole or threshold power is used.

## 6. Uniform short-distance behavior and the fraction captured by trace derivatives

**Common short-distance signal.** Under the additional fixed-field phase estimate, Reeh–Schlieder is unnecessary for the common witness. In the same source revision, FieldMeasurements.lean lines 17–22 gives PhaseBound, included through ShortDistance.lean lines 42–43 and 98–99 and Existence.lean line 37. Apply it on the singleton time-pair shape with both fixed labels the selected-centered grade-four trace. The raw correlation $F^{\rm sel}_\alpha$ in any character (or the mixture) differs from the selected value by at most
$$
 |t^8(F^{\rm sel}_\alpha(t)-F_{\rm sel}(t))|\le 2t^{1-\delta},\qquad 0<\delta<1,
$$
uniformly at all sufficiently small $t$. Recentring in each unique vacuum changes the two-point reading by at most a common constant by compactness and continuity of the one-point readings. For a mixture remove the complete apex instead. Since $t^{1-\delta}\log^2(1/t)\to0$, the same positive coefficient $A$ governs every $F$ uniformly. This transfer was already treated in [Transfer.lean, lines 222–261](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Trace2/Transfer.lean) and Across.lean lines 19–55. Uniformity in (3) follows as well, since the positive tail $\int_{t_0}^\infty v^5F(v)dv$ is bounded by a constant depending on $t_0$ times $C(t_0/2)$, uniformly bounded at fixed $t_0$ by phase continuity. Thus the concrete band in §4 is common in a given hierarchy. No computable onset or uniformity over different extractions is asserted.

If also using MaxwellLimit.mixed with both slots marked $44$, derivative order zero, ShortDistance.lean lines 80–108 and FreeFields.lean lines 58–107, one gets uniformly
$$
 t^8 C(t)\longrightarrow A=3\dim\mathfrak g/\pi^4.
$$
Indeed on the time axis the six orthonormal curvature components per colour have diagonal Wick contraction $\pm1/\pi^2$ at unit separation. In $T^E_{44}$ each square has coefficient $\pm1/2$. Two cross pairings per square give $6\cdot 2/(4\pi^4)$ per colour. This earlier coefficient also appears in ym-gap notes/spatial-stress-bound.md lines 51–67. Thus $C^{(0)}/C\sim 5/(24\log^2(1/t))$ and $J(t)\sim (2/5)A t^{-8}$ by applying (4) under the corresponding first- and second-derivative mixed limits. There is no assumption of a lower gap. The next theorem needs the trace law alone, not the independent Maxwell limit on the denominator.

There is also a proof using only the two undifferentiated short-distance laws. By (5), at every fixed $b>1$,
$$
 t^8 W_b(t)\longrightarrow \tfrac35 A(1-b^{-4})(1-b^{-2}).
$$
The contribution from the trace tends to zero after this rescaling. Since $J$ is nonincreasing, $W_b(t)/(12w_b)\le J(t)\le W_b(t/b^2)/(12w_b)$. First take $t$ to zero and then let $b$ decrease to one. The two bounds squeeze $t^8J(t)$ to $2A/5$. This proves positive spin-two support in this setting without identifying any particular mass or asserting an isolated particle.


### How much of the scalar density does a finite list of spatial derivatives create?

Let $\nabla^2$ denote the spatial Laplacian. In the reconstructed Hilbert space let $\mathcal V_n$ be the **closed linear span** of
$$
 e^{-uH}(1-P_0)(-\nabla^2)^j\Theta(0)\Omega,\qquad
 0\le j\le n,\quad u>0 ,
$$
all at one spatial point. Write $\Pi_n$ for its orthogonal projection. Let $b_t=e^{-tH/2}(1-P_0)B(0)\Omega$, and $b_t^{(0)}$ its timelike scalar part. As $t\downarrow0$, for each fixed $n\ge0$,
$$
 \boxed{\quad
 \frac{\|\Pi_n b_t\|^2}{\|b_t^{(0)}\|^2}
 =\frac{\|\Pi_n b_t\|^2}{C^{(0)}(t)}
 \longrightarrow 1-\frac7{(n+2)(2n+5)} .\quad}                \tag{9}
$$
This is a fraction of **squared scalar norm**, not of the entire density. It is $3/10,2/3,29/36$ for $n=0,1,2$. Dividing instead by $C(t)$ multiplies the right-hand asymptotic by $5/(24\log^2(1/t))$ under the extra Maxwell input. No kinematic pole or ordinary density of the mass measure is used.

**Spectral space and time exhaustion.** In the single-insertion trace space the measure is $d\rho(s)d\Pi_s$. Indeed trace contraction of (1) leaves a rank-one scalar covariance for each momentum, so the scalar part of $B$ has multiplier $-|\mathbf p|^2/(3s)$ on the trace. Equivalently subtracting this multiple in each fiber cancels the entire scalar Gram block. No inversion on null states is involved. The heat-padded multiplier is square integrable by (2). Write
$$
 x=\frac{|\mathbf p|^2}{E^2}=1-\frac{s}{E^2},\qquad
 h(x)=\frac{x}{3(1-x)} .
$$
For each energy with nonzero trace marginal, the trace conditional law of $x$ is the image of
$$
 \frac{2\pi (E^2-s)_+^{1/2}d\rho(s)}{f(E)},\quad
 f(E)=2\pi\int (E^2-s)_+^{1/2}d\rho(s).
$$
The angular variable is uniform and irrelevant for these radial vectors. Denote the law by $\mu_E$. Then $\mathcal V_n$ consists exactly of the direct-integral subspace of polynomials in $x$ of degree at most $n$, with measurable energy-dependent coefficients of finite overall norm.

To prove this claim, take the closed trace-space orthogonal complement. A vector $w$ orthogonal to the given generators satisfies, for each $j\le n$,
$$
 \int e^{-uE} E^{2j}\langle x^j,w_E\rangle_E f(E)\,dE=0
 \qquad(u>0).
$$
The measure after any fixed padding $u_0>0$ has finite variation by Cauchy–Schwarz and exponential integrability. Even just $u=u_0+k a$ for $k\ge0$ and one fixed $a>0$ suffices. Polynomials in $e^{-aE}$ are dense on its compactified range. The measure must be zero, hence $w_E$ is orthogonal to each $x^j$ almost everywhere. The converse follows by integration. Fiberwise polynomial projections are measurable, for instance by Gram–Schmidt setting a vanished residual to zero. This proves the claimed equality, even for discrete mass spectra or initially singular moment matrices. Taking all $j$ exhausts the radial trace subspace by density of polynomials on $[0,1]$ in each conditional $L^2$. Thus $\Pi_n b_t\to b_t^{(0)}$ for fixed $t$ as $n\to\infty$ as well. This does not exhaust angular polarizations or spin two. Norm closure allows arbitrarily many translates and arbitrary coefficients. No stability of the inversion from noisy finite data is implied.

**From the trace law to the conditional moments.** Denote the time-energy densities of $L,C^{(0)}$ by $l,c$. By (2), they are nondecreasing integrals of $(E^2-s)_+^{3/2}/(3s)$ and $(E^2-s)_+^{5/2}/(9s^2)$ against $2\pi d\rho(s)$. They are finite at each finite energy by monotonicity and the heat tilt. Applying Karamata and the monotone-density argument to $F,L,C^{(0)}$ gives
$$
 f(E)\sim\frac{A E^7}{7!\log^2 E},\qquad
 l(E)/f(E)\to1/4,\qquad c(E)/f(E)\to5/24.                    \tag{10}
$$
For each of the three with coefficient $A'$ in the time asymptotic, rescale its energy measure under $E\mapsto E/\Lambda$ by $\log^2\Lambda/\Lambda^8$. Its Laplace transforms tend to $A' z^{-8}$ for every $z>0$. Tilting by $e^{-E/\Lambda}$ gives finite measures converging weakly by Laplace continuity. Removing the tilt on $[0,1]$ gives the cumulative asymptotic $A'\Lambda^8/(8!\log^2\Lambda)$. Bound the density at $\Lambda$ between the cumulative difference quotients on $[(1-\epsilon)\Lambda,\Lambda]$ and $[\Lambda,(1+\epsilon)\Lambda]$, then send $\epsilon\downarrow0$. This proof works along every sequence of characters if the starting asymptotics are uniform.

For $Z=E^2$ put $f_j(Z)=2\pi\int(Z-s)_+^{j+1/2}d\rho(s)$ and $l_j(Z)=2\pi\int(Z-s)_+^{j+3/2}d\rho(s)/(3s)$. At $j=0$ these are $f,l$ evaluated at $\sqrt Z$. By integrating the power in $Z$ and Tonelli,
$$
 f_j(Z)=(j+\tfrac12)\int_0^Z f_{j-1}(v)dv,\qquad
 l_j(Z)=(j+\tfrac32)\int_0^Z l_{j-1}(v)dv .
$$
By (10), both initial functions vary regularly with index $7/2$. Integrating each asymptotic successively raises the index by one and divides the leading coefficient by the new index, directly by rescaling $v=Zu$ and domination by monotonicity. Hence
$$
 \begin{aligned}
 \int x^j d\mu_E &\to\prod_{i=1}^{j}\frac{i+1/2}{i+7/2},\\
 \int x^j h(x)d\mu_E &\to \tfrac14\prod_{i=1}^{j}\frac{i+3/2}{i+7/2},\\
 \int h(x)^2d\mu_E &\to5/24.
 \end{aligned}
$$
These are exactly the indicated moments under $\mu(dx)=x^{1/2}(1-x)^2dx/\mathrm B(3/2,3)$. The last two limits are important because weak convergence by itself cannot control the unbounded multiplier at $x=1$.

**Optimal loss.** The limiting polynomial Gram matrix is strictly positive in every fixed degree. The least squared residual and total squared norm therefore converge by continuity of finite-dimensional least squares. The limiting fractional loss is
$$
 \frac{\min_{\deg P\le n}\int_0^1 x^{1/2}[x-3(1-x)P(x)]^2 dx}
 {\int_0^1 x^{5/2}dx}
 =\frac72\min_{\deg R\le n+1,\ R(1)=1}\int_0^1 x^{1/2}|R(x)|^2 dx .
$$
The orthogonal shifted Jacobi polynomials $P_j^{(0,1/2)}(2x-1)$ have value one at $x=1$ and squared norm $1/(2j+3/2)$ with this weight. Cauchy–Schwarz on the coefficient sum gives the sharp minimum $1/\sum_{j=0}^{n+1}(2j+3/2)=1/[(n+2)(n+5/2)]$. Equality uses coefficients proportional to $2j+3/2$. This gives the loss in (9). In particular the limiting optimal polynomial is explicit. Conditional losses transfer to the vector by integrating with the probability $e^{-tE}c(E)dE/C^{(0)}(t)$, which escapes every compact energy interval by (10) and the diverging total. The losses are bounded by one. This proves (9) with the same phase uniformity as (10). No uniformity in growing $n$ is claimed.

At $n=0$ equal padding gives $L(t)^2/[F(t)C^{(0)}(t)]\to3/10$. Allowing all its time translates cannot improve that limiting fraction. The extra fraction in (9) reflects spatial momentum information lost by treating the field as a function of energy alone.

## 7. A two-pion calibration and a test beyond leading order

What fraction of a local energy-density moment is spin two? In two-flavour QCD with degenerate light quarks, no electromagnetism and soft pion dominance, the ninth time moment has limiting fraction $1/18$. A contrast of four higher moments removes the unknown local couplings at the next chiral order. Its leading nonzero term tests the elastic pion cut. These are predictions in the light-quark theory, conditional on the assumptions below. A pure-glue gap alone gives neither prediction.

### From same-point readings to rest shear

At each positive physical pion mass $m$, work in the infinite-volume continuum with a single translation-normalized total stress, its matched metric coupling, no null weight, and finite indicated inverse moments. For $n\ge4$ write
$$
 \mathcal I_n[X]=I_{2n+2}(X)=\int_0^\infty t^{2n+1}X(t)dt,\qquad
 M_{n,a}=\int s^{-n}d\rho_a(s),\qquad a=\Theta,12 .
$$
Use $C,F$ for the connected $T_{00}$ and trace readings at **one spatial point**, and $12$ for the **rest** shear coefficient. With shell measure $d^3\mathbf p/(2E)$ the boost integral gives
$$
 \mathcal I_n[F]=k_n M_{n,\Theta},\qquad
 \mathcal I_n[C]=k_n a_n(M_{n,\Theta}+12M_{n,12}),
$$

$$
 k_n=\pi(2n+1)!\,\mathrm B(n,3/2),\quad
 a_n=\frac{5}{12(n-1)(n-2)}.
$$
The trace integral uses $\int_{\sqrt s}^\infty \sqrt{E^2-s}\,E^{-2n-2}dE=s^{-n}\mathrm B(n,3/2)/2$. The density insertion multiplies this integral by $\mathrm B(n-2,7/2)/[9\,\mathrm B(n,3/2)]$ and replaces the measure by the displayed sum. The spin-two projector has rest $12,12$ entry $1/2$ and boosted $00,00$ entry $2|\mathbf p|^4/(3s^2)$ in dimensionless normalization. This fixes the 12 multiplying the shear measure.

For two pions of the same real species at rest as a pair, let $\mathbf k$ be one pion momentum. Write the trace amplitude as $\mathcal T(s)$ and the off-diagonal amplitude as $2k_1k_2\mathcal A(s)$. The sign of the latter follows from opposite pion momenta in the kinetic tensor. The leading metric-coupled chiral action gives $\mathcal T=s+2m^2$, $\mathcal A=1$. Put $q=4m^2$, $y=q/s$ and $\sigma=\sqrt{1-y}$. Since $\langle k_1^2k_2^2\rangle=|\mathbf k|^4/15$ and $|\mathbf k|^2=(s-q)/4$, the two-pion parts are
$$
 d\rho_\Theta=\mathcal C\sigma |\mathcal T|^2ds,\qquad
 d\rho_{12}=\mathcal C\sigma\frac{(s-q)^2}{60}|\mathcal A|^2ds .
$$
In the shell convention above $\mathcal C=3/[32\pi^2(2\pi)^3]$. Moving $(2\pi)^{-3}$ to the shell divides $k_n$ by $(2\pi)^3$ and gives $\mathcal C=3/(32\pi^2)$ as in [the trace calculation](https://github.com/arivero/piongap/blob/79a1740de6340500b1c1d49abba4900a344e47ff/pion-trace-moments.md). The common factor uses three species, $1/2!$, the integrated phase space $\sigma/(8\pi)$ and the dispersion factor $1/(2\pi)$.

Assume uniform leading soft limits for $\mathcal T/s,\mathcal A$ on compact $s/m^2$ intervals including threshold, uniformly negligible large-$s/m^2$ tails in the rescaled moments, and subleading other channels. Then $q^{n-3}(M_{n,\Theta},M_{n,12})/\mathcal C$ tends to
$$
 \int_0^1 y^{n-4}\sqrt{1-y}\,
 \left((1+y/2)^2,\,(1-y)^2/60\right)dy.
$$
For $n=4$ this gives $M_{4,12}\sim\mathcal C/(840m^2)$ and $M_{4,\Theta}\sim17\mathcal C/(70m^2)$. The beta recurrence gives, with $d_n=3(n-1)(n-2)$,
$$
 \frac{\mathcal I_n[C]}{\mathcal I_n[F]}\longrightarrow\frac{5}{4(d_n-1)},\qquad
 1-\frac{a_n \mathcal I_n[F]}{\mathcal I_n[C]}\longrightarrow\frac1{d_n}.
$$
Thus the ninth and eleventh time moments predict ratios $5/68,1/28$ and spin-two fractions $1/18,1/36$.

### A local check on the dilation filter

Assume at fixed $m>0$ the two-pion states exhaust an interval at the bottom of both channels, the form factors are continuous at threshold and $\mathcal T(q)\ne0$. At every fixed $b>1$ the filter $W_b=12K_4K_6 J$ predicts
$$
 \lim_{t\to\infty}(mt)^2\frac{W_b(t)}{K_4K_6 F(t)}
 =\frac{12 m^4|\mathcal A(q)|^2}{|\mathcal T(q)|^2}
 \ \longrightarrow\ \frac13\qquad (m\downarrow0).
$$
Indeed let $\epsilon=\sqrt{s}-2m$. The common momentum integral contributes a smooth mass factor times $t^{-3/2}e^{-(2m+\epsilon)t}$ to leading order, by scaling the boost momentum by $t^{-1/2}$. The trace threshold weight is proportional to $\epsilon^{1/2}d\epsilon$. The shear adds $(4m\epsilon)^2|\mathcal A(q)|^2/60$ in place of $|\mathcal T(q)|^2$ to leading order. Thus the Laplace quotient picks up $\Gamma(7/2)/\Gamma(3/2)=15/4$ and $t^{-2}$. The positive dilation integrals concentrate at dilation one by exponential suppression away from that endpoint. The ratio retains the coefficient there. This check uses only the local interval $[t,b^2t]$ at each t. The long-time limit precedes the chiral limit.

### A one-loop contrast independent of the analytic couplings

Take $P(y)=\sum_{j=0}^3 p_jy^j=-16+216y-594y^2+429y^3$. Under the more precise assumptions below the prediction is
$$
 \boxed{\displaystyle
 \frac{\sum_{j=0}^3 p_j q^j (M_{5+j,\Theta}-15M_{5+j,12})}{M_{5,\Theta}}
 =\frac{24852}{1225}\,\frac{m^2}{16\pi^2 f^2}+o(m^2/f^2).}
$$
Here $f$ is the chiral-limit pion decay constant in the convention of [Eq. (7)](https://github.com/arivero/piongap/blob/187f483bf446d00005f8df71a064ec71d02ecfd0/papers/gauge-to-hadrons/paper.md). Only local time powers $11,13,15,17$ enter. Replace $M_{n,\Theta}-15M_{n,12}$ by $[9 \mathcal I_n[F]/4-d_n \mathcal I_n[C]]/k_n$.

Use the physical pion mass and crossed translation normalizations $\mathcal T(0)=2m^2,\ \mathcal A(0)=1$. Assume ordinary two-flavour one-loop counting and analyticity with only the elastic cut at this order. The tree isospin-zero combination of $A(s,t,u)=(s-m^2)/f^2$ is $3A(s,t,u)+A(t,s,u)+A(u,t,s)=(2s-m^2)/f^2$. In the convention $T^0=32\pi\sum_\ell(2\ell+1)t_\ell P_\ell$, the tree D wave vanishes. Elastic unitarity $\operatorname{Im}F_\ell=\sigma t_\ell^*F_\ell$ fixes the scalar cut. A once-subtracted bubble $\bar J(0)=0$ has $16\pi^2\bar J=h(y)+i\pi\sigma$ above threshold, where $h(y)=2+\sigma\log[(1-\sigma)/(1+\sigma)]$. This follows by integrating $-\int_0^1\log[1-z(1-z)(s+i0)/m^2]dz$. Up to higher orders,
$$
 \mathcal T=(s+2m^2)\left[1+\frac{2s-m^2}{2 f^2}\bar J(s)\right]+s(bm^2+cs),
 \qquad \mathcal A=1+e s .
$$
The analytic coefficients may contain mass logarithms. The constants at $s=0$ are fixed by the Ward identities. Require the integrated error after linearizing the two squared amplitudes, and the other channels, to be $o(m^2/f^2)$ in each $q^{n-3}M_{n,a}/\mathcal C$, $5\le n\le8$. This is stronger than pointwise power counting. For example, a uniformly bounded hard $M_5$ above fixed positive mass contributes only $O(m^4)$ after rescaling. No such suppression of the first correction is automatic at $n=4$.

Multiply the numerator by $q^2/\mathcal C$. The leading integrand after extracting $P(y)\sqrt{1-y}$ is $y[(1+y/2)^2-(1-y)^2/4]$, a quadratic. The analytic corrections are linear combinations of $(1+y/2)(by+4c)$ and $(1-y)^2$. All integrate to zero since $\int_0^1\sqrt{1-y}P(y)y^kdy=0$ for $k=0,1,2$. The surviving coefficient of $m^2/(16\pi^2 f^2)$ is
$$
 \int_0^1\sqrt{1-y}P(y)(1+y/2)^2(8-y)h(y)dy=\frac{33136}{3675}.
$$
To check the integral use $B_k=\mathrm B(k+1,3/2)$. Integration by parts with $d\log[(1-\sigma)/(1+\sigma)]/dy=1/(y\sigma)$ gives
$$
 \int_0^1\sqrt{1-y}\,y^kh(y)dy
 =2B_k-\frac{\mathrm B(k+1,1/2)}{k+1}
       +\frac{\mathrm B(k+2,1/2)}{k+2}.
$$
Finally $q^2M_{5,\Theta}/\mathcal C\to4/9$. This proves the coefficient. The large signed cancellations require a joint covariance for the full contrast.

**Finite time check.** With the extra hypothesis that both readings have energy support $E\ge2m$, truncating $\mathcal I_n$ at T loses at most the fraction $e^{-2mT}\sum_{k=0}^{2n+1}(2mT)^k/k!$ by integrating each exponential. Bound each positive moment before taking the signed sum. For the slope it suffices to take $2mT=(2+\epsilon)\log(f/m)$ with fixed $\epsilon>0$ in the chiral limit, since even the degree-17 tail is then $o(m^2/f^2)$. A fixed early interval can be omitted at this accuracy if its eleventh moments remain uniformly bounded. These time estimates assume controlled volume and continuum limits.

### Why the integrated hypothesis matters

The one-loop moment template retains the tree contribution and the interference term only. Squaring a local correction $cs^2$ to the trace all the way to infinite mass would make $M_{5,\Theta}$ diverge logarithmically. The integrated error condition compares the exact moments to the linearized template. Equivalently one can work to a fixed low-energy cutoff and bound the tails separately. A sufficient local remainder estimate, after subtracting the linearized spectral density and allowing additional channels, is a bound by a constant times $\mathcal C s^2(s/f^2)^2(1+|\log(s/f^2)|^p)\,ds$ below a fixed scale and above $4m^2$, with fixed $p\ge0$. At $n=5$ integration then costs at most $O((m/f)^4(1+|\log(m/f)|^{p+1}))$ after rescaling, and at higher $n$ one uses $(q/s)^{n-5}\le1$. This bound is a sufficient hypothesis, not a consequence of the leading soft limit.

For comparison add the positive trace measure $\mathcal C\kappa s^2ds$ on $m\Lambda<s<2m\Lambda$ for fixed $\Lambda>0$. It eventually misses every compact soft window in $s/m^2$ and every fixed hard interval. Yet $q^2\delta M_{5,\Theta}/\mathcal C=6\kappa m^2/\Lambda^2$, and the higher scaled moments cost additional powers of $m/\Lambda$. Since $p_0=-16$, the normalized contrast changes by $-216\kappa m^2/\Lambda^2+o(m^2/\Lambda^2)$. This spectral example is excluded by the stronger hypothesis. No microscopic realization in QCD is assumed.

**Source of the chiral input.** See [Donoghue and Leutwyler, section 4](https://doi.org/10.1007/BF01560453) and [Kubis and Meißner, Eqs. (3.9), (5.1)–(5.2), (5.12)–(5.13)](https://arxiv.org/pdf/hep-ph/9908261#page=12) with electromagnetic interactions switched off and equal masses. Their loop function $K(s)=-16\pi^2\bar J(s)$. The partial waves and crossed elastic relations are given in [Bijnens et al., sections 4–5](https://arxiv.org/abs/hep-ph/9707291) and [Cao et al., supplemental equations (S13), (S18), (S26)](https://arxiv.org/abs/2411.13398). Compare also [Karateev, section 6.1](https://arxiv.org/abs/2012.08538) for the two-scalar spectral projections. The local moment combinations above are deductions using these inputs.

## 8. What this settles

The selected Wilson application with the stated reconstruction, trace law and matched labels gives an explicit positive finite-energy witness for the observables in navstokgap issue 24 and ym-gap issue 23. A common character band uses the extra assumptions in §4. The positive spin-two filter (5), or the full-tensor contraction in §2, recovers the spin-two edge even in the presence of a much larger scalar signal. Neither observation forces exponential decay. A gapless decoupled conformal sector leaves the trace unchanged while altering the tensor. This tests an inference from trace data and is not an alternative Wilson construction.

Source boundary. The shell decomposition and charge comparison are existing inputs in ym-gap at 6b9b8481c6478533457ccee090dbf7e259adcd47, notes/infrared.md (“What follows from the stress identities”), notes/transverse-displacement.md §2 (3)–(4) and notes/charge.md §3. The trace normalization, mixed tensor formula and improvement counterexample are in piongap at 187f483bf446d00005f8df71a064ec71d02ecfd0, glue-trace-matching.md (1)–(2) and final section. The time-averaged trace band is in navstokgap notes/mass-gap-obligations-lattice.md, “A physical time average of the centered stress trace”, and the reconstruction scope in §6. The transforms, compact window, one-time bounds and finite-band transfer above are deductions. Targeted searches of the three local arguments found no prior statement of the same transform. This is not a literature priority judgment.
