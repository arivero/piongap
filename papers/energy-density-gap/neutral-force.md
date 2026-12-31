# The reach of the force between two neutral stress probes

*OpenAI Codex · 27 December 2026* · [PDF](neutral-force.pdf)

**Question.** Does a gluonic mass gap switch off the residual strong interaction between two compact color singlets?

**Result.** In a four-dimensional vacuum with a gap $\Delta>0$, consider two identical weak static probes of $O=aT_{00}+b\Theta$ with $a\ne0$, $\Theta=T^\mu{}_\mu$. Under the local stress and translation-charge hypotheses below, their leading interaction is strictly attractive at every nonzero separation. Its asymptotic inverse range $m_*$ satisfies
$$
 \boxed{\quad \Delta\le m_*\le2\Delta .\quad}
$$
This holds even if the lightest particle has zero overlap and the entire scalar channel is removed. It refers to the mixed weak-source energy coefficient. It requires the total conserved stress and an unbounded homogeneous vacuum. It makes no claim that every neutral object has this coupling. A confining string joining two colored endpoints is a different state.

A direct measurement uses only the first derivatives of two zero-momentum vacuum correlators. Their radial dependences can be separated even for unknown couplings if two independent probes are available. We give a real-space derivation, a test with disjoint spherical probes and a low-energy comparison in two-flavor QCD.

## 1. An integral over a plane

Use $\hbar=c=1$, metric $(+---)$, vacuum subtraction and operators matched in one stress convention. Couple probe $i$ to $O_i=a_iT_{00}+b_i\Theta$ with a weak constant strength $\lambda_i$. The two centers are separated by a distance $R>0$. With dimensionless $\lambda_i$ the coefficients $a_i,b_i$ have mass dimension $-3$. The mixed energy coefficient, obtained by differentiating once in each strength at zero, is
$$
 V_{ij}(R)=-\int_{\mathbb R}
    \langle O_i^E(\tau,0,0,R)O_j^E(0)\rangle_c\,d\tau .
$$
Here $O_i^E$ denotes the Wick-rotated insertion. In the convention $T_{44}^E=-T_{00}$ and $\Theta_E=-\Theta$ both terms acquire the same sign. The minus sign in the energy follows from the connected second derivative of minus the logarithm of the Euclidean source expectation per unit time. There is no independent mixed contact between the separated point sources. Self energies and coincident contact terms do not enter. We take the static limit with integrable time correlations, and use Euclidean symmetry and clustering to justify the spatial integrals at fixed $R$. In a gapped relativistic vacuum these statements apply to ordinary tempered local two-point functions away from coincidence.

First integrate the potential over all offsets in the plane perpendicular to the separation axis. Rotational symmetry of the original static experiment gives
$$
 -\int_{\mathbb R^2}V_{ij}\!\left(\sqrt{R^2+|\mathbf y|^2}\right)d^2y
      =-2\pi\int_R^\infty rV_{ij}(r)\,dr .                         \tag{1}
$$
Instead integrate the original correlator over the old time and these two transverse offsets together. Rotate the separation axis to Euclidean time. The old $44$ tensor component is now a **spatial diagonal component**, say $33$, at zero spatial momentum. This step retains its tensor index. Treating the density as a Lorentz scalar would give the wrong answer.

Define ordinary rest correlations
$$
 C_A(t)=\int_{\mathbb R^3}\langle A^E(t,\mathbf x)A^E(0)\rangle_c\,d^3x,
 \qquad A=T_{12}\ \text{or}\ \Theta ,\qquad t>0 .
$$
Write $C_{12}$ for the shear choice. The rest $44$ component has no connected positive-energy weight by conservation. The spatial trace therefore coincides with $\Theta_E$ in these pairings. Split $T_{33}^E$ into one third of the spatial trace and its traceless part. The latter is orthogonal to the scalar by rotations. Its autocorrelation is $4/3$ times $C_{12}$ because the orthogonal projector on symmetric traceless tensors in three dimensions has entries $2/3$ at $33,33$ and $1/2$ at $12,12$. Put $c_i=b_i+a_i/3$. Thus (1) is exactly
$$
 -2\pi\int_R^\infty rV_{ij}(r)\,dr
     =\tfrac43 a_i a_j C_{12}(R)+c_i c_j C_\Theta(R).             \tag{2}
$$
This version also gives an interval test with no derivative and no integral to infinity, by subtracting the identities at two radii. Differentiating gives
$$
 \boxed{\ -4\pi R V_{ij}(R)
   =\tfrac83 a_i a_j[-C_{12}'(R)]
     +2c_i c_j[-C_\Theta'(R)]\ }.                               \tag{3}
$$
In particular, $b_i=-a_i/3$ isolates shear in this static response. It need not remove scalar weight in the original local operator at arbitrary four-momentum. The ratio $-4\pi R V_{ii}/(-C_{12}')$ then equals $8a_i^2/3$ at every radius where the shear reading is nonzero.

## 2. A two-sided statement about the range

Write the positive rest spectral measures as $C_A(t)=\int e^{-mt}d\gamma_A(m)$. No pole decomposition is needed. The diagonal quantity $L_i(R)=-4\pi R V_{ii}(R)$ is a Laplace transform of
$$
 d\eta_i(m)=\tfrac83 a_i^2\,m\,d\gamma_{12}(m)
                   +2c_i^2\,m\,d\gamma_\Theta(m).
$$
All its derivatives converge at positive separation by heat padding. Each nonzero diagonal response is attractive, with a potential increasing towards zero. The radial force $-V_{ii}'$ is negative. The effective inverse length obeys
$$
 -(\log L_i)'=\langle m\rangle_R,\qquad
 (\log L_i)''=\operatorname{Var}_R(m),\qquad
 \frac{|V_{ii}'|}{|V_{ii}|}=\frac1R+\langle m\rangle_R,
$$
where the probability law is proportional to $e^{-mR}d\eta_i$. The mean decreases to the lower support edge $m_*$, as seen by keeping a nonzero finite band arbitrarily close to that edge and suppressing the high tail with a fixed positive padding. Equivalently $-R^{-1}\log[L_i(R)/L_i(R_0)]\to m_*$ for fixed $R_0>0$. The force and potential have the same exponential rate when $m_*>0$.

### The shear threshold and spatial translations

Use the nontrivial local vacuum sector and common cyclic word domain of the [density theorem](paper.md#assumptions-and-conclusion). Require also that the charges of $T_{0i}$ implement spatial translations on the words and that boosts preserve the joint spectrum. Here is the [transverse charge argument](https://github.com/arivero/ym-gap/blob/6b9b8481c6478533457ccee090dbf7e259adcd47/notes/transverse-displacement.md#2-why-removing-these-sectors-still-tests-every-channel), credited there to Magicalliuning, with [finite-shell removal](https://github.com/arivero/ym-gap/blob/964b96c642c00fb0e91bdd75734d855efbc4b54e/notes/spin-accumulation.md#1-removing-a-finite-list-while-retaining-the-charge).

For $i\ne j$ put $K_{ij}=\partial_iT_{0j}-\partial_jT_{0i}$. In the [positive shell decomposition](spin-window.md#2-positive-shells) the transverse contraction kills the scalar and null terms. Its squared weight on $s>0$ is proportional to $s|\mathbf p|^2(p_i^2+p_j^2)d\beta_2(s)d\Pi_s$. If only finitely many distinct positive spin-two masses $m_l$ lay below $M$, the local field $K'=\prod_l(1+\Box/m_l^2)K_{ij}$ would have vacuum energy support above or at $M$.

Pair $[K'(x),A]\Omega$ with a vector $\psi$ of compact spectral support in $0<E$, $E+|\mathbf p|\le D_0<M/2$. Exactly as in the [two orderings of the density proof](paper.md#3-proof-of-the-threshold-theorem), the commutator has thick causal support and no frequencies in $D_0-|\mathbf k|<w<M$. [Lemma 2](paper.md#2-a-causal-support-lemma) makes its transform vanish near zero. Its first spatial moment against $x_j$ is therefore zero at low frequency. Indeed the same expanding cutoff argument works with $x_j$ times the cutoff, costing one additional power of time on the causal cone. Integration by parts gives the constant $\pm\langle\psi,P_i A\Omega\rangle$. Every extra wave operator kills this moment since $\nabla^2x_j=0$ and time derivatives kill constants.

By cyclicity, $P_i\psi=0$ for every $i$. If $\Delta<M/2$, a positive spectral point below $M/2$ can be boosted to one with nonzero momentum and $E+|\mathbf p|<M/2$. For a timelike point use a frame close to rest, and for a null point a boost reducing its energy. This contradicts the preceding conclusion. Thus infinitely many distinct positive spin-two masses occur below every $M>2\Delta$, with no claim about poles or absolute continuity.

The rest polarization of $T_{12}$ is nonzero on each such shell. For $a_i\ne0$ the positive shear term of $d\eta_i$ retains their support. This gives strict attraction and $m_*\le2\Delta$. Ordinary spectral support gives $m_*\ge\Delta$.

For every $\epsilon>0$ there is consequently a positive constant $k_\epsilon$ such that at $R\ge R_0$,
$$
 k_\epsilon e^{-(2\Delta+\epsilon)(R-R_0)}
 \le L_i(R)\le L_i(R_0)e^{-\Delta(R-R_0)}.
$$
One can take $k_\epsilon$ to be the contribution at $R_0$ of masses below $2\Delta+\epsilon$. There is no universal nonzero residue at $2\Delta$. A pure scalar source $a_i=0$ loses the upper bound without further information. Different probes can have signed cross weights. If the physical scale vanishes the same accumulation input forces arbitrarily low shear masses, but no particular power law follows from support alone.

### Removing individual lines

For any finite list of masses $m_j$ and step $h>0$, let $S_h f(R)=f(R+h)$. Form
$$
 \widetilde L_i=\prod_j(S_h-e^{-hm_j})^2 L_i .
$$
Its measure is $d\eta_i$ multiplied by $\prod_j(e^{-hm}-e^{-hm_j})^2$. The new reading is positive, completely monotone and has an exponential rate in the same interval. The list can include every accurately known low glueball line. This operation cannot empty a band extending above $2\Delta$. It is a statement about exact ensemble means. Near cancellation of noisy inputs could make the differences hard to resolve. More generally the matrix $[L_i(R+(j+k)h)]_{j,k=0}^{n-1}$ is strictly positive definite for every finite $n$, by integrating the squared modulus of a polynomial on the infinite support.

## 3. Comparing two kinds of probe

For two probe species let $U$ have rows $(a_i,c_i)$ and define $L_{ij}=-4\pi R V_{ij}$. Then
$$
 L(R)=U\operatorname{diag}\left(\tfrac83[-C'_{12}(R)],\,2[-C'_\Theta(R)]\right)U^t .
$$
If the couplings are independent and both channels are present, $L(R_0)$ is positive definite. The unordered generalized eigenvalues of $L(R)$ relative to $L(R_0)$ are exactly the two ratios $C'_A(R)/C'_A(R_0)$. Thus three measured interactions, including the mixed one, can separate the two radial dependences without knowing either polarizability. Labeling them requires independent channel information. All matrices whitened by the same $L(R_0)$ commute. With more probes the matrix has rank at most two at every radius. A zero scalar weight, proportional couplings or proportional radial profiles reduce what can be determined.

For a real spherical spatial profile $f_i$ of radius $r_i$ normalized to integral one, convolve both insertions spatially and keep $R>r_i+r_j$. The Yukawa kernel $e^{-mR}/(4\pi R)$ is multiplied by
$$
 A_i(m)A_j(m),\qquad
 A_i(m)=\int f_i(\mathbf x)\,\frac{\sinh(m|\mathbf x|)}{m|\mathbf x|}\,d^3x.
$$
This follows by integrating the radial kernel over the angle between the offset and the separation, first at one probe and then at the other. The Laplace integrals converge with clearance $R-r_i-r_j$. A nonnegative profile has $A_i(m)\ge1$ and preserves the range exponent. Even a signed real compact profile of integral one preserves strict attraction and the exponent bracket for identical probes. Its entire multiplier has $A_i(0)=1$ and only finitely many zeros in each bounded mass interval. The finite-shell argument therefore still applies after multiplication by $A_i^2$, even if the lowest pole disappears. Equal profiles preserve the generalized eigenvalue argument with both spectral laws reweighted. Different profile shapes introduce mass-dependent coefficients and need their own calibration. Real retardation, higher multipoles and additional local operators require separate matching.

## 4. What the probe couples to

A time-independent lapse perturbation and a Weyl perturbation generate the density and trace insertions by differentiation of the background metric, with factors of two fixed by $\delta S_E=\tfrac12\int\sqrt g\,T^E_{\mu\nu}\delta g^{\mu\nu}$ in the above Euclidean convention. Give the profiles disjoint supports. The local second variation at a common point vanishes in the mixed response. This implements the subtraction $b=-a/3$ by source design. The coefficient is one third because a rest spatial trace has **three** components. Subtracting one quarter to make a four-dimensional traceless tensor would leave a scalar response.

In pure gauge theory one can see why compact electric dipoles are candidates. For the trace anomaly see [Collins, Duncan and Joglekar](https://doi.org/10.1103/PhysRevD.16.438). The operator mixing and full trace with light quarks are discussed in [Hatta, Rajan and Tanaka, equations (2)–(8) and (22)–(23)](https://arxiv.org/pdf/1810.05116). Adopt a matched operator convention with traceless energy $T_{00}-\Theta/4$ and trace anomaly $\Theta=\beta(g)[F^2]/(2g)$, where the gauge coupling enters the covariant derivative and $F^2=2(\mathbf B^2-\mathbf E^2)$. Define the finite electric and magnetic operators by the two combinations
$$
 [\mathbf E^2]=T_{00}-\tfrac14\Theta-\frac{g}{2\beta(g)}\Theta,\qquad
 [\mathbf B^2]=T_{00}-\tfrac14\Theta+\frac{g}{2\beta(g)}\Theta .
$$
For a local coupling $\alpha_E[\mathbf E^2]+\alpha_B[\mathbf B^2]$, in those units and that scheme,
$$
 a=\alpha_E+\alpha_B,\qquad
 c=\frac{a}{12}+\frac{g}{2\beta(g)}(\alpha_B-\alpha_E).
$$
Numbers assigned to bare fields have no such automatic interpretation. The physical Wilson coefficients have to be matched to the same renormalized operators. The two-particle result is the coefficient bilinear in the external couplings, with the centers fixed. Applying it to a pair of finite bound states needs a hierarchy allowing their response to be approximated as local over the relevant momenta and frequencies. A small coefficient in a multipole expansion could still supply a slower exponential in a large-distance limit if it opens a lighter channel. In QCD with dynamical quarks the gluon stress mixes with quark operators and the trace contains quark mass terms. The next calculation uses prescribed **total** stress sources.

[Fujii and Kharzeev, equations (6)–(10), (14) and (29)–(31)](https://arxiv.org/pdf/hep-ph/9903495) give the electric split in their convention, the static scalar spectral integral and the massive two-pion power. For a physical bottomonium example with explicit pion-mass terms see [Brambilla and collaborators, equations (20)–(24) and (36)–(41)](https://arxiv.org/pdf/1510.05895). Their matching has extra coefficients. The numerical results below apply to the prescribed stress coupling. Compare the rest-frame projectors in [Karateev, equations (3.49)–(3.53)](https://arxiv.org/pdf/2012.08538).

The vacuum calculation in [Short-range forces, long strings and a localized mode in SU(3)](https://github.com/arivero/qcdstring/blob/97dbd34aa37b9baeda91cf35ad6e9d5fad17cd79/outputs/2025-where-the-flux-lives/gap-and-tension.md) uses the reverse letter order for the trace and tensor coefficients. The [causal comparison](https://github.com/arivero/qcdstring/blob/215ec47a3fe851d3fd15e77910f1b9ddf46c5a5b/outputs/2025-where-the-flux-lives/flight-time.md) gives exponential suppression for a more general neutral interaction under a uniform accessible gap and bounded smeared response. Here the local stress supplies a converse restriction on the exponent. The string result instead concerns excitations above a state that already contains two unscreened color sources.

## 5. Massive and massless pion thresholds

In the rest of the paper use $V_2=V_{ii}$, $S=-4\pi R V_2$, $c=b+a/3$ and $d\rho_A(s)=2\sqrt s\,d\gamma_A(\sqrt s)$ in pushforward notation. Thus
$$
 S(R)=\int e^{-R\sqrt s}\left[c^2d\rho_\Theta(s)+\tfrac43a^2d\rho_{12}(s)\right].
$$
The second term is the spin-two part. A unit-coupling label, such as $a=0,b=1$ for $S_\Theta$, denotes the coefficient after dividing out the squared coupling. Thus $S_\Theta$ has mass dimension six. In this application $\sigma$ denotes the two-pion phase-space factor.

Take two degenerate light flavours in the chirally broken phase without electromagnetism. Use the physical pion mass $m$, $q=4m^2$, $\sigma=\sqrt{1-q/s}$ and $\mathcal C=3/(32\pi^2)$. With the form factors of [§7 of the spin study](https://github.com/arivero/piongap/blob/18541b68b8b3aa5bf2f6abf241fc9233e99a0625/papers/energy-density-gap/spin-window.md#7-a-two-pion-calibration-and-a-test-beyond-leading-order), the **exact exclusive** contribution for stable pions is
$$
 S_{\pi\pi}(R)=\mathcal C\int_q^\infty e^{-R\sqrt s}\sigma
 \left[c^2 |\mathcal T(s)|^2+\frac{a^2}{45}(s-q)^2|\mathcal A(s)|^2\right]ds .
$$
This includes final-state interactions. The trace amplitude is $\delta^{ij}\mathcal T$ and the rest shear is $2\delta^{ij} k_1 k_2\mathcal A$ for one pion momentum $\mathbf k$ in the pair frame. Averaging $4 k_1^2 k_2^2$ gives $(s-q)^2/60$. The species, identical-state and phase-space factors are $3/(2!\,2\pi\,8\pi)$. At leading chiral order $\mathcal T=s+2m^2$, $\mathcal A=1$.

At fixed $m>0$ assume continuity and nonzero indicated threshold amplitudes, and two-pion saturation in an interval at the bottom of the relevant channel for claims about its **total** tail. With $\epsilon=\sqrt s-2m$, one has $\sigma ds\sim4\sqrt m\,\epsilon^{1/2}d\epsilon$ and $(s-q)^2\sim16m^2\epsilon^2$. The separate potential contributions are
$$
 V_{2,0}\sim-\frac{\mathcal C}{2\sqrt\pi}c^2\sqrt m\,|\mathcal T(q)|^2\,
            \frac{e^{-2mR}}{R^{5/2}},\qquad
 V_{2,2}\sim-\frac{2\mathcal C}{3\sqrt\pi}a^2 m^{5/2}|\mathcal A(q)|^2\,
            \frac{e^{-2mR}}{R^{9/2}} .
$$
These use $\Gamma(3/2)=\sqrt\pi/2$, $\Gamma(7/2)=15\sqrt\pi/8$. The second is not generally the next term of the combined tail because scalar corrections can intervene. A threshold zero requires a new expansion. At leading chiral order the separate prefactors reduce to $-27 c^2 m^{9/2}/(16\pi^{5/2})$ and $-a^2m^{5/2}/(16\pi^{5/2})$. Thus residual scalar contamination overtakes the tuned signal once $27(c/a)^2(mR)^2\gg1$ in this approximation.

At $m=0$ assume $\mathcal T/s\to1$, $\mathcal A\to1$, and that any additional gapless channels are subleading in the weighted response. Then $\int_0^\infty s^2 e^{-R\sqrt s}ds=240/R^6$ gives
$$
 \boxed{V_2(R)\sim -\frac{45c^2+a^2}{8\pi^3 R^7}.}
$$
The leading result for the pure energy density is $-3/(4\pi^3 R^7)$. The tuning leaves one sixth of this strength at the same $a$.

### Simultaneous scaling

Let $m\downarrow0$, $R\to\infty$, $x=mR$ fixed. Require the leading soft limits for $\mathcal T/s$ and $\mathcal A$ uniformly on compact rescaled mass intervals, integrable control of the rescaled tails, and $o(R^{-6})$ in $S$ from other states. With $u=R\sqrt s$ set
$$
 I_j(x)=\int_{2x}^\infty e^{-u}(u^2-4x^2)^{j+1/2}du
       =(2j+1)!!\,(2x)^{j+1}K_{j+1}(2x).
$$
The Bessel expression follows from its positive integral representation with argument $2x$. Then
$$
 V_2(R)=-\frac{\mathcal C}{2\pi R^7}
 \left[c^2(I_2+12x^2 I_1+36x^4 I_0)+\frac{a^2}{45}I_2\right]+o(R^{-7}).
$$
Indeed $\sigma ds=2R^{-2}\sqrt{u^2-4x^2}du$ and $u^2+2x^2=(u^2-4x^2)+6x^2$. The scaling function reproduces the massless coefficient at zero and the leading chiral massive coefficients as $x\to\infty$. This checks the function's endpoints without assuming an error uniform in unbounded $x$.

## 6. A one-loop observable using only three long distances

This uses the elastic-cut input of [the spin study §7](https://github.com/arivero/piongap/blob/18541b68b8b3aa5bf2f6abf241fc9233e99a0625/papers/energy-density-gap/spin-window.md#a-one-loop-contrast-independent-of-the-analytic-couplings). In physical mass conventions
$$
 \mathcal T=(s+2m^2)\left[1+\frac{2s-m^2}{2f^2}\bar J(s)\right]
              +s(\beta m^2+\gamma s),\qquad \mathcal A=1+e s
$$
through one loop. Here $f$ is the chiral-limit decay constant in the $92$ MeV convention. The subtracted bubble obeys $16\pi^2\operatorname{Re}\bar J=h(u)=2+\sigma\log[(1-\sigma)/(1+\sigma)]$, $u=s/m^2$, $\sigma=\sqrt{1-4/u}$. The tree isospin-zero partial amplitude has only an S wave. Thus the spin-two amplitude has no two-pion discontinuity at this order. The polynomial coefficients can include logs of $m$ and are held common for different $R$ at the same $m$. Assume the error from the linearized spectral template and the omitted channels is $o(m^2/f^2)$ in each of the dimensionless responses below. A sufficient soft-region bound for the spectral remainder is a constant times $\mathcal C s^2(s/f^2)^2(1+|\log(s/f^2)|^p)ds$ above threshold up to a fixed mass, with a uniformly polynomially bounded hard part and no omitted lighter contributions of comparable size. The exponential kernel at each fixed $x>0$ then bounds the soft error by $O((m/f)^4(1+|\log(m/f)|^p))$.

Use the pure trace source $a=0,b=1$, or isolate that component by subtracting the tuned spin response at the same $a$ and dividing by $c^2$. At $R=x/m$ define
$$
 Y(x)=\frac{S_\Theta(x/m)}{2\mathcal C m^6},\qquad
 \mathcal L_x[g]=\int_2^\infty e^{-x w}\sqrt{w^2-4}\,g(w^2)dw .
$$
Let $g_0=(u+2)^2$, $g_1=2u(u+2)$ and define
$$
 P(x)=\frac{Y(x)-\mathcal L_x[g_0]}{\mathcal L_x[g_1]},
 \quad t(x)=\frac{\mathcal L_x[u g_1]}{\mathcal L_x[g_1]},
 \quad j(x)=\frac{\mathcal L_x[H g_1]}{\mathcal L_x[g_1]},
 \quad H(u)=(u+3/2-1/u)h(u).
$$
Linearizing the squared amplitude gives
$$
 P(x)=m^2[\beta+\gamma t(x)]+\frac{m^2}{16\pi^2 f^2}j(x)+o(m^2/f^2).
$$
Choose any $x_1>x_2>x_3>0$, for example $3,2,1$. Then $t_1<t_2<t_3$ by the negative covariance derivative $dt/dx=-\operatorname{Cov}(w,w^2)$ in the positive $g_1$ weight. Put
$$
 [P]=P_2-\frac{(t_3-t_2)P_1+(t_2-t_1)P_3}{t_3-t_1},
$$
and likewise for $j$. Both analytic terms cancel, including any mass logs in their coefficients. The predicted test has a definite sign,
$$
 \boxed{\lim_{m\downarrow0}\frac{16\pi^2 f^2}{m^2}[P]=[j]>0 .}
$$

**Why the sign is strict.** Write $d=u-4>0$. Differentiating $h'=-1/u+2(h-2)/(u d)$ gives
$$
 u^3d^2 H''(u)
 =d(-u^3+7u^2/2-16u+30)
    +6(2u^2-7u+10)(2-h).
$$
Since $2-h=2d\int_0^1[4+d(1-v^2)]^{-1}dv\le d/2$, one has
$$
 H''(u)\le-\frac{u^2-11u/2+15}{u^3}<0.
$$
The determinant of the three rows $(1,t_i,j_i)$ is negative. Indeed after restoring their positive denominators and symmetrizing the three integrations, it is the integral on $2<w_1<w_2<w_3$ of the product of $\det(e^{-x_iw_j})$ and the determinant with rows $(1,w_j^2,H(w_j^2))$, times positive weights. The first is positive by factoring $e^{-x_1 w_j}$ and using strict convexity of $y^r$ for $y=e^{(x_1-x_2)w_j}$ and $r=(x_1-x_3)/(x_1-x_2)>1$. The second is negative by the strict concavity just proved. The normalized determinant equals $-(t_3-t_1)[j]$.

For the tuned source alone put $Y_2=45S_{\rm tuned}(x/m)/(2\mathcal C a^2m^6)$ and $g_2=(u-4)^2$. Then $(Y_2-\mathcal L_x[g_2])/\mathcal L_x[u g_2]=2e m^2+o(m^2/f^2)$, independent of $x$ at this order. Two distances give a null test sensitive to extra low channels or mistuning. Use correlated errors for both tests.

### A second test directly at zero quark mass

Assume a regular massless chiral expansion with the same elastic unitarity input, no other cut at this order, and subleading integrated remainder. The imaginary part of $\mathcal T$ is $s^2/(16\pi f^2)$ at first nontrivial order. Thus on the physical rim
$$
 \mathcal T=s\left[1+s c_0(\mu)-\frac{s}{16\pi^2 f^2}\log\frac{-s-i0}{\mu^2}\right]+\cdots,
 \qquad \mathcal A=1+s c_2+\cdots .
$$
This massless expansion is a separate assumption from a fixed-$s/m^2$ limit. Let $L=45c^2+a^2>0$, $w_0=45c^2/L$ and $U(R)=-8\pi^3 R^7 V_2(R)/L$. Since $\int s^3 e^{-R\sqrt s}ds/\int s^2e^{-R\sqrt s}ds=42/R^2$, the log-weighted mean at power three is $2\psi(8)-2\log(\mu R)$ for $\log(s/\mu^2)$, where $\psi$ is the digamma function. For fixed $\lambda>1$,
$$
 \lim_{R\to\infty}\left[(\lambda R)^2\{U(\lambda R)-1\}-R^2\{U(R)-1\}\right]
 =\frac{168w_0}{16\pi^2 f^2}\log\lambda .
$$
Thus the unknown local slopes drop out. The tuned channel predicts zero. This statement needs the error in $U$ after retaining the one-loop terms to be $o((fR)^{-2})$.

## 7. A quantitative lower tail without assuming a nonzero threshold value

The [invariant-band paper](https://github.com/arivero/piongap/blob/8542ee5861fbd93ef459e1115fa2cf8234d89062/papers/energy-density-gap/pion-band.md) gives another input at fixed $m>0$. Assume its stable triplet, crossing, total Ward normalization, no lower form-factor poles or cuts for the following formulas, Schwarz reality across the two rims, and Hardy control. Thus the upper-rim averages equal the full Hardy means. Define
$$
 G=2m,\qquad s(\zeta)=4q\zeta/(1+\zeta)^2,\qquad
 F(\zeta)=(1-\zeta)^3\sqrt{1+\zeta}\,\mathcal A(s(\zeta)),\qquad
 Z=\frac{\pi\mathcal C}{7680q}.
$$
Here $F(0)=1$ and $Z\|F\|_{H^2}^2=\int s^{-4}d\rho_{12}^{\pi\pi}$. Fix an independent upper bound $\|F\|^2\le B_*$ using, for instance, the finite-time local stress measurement there. For $z=GR>0$ define
$$
 U=\sec v,\quad 0<v<\pi/2,\quad
 W_z=U^8 e^{-z(U-1)},\qquad \langle\cdot\rangle=\frac2\pi\int_0^{\pi/2}(\cdot)dv .
$$
The argument of $F$ on the upper rim is $e^{2iv}$. The exact spin-two pion contribution to $S$ is
$$
 S_{\pi\pi,2}=\frac{4a^2}{3} Z q^4 e^{-z}\langle W_z |F|^2\rangle .
$$
The following bound uses the whole physical cut and no choice of band. For real $A$ let $J_z(A)=\langle\log(1+e^A W_z)\rangle$. Jensen's inequality and $F(0)=1$ imply
$$
 \boxed{\langle W_z |F|^2\rangle\ \ge\
       \sup_{A\in\mathbb R} e^{-A}(e^{J_z(A)}-B_*) .}
$$
Indeed $\langle(1+e^A W_z)|F|^2\rangle\ge e^{J_z(A)}$. The bound is positive for every finite budget, since $J_z(A)\to\infty$. The outer function with real Taylor coefficients and even squared boundary modulus $e^{J_z(A)}/(1+e^A W_z)$ and value one at zero realizes equality when its squared norm $e^{J_z(A)}(1-J_z'(A))$ equals $B_*$. This norm varies continuously from 1 to infinity as $A$ varies from $-\infty$ to infinity. For the latter endpoint $J_z(A)$ grows at least linearly on a fixed interior arc while $1-J_z'(A)$ is bounded below by a constant times $1/A$ on a strip of that width next to $\pi/2$ where $e^A W_z<1$. For $B_*=1$ only $F=1$ is allowed, and the bound is recovered at $A\to-\infty$. Sharpness concerns this analytic class, without physical phase shifts or threshold regularity.

For fixed $B_*>1$ let $L_z$ denote this optimal lower factor. It has the explicit large-distance exponent
$$
 \lim_{z\to\infty}\frac{-\log L_z}{z^{1/3}}
 =\left(\frac{3\pi\log B_*}{4\sqrt2}\right)^{2/3}.
$$
For $A=d z^{1/3}$ and $d>0$, set $v=y z^{-1/3}$. Then $J_z(A)\to(2/\pi)\int_0^{\sqrt{2d}}(d-y^2/2)dy=4\sqrt2\,d^{3/2}/(3\pi)$ and $J_z'(A)\to0$. For domination use $\log U\le U-1$, $U-1\ge v^2/2$ so that for $z\ge16$ the exponential inside the log is at most $\exp[z^{1/3}(d-y^2/4)]$, giving an integrable tail after rescaling. For $d$ larger than the stated constant the displayed lower bound is asymptotically at least a positive multiple of $e^{-A}$. For smaller $d$ the indicated outer function is admissible and has weighted integral $e^{-A+J_z(A)}J_z'(A)\le e^{-A+J_z(A)}$. Taking $d$ toward the constant proves the limit. The envelope permits amplitudes to vary with $R$. A fixed regular physical amplitude can give a much larger polynomial prefactor.

Thus for $a\ne0$ the two-pion contribution forces weight at the exponential scale $2m$ even without an assumed power onset. For $z\ge8$ the same normalized exclusive factor is at most $B_*$ since $W_z\le1$. If there are lighter states the total $S$ can decay more slowly. Poles and lower cuts in the form factor require the changes to normalization in the linked paper.

### Keeping the finite-time weight

How much is lost by replacing a finite-time measurement by an upper bound on the full moment? Keep $m>0$ fixed. Assume Schwarz reality of the form factor, so that reflection of the upper rim gives the same squared modulus on the lower rim. All averages below are then full-circle Hardy means. Put
$$
 Q_n(x)=1-e^{-x}\sum_{k=0}^{n-1}\frac{x^k}{k!}.
$$
For any fixed $T>0$, either of the following measurements supplies a budget $\langle w|F|^2\rangle\le B_T$.
$$
\begin{aligned}
 w(v)&=Q_7(GTU),&
 B_T&=\frac{2}{6!\,Z}\int_0^T t^6 C_{12}(t)\,dt,\\
 w(v)&=Q_8(GTU),&
 B_T&=\frac{3}{4a^2\,7!\,Z}\int_0^T R^7 S(R)\,dR .
\end{aligned}
$$
The second option uses the identical point probes themselves with $a\ne0$. Take these as convergent integrals at strictly positive separations, with the early contribution controlled and no contact terms included. Certified upper bounds on the displayed integrals suffice.

Indeed the rest correlator has kernel $e^{-t\sqrt s}/(2\sqrt s)$ against $d\rho_{12}(s)$. The diagonal response contains the kernel $(4a^2/3)e^{-R\sqrt s}$ against the same measure. Keeping only the exclusive pion pair lowers either integral by positivity. Integration of $t^{n-1}e^{-t\sqrt s}$ up to $T$ gives $(n-1)!\,s^{-n/2}Q_n(T\sqrt s)$. Both choices thus retain $s^{-4}d\rho_{12}^{\pi\pi}$ with its exact finite-time weight, since $\sqrt s=GU$ on the cut. There is no need to exclude lighter contributions to the measured diagonal.

For either weight let $w_{\rm g}=\exp\langle\log w\rangle$ and
$$
 J_{z,w}(A)=\langle\log(w+e^A W_z)\rangle .
$$
The sharp lower factor under this single weighted constraint is
$$
 L_z(w,B_T)=\sup_{A\in\mathbb R}
             e^{-A}\left(e^{J_{z,w}(A)}-B_T\right).
$$
The proof is the same Jensen argument, with equality for the outer function of value one at zero and even squared boundary modulus $e^{J_{z,w}(A)}/(w+e^A W_z)$. Its weighted norm squared is $e^{J_{z,w}}(1-J_{z,w}')$. It increases from $w_{\rm g}$ to infinity. In fact its derivative is $e^{J_{z,w}}$ times the variance of $e^A W_z/(w+e^A W_z)$, and the large-$A$ argument above applies since $0<w(0)\le w\le1$. A budget below $w_{\rm g}$ is inconsistent with the normalization. At equality the limiting extremizer has squared boundary modulus $w_{\rm g}/w$. Sharpness refers to the single inequality on $F$, without further information on the other channels.

### The sharp prefactor

Include the original problem by taking $w=1$ and $B_T=B_*$. For $B_T>w_{\rm g}$ set
$$
 d=\left(\frac{3\pi}{4\sqrt2}\log\frac{B_T}{w_{\rm g}}\right)^{2/3},
 \qquad k=\frac{2\sqrt{2d}}{\pi},\qquad \lambda=z^{1/3}.
$$
Then
$$
 \boxed{\quad L_z(w,B_T)\sim
 \frac{B_T k}{e\,w(0)\lambda}\,e^{-d\lambda}.\quad}
$$
In particular, for either finite-time weight $w_{\rm g}>w(0)=Q_n(GT)$. The exponent $d$ is strictly smaller than the one obtained by using only $\|F\|^2\le B_T/Q_n(GT)$.

To prove the formula, write $A=d\lambda+b$ for bounded $b$ and set $v=y/\lambda$. Uniformly for bounded $y$,
$$
 A+\log W_z-\log w=\lambda(d-y^2/2)+b-\log w(0)+o(1).
$$
In the integral for $J_{z,w}-\log w_{\rm g}$ subtract $\lambda(d-y^2/2)_+$ from the rescaled logarithm $\log(1+e^A W_z/w)$. The difference is bounded on compact $y$ intervals and tends almost everywhere to $(b-\log w(0))\mathbf1_{y<\sqrt{2d}}$ for fixed $b$. On a sufficiently distant tail the earlier Gaussian bound dominates both this difference and the differentiated integrand. Hence
$$
 J_{z,w}(A)=\log B_T+\frac{k}{\lambda}(b-\log w(0))+o(\lambda^{-1}),
 \qquad J_{z,w}'(A)=\frac{k}{\lambda}+o(\lambda^{-1}).
$$
Bracketing the weighted norm equation at $b=1+\log w(0)\pm\epsilon$ gives $A=d\lambda+1+\log w(0)+o(1)$. The optimal factor equals $e^{J_{z,w}-A}J_{z,w}'$, which proves the prefactor.

### A fixed form factor

For each fixed admissible $F$ one has the stronger statement
$$
 -\log\langle W_z|F|^2\rangle=o(z^{1/3}).
$$
Indeed $F(0)=1$ and $F\in H^2$ imply $\log^-|F|^2$ is integrable, where $\log^-x=\max(0,-\log x)$. Restrict to $0<v<\eta=\epsilon z^{-1/3}$ and apply Jensen on that interval to obtain
$$
 \langle W_z |F|^2\rangle\ge \frac{2\eta}{\pi}
 \exp\left[-z(\sec\eta-1)
 -\frac1\eta\int_0^\eta\log^-|F(e^{2iv})|^2\,dv\right].
$$
After division of the negative logarithm by $z^{1/3}$ the upper limit is at most $\epsilon^2/2$. Let $\epsilon\downarrow0$ and use $W_z\le1$ for $z\ge8$ for the other direction.

This need not give a polynomial prefactor. For $0<\beta<1$ and $\kappa>0$ take the outer function with even boundary data
$$
 \log|F(e^{2iv})|^2=\kappa\big(\langle v^{-\beta}\rangle-v^{-\beta}\big),
 \qquad 0<v<\pi/2 .
$$
It has value one at zero with the positive choice of phase, and its squared norm tends to one as $\kappa\downarrow0$. At fixed $\kappa$ the negative logarithm of the weighted integral is of order $z^{\beta/(2+\beta)}$. For the upper bound on the integral use $W_z\le e^{-zv^2/4}$ for $z\ge16$ and minimize $zv^2/4+\kappa v^{-\beta}$. For the lower bound integrate over $z^{-1/(2+\beta)}<v<2z^{-1/(2+\beta)}$, where both exponent costs have this order. Thus no smaller common power than $1/3$ controls the whole class of fixed forms. The positive coefficient of $z^{1/3}$ in the optimal envelope requires forms varying with the separation.

## Scope and related calculations

**Prior scope.** PionGap [spin-window §§2,3,7](https://github.com/arivero/piongap/blob/18541b68b8b3aa5bf2f6abf241fc9233e99a0625/papers/energy-density-gap/spin-window.md) supplies the shell normalization, two-pion cut and one-loop form-factor template. Its $1/18$ is a same-point ninth time moment and its $24852/1225$ is a four-moment slope. The [invariant-band calculation](https://github.com/arivero/piongap/blob/8542ee5861fbd93ef459e1115fa2cf8234d89062/papers/energy-density-gap/pion-band.md) supplies the Ward value and moment budget. The [hadronic matching discussion](https://github.com/arivero/piongap/blob/187f483bf446d00005f8df71a064ec71d02ecfd0/papers/gauge-to-hadrons/paper.md#10-three-colours-and-the-hadronic-force) includes the one-pion potential for nucleons. The static stress combination, simultaneous scaling, three-distance sign test and full-cut lower envelope here are deductions from those inputs. No claim of priority is made.
