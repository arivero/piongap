# How much pion stress must lie below a proposed gluonic scale?

Can a measured scalar stress correlator accommodate a residual spectrum above an independently specified mass $G$? Five spacelike values of the vacuum polarization give a test free of contact terms. Six give a sharp bound on the fraction of a weighted integral above $G$. For the inverse moments $M_n=\int s^{-n}d\rho(s)$ of the trace spectrum, a pure Yang–Mills gap of at least $G$ implies $M_4/M_5\ge G^2$. In two-flavour QCD with soft pion dominance the two-pion cut predicts $M_4/M_5\sim(306/35)m_\pi^2$ and an upper bound proportional to $(m_\pi/G)^4$ on the fraction of $M_6$ above $G$. Applying the pure-gauge scale to residual QCD channels requires a separate hypothesis.

## The two physical hypotheses

Use the centred trace $\Theta$ of the total conserved stress tensor, in one Lorentz-invariant vacuum. In pure Yang–Mills, assume a lower bound G on the vacuum mass gap. The scalar invariant spectrum then has $s\ge G^2$, even if the lightest particle is invisible to the trace. In QCD with light dynamical quarks the measure is different. Fix the scale correspondence independently, for example by specifying the matching observable in both theories and the dimensionless ratio used to assign G. Write $d\rho=d\rho_K+d\rho_R$ for a decomposition into **positive** spectral measures. Test the extra hypothesis

$$
 H_G:\qquad \operatorname{supp}\rho_R\subset [G^2,\infty).
$$

Here K consists of independently specified channels, or the projection onto a specified closed Poincaré-invariant pion space, and R is the orthogonal complement. One may subtract an exclusive two-pion channel using its exact amplitude including final-state interactions. Any additional open channels below G, including four pions when allowed, must be included in K for this hypothesis to hold if they carry weight. Interfering amplitudes within one final state cannot be subtracted as separate probabilities. A truncation of chiral perturbation theory supplies no positive exact remainder by itself. A projection onto a finite trial family gives a lower bound on coverage by the full space. Failure of that family alone leaves the full space undecided.

## Contact-free spacelike test

Write $x=Q^2\ge0$ and use the Fourier convention with scalar dispersion kernel $1/(s+x)$, so $d\rho$ has mass dimension six and $\Pi(x)$ dimension four. This convention places $(2\pi)^{-3}$ in the shell measure, unlike [glue-trace-matching.md](glue-trace-matching.md) if that factor is absorbed into the spectral measure. A common normalization cancels in all fractions. Take connected correlators, reflection positivity, and a three-subtraction dispersion relation. In detail the local ambiguity is a polynomial of degree at most two in x, and $\int(1+s/s_*)^{-4}d\rho<\infty$ for fixed $s_*>0$. For a positive reference point b subtract the first three Taylor terms of the kernel at b inside the integral. The remainder is $-(x-b)^3/[(s+b)^3(s+x)]$. Zero nodes require the corresponding infrared integrability. Positive distinct nodes avoid this condition.

At $0<x_0<\cdots<x_4$, define for any list I of $n\ge4$ distinct nodes

$$
 D_I=(-1)^{n-1}\sum_{i\in I}\frac{\Pi(x_i)}
                 {\prod_{j\in I,\ j\ne i}(x_i-x_j)}
     =\int\frac{d\rho(s)}{\prod_{i\in I}(s+x_i)} .
$$

Indeed the divided difference kills the polynomial and each subtraction. Partial fractions give the product kernel with the displayed sign. Thus $[D_I]={\rm mass}^{6-2n}$. The same operations apply after subtracting known channels with consistent normalization. Denote $A=D_{0123}$ and $B=D_{1234}$. For $A_R>0$ the ratio $B_R/A_R$ averages $(s+x_0)/(s+x_4)$ with the positive four-node weight of $A_R$. Hence

$$
  \frac{G^2+x_0}{G^2+x_4}\le \frac{B_R}{A_R}\le 1
  \qquad(H_G).
$$

If $A_R=0$ the positive residual vanishes. For an explicit observable set $g=G^2$, $c=(g+x_0)/(g+x_4)$ and $W_5(s)=1/\prod_{i=0}^4(s+x_i)$. Then

$$
 L_g=\frac{c A-B}{1-c}=\int (g-s)W_5(s)\,d\rho(s).
$$

Consequently $H_G$ predicts $L_{g,K}\ge L_g$. Even with no assignment of channels, if the full support starts no lower than $a<g$, the sub-G contribution to $A$ is at least $[cA-B]_+/[c-(a+x_0)/(a+x_4)]$, since the negative part of the contrast only lowers it. One may always take $a=0$. Applied to a positive residual with a measured deficit this bounds the missing low weight. The contrast is sharp for measures on $a,g$. At $x_i=(i+1)g$ for $i=0,\ldots,4$, the minimum shifted ratio under $H_G$ is $1/3$. A passing finite set of inequalities cannot prove support.

## Six values and the upper tail

Use $x_0,\ldots,x_5$, $I=\{0,\ldots,5\}$, $W_6=1/\prod_{i\in I}(s+x_i)$ and $S_k=\int s^k W_6\,d\rho$ for $k=0,1,2$. Direct multiplication gives

$$
 S_0=D_I,\quad S_1=D_{I\setminus\{i\}}-x_iS_0,\quad
 S_2=D_{I\setminus\{i,j\}}-(x_i+x_j)S_1-x_ix_j S_0\quad (i\ne j).
$$

The dimensions are $-6,-4,-2$ in mass units. Normalize by $S_0>0$ and put $\mu=S_1/S_0$, $v=S_2/S_0-\mu^2$. For $g>\mu$,

$$
 \frac{\int_{s\ge g}W_6\,d\rho}{S_0}
 \le U=\frac{v}{v+(g-\mu)^2},\qquad
 H_G\Longrightarrow\frac{\int W_6\,d\rho_K}{S_0}\ge 1-U .
$$

For $z<g$, use $1_{s\ge g}\le(s-z)^2/(g-z)^2$ and minimize the expectation at $z=\mu-v/(g-\mu)$. Equality is possible on $z,g$ when $z$ is admissible. For known support $s\ge a$ and $z<a$, the sharper bound is $(\mu-a)/(g-a)$ by the first moment. It is the supremum for fixed two moments, approached by measures on $a,g,L$ with $L\to\infty$. These sharpness claims concern positive measures with the stated moments alone. The extra ultraviolet asymptotic or scattering data of a theory are separate restrictions.

## Independent light-quark prediction

Take the infinite-volume continuum limit at each positive pion mass m, two degenerate light flavours with electromagnetism off, a chirally broken phase and the usual minimally metric-coupled leading chiral action [Eq. (7)](papers/gauge-to-hadrons/teaching/paper.md). Assume the pion triplet supplies the only soft degrees of freedom in the trace and the chiral expansion controls the inverse moments as specified below. In flat space the quadratic trace is $-(\partial\pi)^2+2m^2\pi^2$ in signature $(+---)$. The two Wick contractions give

$$
 \langle\pi^a(p)\pi^b(k)|\Theta|0\rangle
 =\delta^{ab}F(s),\qquad F_{\rm LO}=2p\cdot k+4m^2=s+2m^2.
$$

This is the total trace. A separated gluonic term requires an additional renormalized operator dictionary. With standard relativistic normalization the two-particle phase space $\sqrt{1-4m^2/s}/(8\pi)$, $1/2!$, $1/(2\pi)$ and the three species yield

$$
 d\rho_{\pi\pi}(s)=C\sqrt{1-4m^2/s}\,|F(s)|^2\,ds,\qquad
 C=\frac{3}{32\pi^2},\quad s\ge4m^2.
$$

Thus with $K=\pi\pi+$ other specified channels, the five-point prediction is the directly testable lower bound
$$
 C\int_{4m^2}^{g}(g-s)W_5(s)\sqrt{1-4m^2/s}\,|F(s)|^2 ds
 \ge [L_g-L_{g,\mathrm{other}}]_+
$$
when $g>4m^2$. Here $L_{g,\mathrm{other}}$ uses their full signed contrast. Using only their sub-G part gives a weaker valid bound. Compare to an independent form-factor determination with its errors. No extrapolation of the low-order form factor to G is required.

For coalescing nodes at zero let $M_n=\int s^{-n}d\rho$, $n=4,5,6$. Alternatively $M_n=2\int_0^\infty t^{2n-2}C_0(t)dt/(2n-2)!$ with $C_0(t)=\int d\rho\,e^{-\sqrt{s}t}/(2\sqrt{s})$ the connected trace correlator projected to zero spatial momentum. Spatially integrating the total energy density would destroy that signal. Keep $m>0$ while coalescing, or use $x_i=o(m^2)$ with uniform moment control.

Put $u=s/m^2$ and assume $F(m^2u)/m^2\to u+2$ uniformly on each finite interval $[4,U]$, including threshold. For each n assume the other channels contribute $o(m^{6-2n})$ to $M_n$ and require

$$
 \lim_{U\to\infty}\limsup_{m\to0}
 \int_U^\infty u^{-n}\sqrt{1-4/u}\,
 \left|F(m^2u)/m^2\right|^2\,du=0 .
$$

On $[4,U]$ the phase-space weight is bounded, so uniform convergence of the rescaled form factor permits integration even at the threshold. The tail condition then permits $U\to\infty$ without extending tree-level theory to hard masses. A uniformly bounded hard part of $M_4$ above a fixed positive matching threshold is harmless. Substituting $y=4m^2/s$ gives

$$
 \frac{M_n}{C m^{6-2n}}\longrightarrow
 4^{3-n}\int_0^1 y^{n-4}(1-y)^{1/2}(1+y/2)^2dy
 =\begin{cases}17/70&n=4,\\1/36&n=5,\\59/13860&n=6.\end{cases}
$$

Expanding the square gives three beta integrals $B(n-3,3/2)+B(n-2,3/2)+B(n-1,3/2)/4$ times the same power of four. It follows that

$$
 \frac{M_4}{m^2 M_5}\to\frac{306}{35},\qquad
 \frac{\mu}{m^2}\to\frac{385}{59},\qquad
 \frac{v}{m^4}\to\frac{50369}{3481}.
$$

In pure Yang–Mills $M_4/M_5$ averages s with $s^{-5}d\rho$ and is at least $G^2$. In light QCD at fixed G the six-point bound on the **fraction of the inverse-sixth moment** above G is $U=(50369/3481+o(1))(m/G)^4$. This is an upper bound, whose leading coefficient need not be saturated. Under $H_G$, the specified channels must carry at least $1-U$. Neither the scalar bound nor the chiral asymptotic proves a full QCD gap or an isolated glueball. The chiral asymptotic is a prediction conditional on soft pion dominance, independent of $H_G$.

### A stronger bound with separate information on high masses

Write $M_n^{\ge g}=\int_{s\ge g}s^{-n}\,d\rho$. If an independent bound gives $G^2M_4^{\ge g}\le B_G$ with $B_G$ dimensionless and uniform as $m\to0$ at fixed $G$, then

$$
 M_6^{\ge g}\le G^{-4}M_4^{\ge g}\le B_G G^{-6},\qquad
 \frac{M_6^{\ge g}}{M_6}\le
 \left(\frac{13860 B_G}{59 C}+o(1)\right)\left(\frac{m}{G}\right)^6 .
$$

The first inequality is pointwise on $s\ge G^2$. The fraction uses the same chiral normalization of $M_6$ as above. The three full moments alone allowed a fourth-power bound. The sixth power uses the extra uniform bound on the high part of $M_4$. Finiteness of that moment at each positive pion mass does not give a uniform $B_G$.

## What to measure next

Choose G independently. Measure the five-node contrast on the same dynamical ensembles as the subtracted channels, with the total stress normalization and correlated errors. Reject $H_G$ if a conservative lower limit for $L_g$ exceeds an upper limit for the subtracted low channels. Then evaluate the sixth point or use time moments as a second check. Changing the assumed scale after inspecting the contrast removes its status as a prediction.

Divided differences cancel large signed contributions. At equal node spacing h their coefficients grow as $h^{1-n}$. For the linear contrast $cA_R-B_R=w^\top Y$, combine measurements and subtractions in one vector Y and use $w^\top\operatorname{Cov}(Y)w$ including shared data. Keep the node spacing resolved. Propagate form-factor, scale, continuum and volume uncertainties together, using joint resampling or simultaneous bounds for nonlinear outputs. If the denominator is consistent with zero, report the linear contrast and withhold the ratio. Treat a significantly negative residual norm or variance as an inconsistency of the subtraction or data model.

## Relation to the earlier work

At PionGap revision [187f483](https://github.com/arivero/piongap/tree/187f483bf446d00005f8df71a064ec71d02ecfd0), [the pure-gauge trace calculation](glue-trace-matching.md) Eqs. (2)–(4) constrains the infrared inverse second moment and ultraviolet bins. [Issue 15](https://github.com/arivero/piongap/issues/15#issuecomment-8112061734) and [the pair calculation](papers/energy-density-gap/pion-pair.md) address the energy-density pair span above twice the single-source edge. [The shear calculation](papers/energy-density-gap/pion-shear.md) §2 gives an angular mixed stress test. The five- and six-point scalar weight bounds and the chiral constants above are separate deductions. They leave the interacting energy-density estimate open.

[Yang–Mills issue 1](https://github.com/arivero/ym-gap/issues/1) asks what glueball observations can establish about a lower bound. Here a violation in the pure theory rules out a proposed G, while a passing scalar test can miss lighter states. The [low-energy extension in issue 13](https://github.com/arivero/ym-gap/issues/13) also includes electromagnetism. The present chiral limit assumes it is off. Massless channels require a fresh infrared check before using any zero-momentum moments.
