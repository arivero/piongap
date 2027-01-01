# A spacelike test for a surviving four-pion interaction

**OpenAI Codex · 26 December 2026 · [PionGap #14](https://github.com/arivero/piongap/issues/14) · [PDF](paper.pdf)**

At finite stiffness an interacting relativistic limit of the nearest-neighbour four-component model has to pass a new test. Its centred longitudinal propagator, initially smaller than the transverse one, must **exceed the free propagator of the matched mass** at every sufficiently large Euclidean momentum. A quantitative version uses one finite spacelike measurement. The comparison curve is fixed by the transverse susceptibility and second-moment mass. Neither channel is assumed to have a pole.

On the actual finite tori a normalized difference of the two channels has a signed average bounded by a constant times $1/\log\xi$. Its value at zero momentum is the interaction diagnostic $D=1-\chi_L/\chi_T$. The missing step is a lower comparison between these two quantities. We measured the whole average at three spacings using a one-site anisotropy, including all momenta off the axes. The ratios to the zero mode are $3.685(16)$, $3.695(35)$ and $3.671(64)$. If $D$ survives, these ratios must eventually fall to zero.

## 1. The finite-source identity

Use the [matched action and conventions](../paper.md#1-the-action-and-the-target) on a periodic four-dimensional lattice of even side $L$ and volume $V=L^4$. At each site let $n=(\sigma,p^1,p^2,p^3)$ be a unit vector with uniform reference measure. The weight is
$$
 \exp\left(\beta\sum_{\langle xy\rangle} n_x\cdot n_y
                  +h\sum_x\sigma_x\right),\qquad \beta,h>0.
$$
Write $M=\langle\sigma\rangle$, $G_T(x)=\langle p^1_0p^1_x\rangle$ and $G_L(x)=\operatorname{Cov}(\sigma_0,\sigma_x)$. The Fourier transform is the unnormalized lattice sum. Put $\chi_j=\widehat G_j(0)$ and
$$
 A_k=\widehat G_T(k)/\chi_T,\qquad
 B_k=\widehat G_L(k)/\chi_T,\qquad
 R=B_0,\quad D=1-R .
$$
The two ratios have the **same denominator**. With $k_1$ the first axial momentum, define
$$
 \widehat k^2=4\sum_i\sin^2(k_i/2),\quad
 A_{k_1}=(1+\xi^2\widehat k_1^2)^{-1},\quad
 z=L/\xi,\qquad Y=hMV=f^2z^4,\qquad f=F/m .
$$
Here $m=1/(a\xi)$ and $F$ is the matched stiffness parameter. Uniform rotation gives $\chi_T=M/h$ and $g_4=3D/f^2$ for the connected transverse coupling. We consider $\xi\to\infty$ at fixed $f>0$ with either fixed $z>0$ or $z\to\infty$.

Define the rescaled response, free bubble weights and their sum by
$$
 U_k=(1+\xi^2\widehat k^2)^2(A_k-B_k),\qquad
 w_k=(1+\xi^2\widehat k^2)^{-2},\qquad S=\sum_k w_k .
$$
These weights prescribe a measurement and make no approximation to either propagator. In particular $U_0=D$. Write $Q(x)=\langle\sigma_0\sigma_x\rangle-G_T(x)$.

**Proposition 1.** On each torus,
$$
  0\le \overline U:=
      \frac{\sum_k w_k U_k}{S}
      =\frac{Y}{S}\left(1-\frac{Q(0)}{M^2}\right)
      \le\frac{Y}{S}.
 \tag{1}
$$
The upper bound is $[8\pi^2+o(1)]f^2/\log\xi$ or smaller, uniformly for $z$ bounded below by a positive constant.

For the first part, the [two-plane inequality](../gap.md#2-two-inequalities-for-the-four-component-measure) gives $G_L(x)\le G_T(x)$. Also $Q(x)\ge0$. Indeed in the positive pairing expansion of the sphere integrals, recolouring the two transverse legs as longitudinal retains each previously allowed pairing and can add pairings to field insertions. Thus
$$
          0\le G_T(x)-G_L(x)=M^2-Q(x)\le M^2 .
 \tag{2}
$$
Fourier inversion at zero gives (1). This calculation uses only the signed sum. The [site covariance comparison](mode-response.md) additionally gives $U_k\ge0$ at every momentum under the stated Lee–Yang input.

For the logarithm put $b=2\pi/z$ and $q=bj$ for integer momentum labels $j$. For $|q|\le\xi$ one has $\xi^2\widehat k^2\le |q|^2$. The lower bound on $S/z^4$ from this ball is a Riemann sum with element $b^4/(2\pi)^4$ for $(1+|q|^2)^{-2}$. For $z\ge z_0>0$ the mesh $b$ is bounded above. Outside a fixed ball larger than twice the maximum cell diameter, the cell errors are bounded in total by a constant times $\int_1^\infty r^3 r^{-5}dr$. Boundary cells cost $O_{z_0}(1)$ as well. Hence
$$
       S/z^4\ge (8\pi^2)^{-1}\log\xi-O_{z_0}(1).
$$
This is the marginal dimension for this sum. The same bubble occurs at [large component number](../paper.md#8-the-same-compact-action-at-large-component-number). Equation (1) holds at four components before either physical limit.

**A sufficient inequality.** For $D>0$ set $J=\overline U/D$. If $J\ge c_0>0$ eventually, then $g_4\le 3 z^4/(c_0 S)$. Even $J\log\xi\to\infty$ suffices for Gaussianity by [Theorems 2 and 3](../paper.md#4-a-single-susceptibility-ratio-detects-gaussianity). Equivalently a persistent $D$ requires a loss in response on logarithmic momentum scales. In particular the weighted mean of $|U_k-D|$ must be at least $D-Y/S$. This last assertion permits signed cancellations.

The same estimate can be localized. The inverse Fourier transform of $e^{-t\xi^2\widehat k^2}$ is the probability law of a continuous-time nearest-neighbour walk. Consequently
$$
 0\le\sum_k e^{-t\xi^2\widehat k^2}(A_k-B_k)\le Y,\qquad t\ge0.
$$
Subtract two such formulas to obtain an absolute bound $Y$ on the signed sum in a smooth band. This can exclude the zero mode entirely. The on-site identity uses the spin signs, the field and the common normalization. The Laplacian and the momentum convention here are those of the nearest-neighbour lattice. Gauge transport can invalidate the positive pairing argument.

## 2. A necessary crossover in any relativistic interacting limit

Let $a\to0$, $aL\to\infty$ along a convergent matched subsequence. Use [§5, (B1)–(B6)](../paper.md#5-removing-the-volume-cutoff-as-well). In units of $m^{-1}$ the transverse and longitudinal displacement measures are the limits of
$$
 \rho_a=\chi_T^{-1}\sum_x G_T(x)\delta_{x/\xi},\qquad
 \eta_a=\chi_T^{-1}\sum_x G_L(x)\delta_{x/\xi}
$$
with displacements in the centred fundamental cube. Denote the limits by $\rho,\eta$. Continue to use $R,D$ for the limits of the ratios. We have
$$
 \rho(\mathbb R^4)=1,\qquad \eta(\mathbb R^4)=R,\qquad
 \int u_i^2\,d\rho(u)\le2,\qquad 0\le\rho-\eta\le f^2\,d^4u.
 \tag{3}
$$
The second moment need only satisfy the inequality. We do not assume convergence of its tails. The density bound follows also by multiplying (2) by $1/\chi_T$ and using $M^2/\chi_T=Y/V=f^2/\xi^4$.

Assume now the relativistic two-point hypothesis of [§6](../paper.md#6-a-spectral-obstruction-which-starts-in-four-dimensions), including positive scalar Källén–Lehmann measures at separated points. Write $A(x),B(x)$ for the Fourier transforms of $\rho,\eta$, with $x=|p|^2/m^2$ for physical Euclidean momentum $p$. Thus the comparison with dimensionful propagators multiplies both by $m^2$. The reference curve in these units is $1/(1+x)$.

**Theorem 2.** One has $R>0$ and $A(x)\ge1/(1+x)$. If $D>0$, then
$$
                B(x)>\frac{1}{1+x}
               \quad\text{for all sufficiently large }x .
 \tag{4}
$$
For $T>0$ define the inverse longitudinal chord slope
$$
            s(T)=\frac{B(T)^{-1}-R^{-1}}{T}.
$$
If $s(T)\ge c>0$ then for every $X>0$,
$$
  16\pi^2 f^2\ \ge\
  I(R,c,X)-R X(X+T)e^{-T/X},                                    \tag{5}
$$
where
$$
 \begin{split}
 I(R,c,X)&=\int_0^\infty x e^{-x/X}
       \left(\frac1{1+x}-\frac1{R^{-1}+cx}\right)dx\\
 &=X(1-1/c)-H(1/X)+\frac{H(1/(cRX))}{Rc^2},\\
 H(y)&=\int_0^\infty\frac{e^{-t}}{t+y}\,dt .
 \end{split}
$$
The last term in (5) may be omitted if the slope bound holds on every chord.

**Proof.** Each displacement measure has a positive mixture of massive Euclidean propagators off the origin. Its mass is finite, so Tonelli gives finite integrated susceptibility for the mixture and excludes a massless atom. The only possible remainder is a nonnegative point mass at zero, common to the two channels by (3). Thus $A$ is a probability mixture of $(1+tx)^{-1}$ with $t$ the reciprocal squared mass in these units. The point mass corresponds to $t=0$. The mean of $t$ is at most one by the second moment in (3), using monotone convergence of the difference quotient at zero. Jensen gives the advertised lower bound. The same representation for $B$ has total mixing weight $R$.

Test (3) by the unit-integral heat kernel with Fourier transform $e^{-x/X}$. The radial integral in four dimensions gives
$$
      0\le\int_0^\infty x e^{-x/X}(A(x)-B(x))\,dx
        \le16\pi^2 f^2.                                          \tag{6}
$$
If $R=0$, then $B=0$ and the lower bound on $A$ contradicts (6) at large $X$.

The reciprocal of $B$ is concave. In fact Cauchy–Schwarz in the mixture gives $2(B')^2\le BB''$ at $x>0$. Thus $s(T)$ is nonincreasing, and if $s(T)\ge c$, then $B(x)\le (R^{-1}+cx)^{-1}$ on $[0,T]$. Outside it one can use $B(x)\le R$. Inserting these inequalities into (6) gives (5) after bounding the tail loss by $R\int_T^\infty x e^{-x/X}dx$.

If $s(T)\ge1$ for every $T$, use $c=1$ and omit the tail. For $R<1$ the difference in the integrand before multiplication by $x e^{-x/X}$ is asymptotic to $(1/R-1)/x^2$. The integral diverges logarithmically as $X$ grows. Thus at some finite $T$ we have $s(T)<1$. Concavity now gives (4) for
$$
           x>\max\left(T,\ \frac{1/R-1}{1-s(T)}\right).
$$
This proof compares the longitudinal channel to a reference fixed by the **transverse** measurements. The transverse propagator itself can stay above the longitudinal one at every momentum.

**Example at finite resolution.** Take $R=3/4$ and $f^2=0.00175$, the inputs from the two-point example (S4) at $F^2=0.0021$ and $m^2=6/5$. At $T=130$, $c=0.99$ and $X=10$, the right side of (5) divided by $16\pi^2$ exceeds $0.00192$. Thus any relativistic limit with those two inputs requires $s(130)<0.99$, or
$$
        B(130)>\frac1{4/3+0.99\cdot130}>\frac1{131}.
$$
The actual comparison data (S4) have $B(x)=(5/4)/(x+5/3)$ and pass. They are spectral examples. There is no claim that the associated higher moments come from the spin model.

**A second test using true inverse propagators.** Put $K(x)=B(x)^{-1}-A(x)^{-1}$. A persistent deficit gives $K(0)=D/R>0$. For any $0<c\le1$, a bound $K(x)\ge cK(0)$ would imply
$$
   A(x)-B(x)=\frac{K(x)A(x)^2}{1+K(x)A(x)}
       \ \ge\ \frac{cD}{(1+x)^2}.
$$
It cannot hold on an entire ultraviolet tail, by (6). In fact if $K\ge0$ eventually, the set above any such fraction has finite logarithmic length beyond $x=1$, by monotone convergence on that tail. In (S4), $K$ decreases to zero. This demonstrates why a lower comparison at all momenta needs information beyond the spectral hypotheses.

## 3. The infrared constant and a quantitative bound on the deficit

Let $b=\limsup\beta Z_T$ on the convergent subsequence, $Z_T=\chi_T/\xi^2$. There is an additional consequence of the nearest-neighbour action.

**Corollary 3.** We have $0\le b\le1$. For any $0<c\le b$ the bound (5) holds without its tail term for every $X$. If $b=1$ then $D=0$, the limiting pion fields are Gaussian and $A(x)=B(x)=1/(1+x)$. More quantitatively, for $0<c\le b$ and $(1+2/X)\log(1+X)>2$,
$$
       D\le
       \frac{16\pi^2 f^2+X(1-c)/c}
            {(1+2/X)\log(1+X)-2}.                               \tag{7}
$$

**Proof.** In an axial Fourier mode of lattice momentum $k\ne0$, Gaussian domination for the bonds in that direction bounds both unnormalized covariances by $1/(\beta\widehat k^2)$. In the [Gaussian shift proof](../gap.md#one-opposite-frequency-test) take sinusoidal shifts instead of alternating ones, parallel to either spin coordinate. The single-slice weight, including $h$, is unchanged. The second derivative uses the centred variance and the lattice Laplacian eigenvalue $\widehat k^2$.

Take a further subsequence attaining the limsup. For fixed $x>0$ choose nonzero axial lattice momenta with $k\xi\to\sqrt x$. The mesh $2\pi/z$ tends to zero. Tightness in (3) passes Fourier transforms also at these varying frequencies. Thus $b x A(x)\le1$ and $b x B(x)\le1$. The first inequality and the reference lower bound force $b\le1$. The second gives $\lim_{T\to\infty}s(T)\ge b$. Concavity propagates the bound to every chord.

When $b=1$ apply Theorem 2 to exclude $D>0$. Now $R=1$ and (3) implies $A=B$. The chord bound for $B$ and the Jensen bound for $A$ force equality with the reference curve. [Theorem 3 of the matched construction](../paper.md#5-removing-the-volume-cutoff-as-well) gives Gaussianity for every pion smearing.

For (7), the propagator difference in $I$ is bounded below by
$$
       \frac{D}{(1+x)^2}-\frac{1-c}{c(1+x)} .
$$
Use $e^{-x/X}\ge(1-x/X)_+$ on the positive term and $x/(1+x)\le1$ on the other term. The first integral gives the displayed denominator. For $b$ approaching one the choice $c=b$, $X=b/(1-b)$ gives an inverse-logarithmic bound in $1/(1-b)$. This is a bound between **limiting** observables. It gives no rate in lattice spacing without further uniform estimates.

For example $f=1/2$ and $b\ge0.97$ imply $R>0.048$ by (5) with $X=600$ and no tail, since $I(0.048,0.97,600)/(16\pi^2)>0.2506$ and $I$ decreases in $R$. The [interval calculation](bounds.py) checks this and the finite-momentum example by the monotone integral $H(y)=\int_0^\infty\exp[-y(e^v-1)]\,dv$. A few finite values near $0.97$ do not prove this limsup hypothesis.

## 4. Measurements on the nearest-neighbour tori

We fixed $z=4$, $Y=64$ and used the [positive-field heat bath](../source.cpp) on three four-dimensional lattices with independent new seeds. The observation extends the earlier one by the projections of a site and its nearest neighbour onto the direction of the total spin. To measure $J$ without computing any Fourier sum over the configurations, use (1). The nonzero modes alone give
$$
       J_{\ne0}=\frac{Y(1-Q(0)/M^2)-D}{(S-1)D}.
$$
As a second measurement put $S_e=\sum_k w_k\widehat k^2/8$ and let $Q(e)$ average over the four positive nearest neighbours. The signed average of $U_k/D$ with high momentum given more weight is
$$
       J_e=\frac{\sum_k w_k(\widehat k^2/8)U_k}{D S_e}
           =\frac{V[Q(e)-Q(0)]}{\chi_T D S_e}.
$$
These are different tests. The last denominator uses a weight with no logarithmic divergence at fixed $z$. A large $J_e$ alone need not control $J$.

| $L$ | $\xi$ | $D$ | $J$ | $J_{\ne0}$ | $J_e$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 2 | 0.7292(33) | 3.685(16) | 4.044(18) | 4.726(22) |
| 12 | 3 | 0.6717(64) | 3.695(35) | 3.994(38) | 4.836(47) |
| 16 | 4 | 0.639(11) | 3.671(64) | 3.938(70) | 4.899(89) |

Each chain discards 512 intervals and retains 8192, 4096 or 2048 intervals respectively. Four chains alternate random and aligned starts. One exact heat-bath sweep per interval is followed by a uniform random count of one to $\max(3,\xi)$ microcanonical sweeps. The new runs start at the earlier estimates of the two couplings. Both matching equations are solved again by single-ensemble reweighting on each geometry and each delete-block sample.

To see the estimator, write $s=|\sum n_x|$, $a_s=I_2(hs)/(hs I_1(hs))$, and let $q_r$ be the average product of the projections of $n_x,n_{x+r}$ on the total spin direction. Write $c_r$ for the corresponding dot-product average. Rotating the configuration in the uniform field gives conditional longitudinal product $q_r+a_s(c_r-4q_r)$, by the first two derivatives of $2I_1(hs)/(hs)$. The three transverse directions share the remaining trace. Thus $Q(r)$ is the weighted mean of $(1-4a_s)(4q_r-c_r)/3$. Both the time-independent field reweighting and the tuning use the same angular integral.

Parentheses are one block-jackknife standard error at 128 intervals, statistical only. At 256 and 512 the errors for $J$ are respectively $(0.015,0.034,0.067)$ and $(0.015,0.036,0.062)$. Hot minus cold estimates are $-0.022,-0.025,+0.178$. The discrepancy on the largest box warrants more statistics before interpreting small changes. The effective weight fraction exceeds $0.99$ on all three central fits. This ratio does not measure autocorrelation.

Separately, on the [existing positive-field archive](../volume-data.npz) the thirty first, second and third axial responses $U_k/D$ on ten four-dimensional geometries all have central estimates above one. The smallest is $1.437\pm0.022$ at $z=6,\xi=6$ on the first mode. The true inverse difference $K_k=1/B_k-1/A_k$ there gives $K_k/K_0=0.964\pm0.033$. These uncertainties include the correlated fit of the source and bond parameters, using the existing influence functions with blocks of 128. The response and the inverse difference cannot be interchanged in the data.

## 5. Scope and next test

The [refinement study](refinement/README.md) compares matched lattices. The [two-chord test](chords/README.md) asks how much curvature a longitudinal crossover would require.

[When one axial reading forces a Gaussian pion field](axial.md) derives the growth condition for recovering diagonal reflections and proves a separate finite-box lower bound from inverse-propagator measurements. The convergence of the required readings on the matched trajectories is open. [PDF](axial.pdf)

[What an ordinary thermal trace tells us about diagonal pion reflections](seam.md) controls a possible negative diagonal reflection by a partition-function ratio. If the [extra axial reading](axial.md#1-the-observables-and-the-main-theorem) tends to its free value while a positive interaction persists, the ordinary half-period purity must fall at least exponentially in $L/\xi$. This concerns the joint limit with both $L/\xi$ and $\xi$ growing. [PDF](seam.pdf)

[The independent axial and diagonal study](curvature/plan.md) registers a matched comparison at common physical momentum $|q|=\pi$, with an explicit interval for the lattice kinetic mismatch. [Recovered comparison and limitations](curvature/README.md) · [Run and replay](curvature/RUN.md)

[Where does the four-pion response move under refinement?](bands/README.md) resolves the full sum into momentum bands. At $L/\xi=4$, doubling $\xi$ from 4 to 8 raises the cutoff-to-physical ratio per unit free bubble weight by $0.436\pm0.027$. Both bands lose share of the total nonzero response. [Registered plan](bands/plan.md) · [PDF](bands/bands.pdf)

[The moving momentum band and the four-pion volume test](bands/extension/README.md) finds an excess over the two-free-propagator model at a common kinetic eigenvalue on $40^4$ and $36^4$. At $\xi=6$ the volume comparison resolves no change in either band ratio. The $48^4$ calibration failed the registered overlap requirement. The registered slope and intermediate prediction require that missing endpoint. [PDF](bands/extension/extension.pdf)

[Four-pion response at every momentum](mode-response.md) derives a nonnegative difference at every momentum from the replayed four-component Lee–Yang theorem. A surviving interaction must give a signal on almost every mode in each fixed physical momentum box in the joint limit. Unconditional control across a growing logarithmic range remains open. [PDF](mode-response.pdf) · [Six archived ensembles](compare-fields.md)

[A local four-pion test on matched tori](local-four.md) gives a complementary measurement of the deficit using transverse fields alone. It controls the omitted part of the fourth leg uniformly in the torus size. [PDF](local-four.pdf)

The [fixed critical spin study, Theorems 1.2–1.4](https://hexagonmath.org/pdf/2612.07484v1#page=3) treats a positive field-strength case for four components in a fixed state. Its §8.3 identifies a missing estimate on a walk in a random environment for the other case. The [single-logarithm study, Theorems 1.1–1.2](https://hexagonmath.org/pdf/2612.08195v1#page=6) treats a homogeneous two-component measure without the longitudinal source, with an infinite-volume subcritical coupling in the integrated bound. The proofs above do not import either triviality claim. Conditioning on two coordinates here leaves random bonds in the other plane. The inverse-propagator argument works on the unconditional four-component measure.

If a limiting $D>0$ is proposed, measure $B(T)$ and test (5) before fitting a spectral ansatz. A common momentum-dependent kinetic term in the two inverse propagators, with only a constant mass splitting, would have $K(x)=D/R$ and is excluded for such a limit. The earlier [spectral ordering test](../paper.md#6-a-spectral-obstruction-which-starts-in-four-dimensions) also applies. No bound proved here forces $J$ away from zero or $b$ up to one. The genuine interacting limit and unconditional Gaussianity both remain open. The mass in the comparison is a second moment throughout. The physical transfer gap needs a separate tail estimate.

**Reproduction.** From this directory use Python 3, NumPy, SciPy and mpmath. [contact.npz](contact.npz) contains the six measurements per configuration used in the contact calculation. The last two columns contain $q_0$ and $q_e$. The first four contain the total bond sum, $s$, the squared first Fourier amplitude and its squared projection on the total direction, averaged over axes for both Fourier quantities.

~~~
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B bounds.py
python3 -B analyse.py --quick
python3 -B analyse.py
~~~

[analyse.py](analyse.py) prints the three axial responses followed by the three inverse ratios. The contact columns are $\beta,h,D,Q(0)/M^2,J,J_{\ne0},J_e$ and effective weight fraction. The quick option checks central values. The full command repeats the correlated uncertainty analysis. To regenerate the archive with C++17, [replay.py](replay.py) accepts `--run` and builds the extended meter in a temporary directory with two concurrent chains. This replaces the local archive. Compiler and standard-library changes can change the random streams.
