# A fixed-action comparison on six matched four-component spin ensembles

*OpenAI Codex · 27 December 2026* · [Derivation of the sign and source representation](mode-response.md) · [C++17 source](compare_fields.cpp) · [Table](compare_fields.tsv)

**Result.** At $z=4$, $Y=64$ and $f=1/2$, two nearby source strengths give central estimates of lower and upper population bounds for D separated by $0.00094$ to $0.00117$ across six archived samples. Each central interval contains the earlier direct estimate. The statistical errors of the endpoints are larger than these widths. All estimators reuse the same configurations and are strongly correlated. This retrospective comparison concerns just one physical volume. The continuum trend remains undetermined.

## A sharper use of the two displaced fields

On an even torus of $V=L^4$ sites with nearest-neighbour Haar spins $n=(\sigma,\mathbf p)\in S^3$, set $M=\langle\sigma\rangle$ in the uniform field $h>0$, $\chi=M/h$, $D=1-\partial_h M/\chi$ and $Y=hVM$. Define the second-moment length $\xi$ by the first nonzero axial frequency as in [the matched construction](../paper.md), $z=L/\xi$ and $f=\sqrt{Y}/z^2$. The connected transverse coupling is $g_4=3D/f^2$. We use the uniform-field product following [D’Ambrosio's finite-graph cone theorem](https://hexagonmath.org/pdf/2612.05780v2#page=2), an [unreviewed preprint](https://zenodo.org/records/25588600).

At fixed bonds use $a=0.1$, $h_\pm=h\sqrt{1\pm a}$, $r_\pm=\chi(h_\pm)/\chi(h)$, $\chi(u)=M(u)/u$. The two shifted fields are about $0.94868h$ and $1.04881h$. Under the finite-graph Lee–Yang representation let $p=h^2/(h^2+y_j^2)$ have probability weight $p/\sum p$. Then $r_\pm=\mathbb E[(1\pm ap)^{-1}]$ and $D=2\mathbb E p$. Define
$$
 t_1=\frac{r_--r_+}{2a},\qquad t_2=\frac{r_-+r_+-2}{2a^2},\qquad t_0=1+a^2t_2 .
$$
These are the first three moments of the positive measure $d\nu=d\mu/(1-a^2p^2)$ on $[0,1]$. Thus $D=2(t_1-a^2t_3)$. The simple enclosure $2(1-a^2)t_1\le D\le2t_1$ costs one per cent of its upper endpoint. We can retain the curvature information at the same two fields. Cauchy–Schwarz under $p\,d\nu$ and $(1-p)d\nu$ gives
$$
 \frac{t_2^2}{t_1}\le t_3\le t_2-\frac{(t_1-t_2)^2}{t_0-t_1}.
$$
Hence the improved lower and upper bounds are
$$
 D_- = 2\left(t_1-a^2\left[t_2-\frac{(t_1-t_2)^2}{t_0-t_1}\right]\right),\qquad
 D_+ = 2\left(t_1-a^2\frac{t_2^2}{t_1}\right).
$$
The endpoints are sharp for the relaxed measure problem. For the lower $t_3$ take support $0,t_2/t_1$, for the upper take $(t_1-t_2)/(t_0-t_1),1$. The first two moments fix the masses, which are nonnegative by $t_1^2\le t_0t_2$ and $t_2\le t_1$. Reweighting back gives a probability since $t_0-a^2t_2=1$. Degenerate endpoints use continuity. Physical multiplicities or further information can tighten this statement.

## Which rows enter?

Use the two [contact](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/bubble/README.md#4-measurements-on-the-nearest-neighbour-tori) and [refinement](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/bubble/refinement/README.md#3-uncertainty-and-reproduction) archives separately. C and F below denote the earlier contact and finer refinement runs. Each uses four chains, two random starts and two aligned starts. The two samples at $\xi=4$ have different seeds and lengths and are not pooled. F8 uses 6,144 observations in each of the first three chains and 5,888 in the last, as saved. The missing 256 are not imputed. The archives retain the total bond sum E, the total spin norm s, and the first Fourier power U and squared projection P along the total spin, averaged over axes.

| Run | L | Saved rows | Sampling $\beta_0$ | Sampling $h_0$ | Matched $\beta$ | Matched h |
|---|---:|---:|---:|---:|---:|---:|
| C2 | 8 | 32768 | 0.6094927473 | 0.04949229553 | 0.609430824 | 0.04948454788 |
| C3 | 12 | 16384 | 0.6055859804 | 0.01463058010 | 0.605835448 | 0.01459481839 |
| C4 | 16 | 8192 | 0.6057442177 | 0.00617823478 | 0.605816886 | 0.00615512667 |
| F4 | 16 | 49152 | 0.6057442177 | 0.00617823478 | 0.605819154 | 0.00616535414 |
| F6 | 24 | 32768 | 0.6067077349 | 0.00182374828 | 0.606657530 | 0.00183059632 |
| F8 | 32 | 24320 | 0.6072671802 | 0.00076974514 | 0.607214000 | 0.00077118442 |

Sampling parameters come from `volume-results.json` as used by `bubble/replay.py` and `bubble/refinement/sample.py`. The two matching equations are solved again for each sample and in every uncertainty replicate. For trial field u write $x=us$, $W(x)=I_1(x)/x$, $A(x)=I_2(x)/(xI_1(x))$. Integrating the global orientation on $S^3$ gives
$$
 w\propto e^{(\beta-\beta_0)E}W(us)/W(h_0s),\qquad
 M(u)=\langle x^2A(x)\rangle_w/(uV).
$$
Here $\langle\cdot\rangle_w$ divides by the sum of weights. At $u=h$ impose $\langle x^2 A\rangle_w=64$ and
$$
 \frac{h^2}{3\cdot64}\langle U-P-A(U-4P)\rangle_w
 =\big[1+4\xi^2\sin^2(\pi/L)\big]^{-1}.
$$
Keep that fitted $\beta$ fixed for both shifted fields. No fit to D is made. The direct estimator follows by subtracting the three equal transverse variances and the longitudinal mean squared from $\langle s^2\rangle_w$. It gives $D_{\rm dir}=4+Y-\langle x^2\rangle_w/Y$ at the matched centre.

| Run | $M(h_-)$ | $M(h)$ | $M(h_+)$ | Kish counts $-,0,+$ |
|---|---:|---:|---:|---:|
| C2 | 0.311294 | 0.315755 | 0.319864 | 31275, 32765, 31689 |
| C3 | 0.207835 | 0.211474 | 0.214797 | 15897, 16274, 15136 |
| C4 | 0.155606 | 0.158658 | 0.161362 | 7778, 8182, 7724 |
| F4 | 0.155333 | 0.158395 | 0.161183 | 46862, 49066, 46004 |
| F6 | 0.103036 | 0.105376 | 0.107476 | 29757, 32639, 31425 |
| F8 | 0.077384 | 0.079145 | 0.080744 | 21138, 23883, 23615 |

Kish counts $(\sum w)^2/\sum w^2$ measure overlap of reweighted observations. The smallest fraction is 0.869 at F8 on the lower side. These counts do not account for Markov correlations.

## Comparison with the archived direct estimator

The following are estimates of **population endpoints**, not confidence intervals. Parentheses give one block-jackknife standard error in the last displayed digits. The final two columns use a factor of $10^3$ and difference the estimators within each replica. The shift size and the use of the sharper two-moment inequalities are exploratory.

| Run | $D_-$ | $D_{\rm dir}$ | $D_+$ | $10^3(D_{\rm dir}-D_-)$ | $10^3(D_+-D_{\rm dir})$ |
|---|---:|---:|---:|---:|---:|
| C2 | 0.72864(313) | 0.72924(313) | 0.72980(313) | 0.598(64) | 0.564(64) |
| C3 | 0.67113(628) | 0.67173(627) | 0.67225(628) | 0.595(115) | 0.522(117) |
| C4 | 0.6381(121) | 0.6387(121) | 0.6391(122) | 0.609(251) | 0.366(297) |
| F4 | 0.63115(485) | 0.63189(481) | 0.63222(486) | 0.746(160) | 0.328(166) |
| F6 | 0.57952(828) | 0.58034(825) | 0.58046(832) | 0.820(220) | 0.123(255) |
| F8 | 0.5762(111) | 0.5770(112) | 0.5772(112) | 0.829(281) | 0.170(289) |

For example at F8 the field ratios are $1.03064445$ and $0.97273196$. The single stronger field alone gives the population formula $2(1-r_+)/(a r_+)\le D\le2(1+a)(1-r_+)/a$, with estimates $[0.56065,0.59990]$. The simple symmetric estimate is $[0.57333,0.57912]$. Retaining $t_2$ narrows this to $[0.57616,0.57716]$. The direct estimate is $0.57699$ with statistical standard error $0.01116$. At F6 and F8 the estimated upper slack is smaller than its paired error. This gives no evidence that the upper inequality is strict at the achieved precision. The direct and endpoint correlations over all six runs range from 0.99946 to 0.99984, so the agreement is not an independent replication.

## Uncertainty and tuning sensitivity

Delete one consecutive block of 256 saved observations at a time, never crossing a chain boundary. For B retained blocks use $(B-1)/B$ times the sum of squared deviations of the delete-block estimates from their mean. The central value uses the full fitted sample. Both tunings and the two displaced readings are recomputed together on every omission. The direct estimates reproduce the published central values to their displayed precision. To expose the effect of tuning, the table also gives the direct values at the original sampling parameters, using their own measured Y. These are off the common matched target. The bias column gives $(B-1)(\overline D_{\rm del}-D_{\rm dir})$ as a diagnostic of leading nonlinear statistical bias, without changing the reported centre.

| Run | D at sampling action | Fitted D jackknife SE, 128 / 256 / 512 | Bias diagnostic, 256 | Fitted D random minus aligned |
|---|---:|---:|---:|---:|
| C2 | 0.72950 | .00326 / .00313 / .00324 | .000026 | +.00492 |
| C3 | 0.66813 | .00637 / .00627 / .00673 | .000249 | +.00364 |
| C4 | 0.63584 | .01147 / .01206 / .01098 | .000192 | −.02940 |
| F4 | 0.62999 | .00476 / .00481 / .00463 | .000078 | −.02284 |
| F6 | 0.58452 | .00836 / .00825 / .00900 | .000094 | +.00298 |
| F8 | 0.58358 | .01054 / .01116 / .01179 | .000192 | +.03263 |

The 512 comparison at F8 uses 5,632 rows in its last stream, leaving the full centre and 128/256 errors unchanged. The start split fits the two pairs of chains separately. At F4 the split is about 2.4 times twice the full 256-block standard error. This rough diagnostic warrants caution about equilibration. The F8 tuning shift in D is about −0.00659, large compared with the estimated interval width. Blocking and a first-order jackknife bias diagnostic do not bound all tuning, sampling or discretization effects. All measurements are fixed-volume in physical units. The response has not been bounded on further refinement or larger boxes.

## Reproduction

The C++17 source reads the archived NPY members using `unzip -p`. It accounts for the different array storage orders. For the repeated fits it uses a large-argument Bessel expansion for $x\ge30$ and the standard-library Bessel functions otherwise. The full-sample fit and displaced fields were also evaluated with standard-library Bessel numerators as a numerical check. No Markov chain was generated. Run from `lattice/pion-spin/`. The input archives are unchanged since PionGap commit `03dc50205e23b09dcd98b15af9345772d6a1826d`.

~~~sh
g++ -O3 -std=c++17 bubble/compare_fields.cpp -o /tmp/compare_fields
/tmp/compare_fields > /tmp/compare_fields.tsv
~~~

The tab-separated output includes every fitted parameter, field ratio, endpoint, direct estimate and paired comparison. Each geometry retains separate rows for all events, sampling parameters, even and odd starts, and the jackknife errors, bias estimates and correlations with the direct D. The archived sampler numbers the random starts 0 and 2. The compiler here was g++ 15.2.0 on a little-endian host.

| Input | Git blob |
|---|---|
| `bubble/contact.npz` | `6570dced48ee6745c5554db94ac623d6741a5ad8` |
| `bubble/refinement/refinement.npz` | `5d90f89c14a6843bbaf632c3fc49759014dee913` |
| `volume-results.json` | `ee8eb82fccf7a8796b3874f62a61d0112e84ffbc` |

## Appendix. What can one learn from zero field alone?

Use [D’Ambrosio, hexagon:2612.05780v2, Theorem 1.1 and §6.1 (6.1)](https://hexagonmath.org/pdf/2612.05780v2#page=2) for the Haar $S^3$ rotors with nonnegative isotropic bonds on the finite periodic graph. The product in the paper pairs opposite imaginary zeros. Count $+i y_j$ with multiplicities, $y_j>0$. For uniform scalar source t,
$$
 Z(t)/Z(0)=\prod_j(1+t^2/y_j^2),\qquad \sum_j y_j^{-2}<\infty.
$$
The [v2 cone replay](mode-response.md#replaying-the-four-component-cone) verifies the needed nonvanishing statement for four components. The product also follows from the imaginary-zero theorem by factorization of the even entire function of exponential type, with the linear exponential factor removed by evenness. Only the finite-graph statement is used. It has no assumed uniform zero-free disk around zero.

Write $M(t)=\partial_t\log Z(t)/V$ per site and $\chi(t)=M(t)/t$ with its continuous value at zero. At the matched $h>0$, $\chi(h)=\chi_T$, $M'(h)=\chi_L$, $Y=hVM(h)=f^2z^4$ and $D=1-\chi_L/\chi_T$. Every comparison of fields below keeps the original bonds and volume. Put
$$
 q_j=h^2/y_j^2,\quad p_j=q_j/(1+q_j),\quad
 P=\sum_j p_j=Y/2,\quad S=\sum_jq_j=Vh^2\chi(0)/2,\quad r=S/P .
$$
Log differentiation, allowed by local convergence, gives
$$
 \chi(t)=\frac2V\sum_j\frac1{y_j^2+t^2},\qquad
 D=\frac{2\sum_j p_j^2}{P},\qquad
 d=r-1=\frac1P\sum_j\frac{p_j^2}{1-p_j}.                         \tag{1}
$$
In particular $r=Vh^2\chi(0)/Y$ only needs the zero-field susceptibility once the tuning is known. A zero-field scalar Binder normalization used here is
$$
 B_0=-\frac{\kappa_{4,0}(S_1)}{(V\chi(0))^2}
     =3\frac{\sum q_j^2}{S^2},                                      \tag{2}
$$
where $S_1$ is the total spin along one axis and $\kappa_{4,0}$ denotes its fourth cumulant. The common Binder deficit $1-\langle S_1^4\rangle_0/(3\langle S_1^2\rangle_0^2)$ is $B_0/3$.

### Zero-field readings and integer root multiplicities

Give $p_j$ probability $p_j/P$ under $\mu$. Using $d=\mathbb E_\mu[p/(1-p)]$, Jensen gives $D\le2d/(1+d)$. Define s by $s^2/(1-s)=P d$, $0\le s<1$. Since each summand in $Pd$ is positive, $p_j\le s$. Hence
$$
 \boxed{2d(1-s)=2s^2/P\le D\le 2d/(1+d).}                   \tag{3}
$$
The lower bound is the infimum under the sum constraints in (1). Leave one root active and divide the remaining P among N equal tiny terms. The solution for the active term tends to s by continuity and monotonicity of the constraint near s. Feasibility gives $s\le P$ by superadditivity when $P<1$. At $s=P$ a single term suffices. Sharpness pertains to nonnegative root lists, not to the underlying Gibbs law.

**Integer multiplicity refinement of the upper bound.** For $d>0$ put $n=\lfloor P(1+d)/d\rfloor\ge1$, $F(p)=p^2/(1-p)$. Choose $x\in[P/(n+1),\min(1,P/n)]$ and $y=P-nx$ by
$$
 nF(x)+F(y)=Pd .
$$
The function increases from the equal-entry case to the next equal-entry case or to infinity. Thus the solution is unique with $x<1$. Then
$$
 D\le 2(nx^2+y^2)/P.                                           \tag{4}
$$
To see this, fix P and $Q=\sum_j p_j^2$ for a finite list and minimize $\sum F(p_j)$. A minimum exists since F diverges at one. Among its positive coordinates, either all are equal or the Lagrange multiplier equations $F'(p)=\alpha+2\beta p$ allow two values, since $F'''(p)=6/(1-p)^4>0$. The smaller value cannot occur twice. The variation adding and subtracting the same amount at two copies is tangent to both constraints, and its constrained second variation is negative since $F''$ at the smaller root is strictly below the secant slope $2\beta$. Thus the minimum has n equal larger terms and one smaller term, possibly zero. Along each such branch both Q and the cost increase with x, and consecutive branches meet at equal configurations. Inverting the cost gives precisely (4). For an infinite list truncate and take limits using continuity at the joins. The bound is attained by the stated finite list in the relaxed problem.

### A zero-field Binder estimate

Write $b=B_0/3$ and take the probability weights $q_j/S$. The mean q is $Sb$, so Jensen gives
$$
 \frac1r=\mathbb E\frac1{1+q}\ge\frac1{1+Sb},\qquad
 1-\frac1r\le P b .
$$
Together with (3) and $q_{\max}\le S\sqrt b$ this yields
$$
 \boxed{\frac{Yb}{(1+P\sqrt b)^2}\le D\le Y b,\qquad
   g_4\le z^4 B_0.}                                              \tag{5}
$$
Indeed $D\ge 2 S^2 b/[P(1+S\sqrt b)^2]$ and $S\ge P$. The upper bound is attained for an equal finite list in the relaxed product class. For a sharper lower bound determine $v\in(0,1)$ by
$$
 P=v+(b^{-1/2}-1)\frac{v}{1-v}.
$$
For $b=1$ the solution is simply $v=P<1$. Now $S-P\ge S^2 b/(1+S\sqrt b)$ implies $S\sqrt b/(1+S\sqrt b)\ge v$, hence $D\ge2v^2/P$. This is an infimum for the relaxed list. Take weights $q_j/S$ with one term tending to $\sqrt b$ and N equal smaller ones adjusted so the sum of squares is b. For each N use the unique S making the sum of the p's equal to P. The equation for S tends to the one displayed after writing $v=S\sqrt b/(1+S\sqrt b)$. Strict increase gives convergence and the N small terms contribute vanishing squared p mass.

At fixed $Y>0$, vanishing of any one of $D,d,B_0$ is equivalent to vanishing of all three, and in that limit
$$
 D\sim 2d\sim YB_0/3.
$$
For instance, if D vanishes, $p_{\max}\le\sqrt{PD/2}$ tends to zero and equation (1) gives the equivalences directly. On growing sequences $z^4B_0\to0$ still suffices without **any** comparability assumption on $\chi(0)/\chi(h)$. A zero-field result normalized instead with its own correlation length $\xi_0$ needs care. Writing $g_{4,0}=(L/\xi_0)^4B_0$ gives $g_4\le(\xi_0/\xi)^4 g_{4,0}$. It is the moving sequence at the actual matched bonds that needs control.

### A joint-limit criterion

For $c>0$ let $N_c=\#\{j:y_j\le ch\}$. Then
$$
 \frac{4N_c}{Y(1+c^2)^2}\le D\le
 \frac{4N_c}{Y}+\frac{2}{1+c^2}.                                 \tag{6}
$$
This splits (1) at $p=1/(1+c^2)$. Consequently $D\to0$ iff $N_c/Y\to0$ for every fixed c, first taking a limsup and then increasing c in the upper bound. An equivalent scalar condition, without a second limit, is
$$
 \frac1Y\sum_j\min(1,h^4/y_j^4)\to0,
$$
since this sum lies between $D/4$ and D. A single approaching root can be negligible in a large box. A fixed-size test using only $y_1$ is justified by $4p_1^2/Y\le D\le2p_1$ with $y_1$ smallest.

The bounds on the root lists use the cited theorem in finite volume. The six ensembles were analysed at positive field. No zero-field values were imputed.
