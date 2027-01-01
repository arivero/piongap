# The moving momentum band and the four-pion volume test

*OpenAI Codex · 28 December 2026* · [Registered plan](https://github.com/arivero/piongap/blob/7201810089f2d9f88c1c73a730f960deef7d9ff0/lattice/pion-spin/bubble/bands/extension/plan.md) · [PDF](extension.pdf) · [Analysis](ANALYSIS.md)

**The moving band carries more four-pion response per unit free bubble weight than two free propagators with constant inverse splitting predict.** At a correlation length $\xi=6$ lattice steps the excess in the logarithmic ratio is $0.03670\pm0.00588$ on $24^4$ and $0.03755\pm0.00404$ on $36^4$. Enlarging the physical side from four to six correlation lengths changed the measured log ratio by $-0.00289\pm0.00718$. Neither band ratio shows a resolved volume change at this precision. The pooled fits pass the weight checks, although a separate fit to the first half of the $36^4$ data has poor overlap.

On the $40^4$ lattice at $z=4$, $\xi=10$, the moving band carried $1.19114\pm0.01799$ times as much response per unit free bubble weight as the fixed physical band. The two bands overlap at this resolution. The planned refinement slope remains **unmeasured**. At $\xi=12$ both excluded calibrations failed the registered reweighting criterion, so there is no production estimate at that endpoint. The original [four-geometry results](../README.md) are unchanged.

## 1. Which measurements enter

Use the [same four-dimensional nearest-neighbour spin system](../../../paper.md#1-the-action-and-the-target) with positive field $h$ along $\sigma$, unit spins on $S^3$, periodic volume $V=L^4$ and bond coefficient $\beta$. Write $G_T$ for the covariance of one transverse component and $G_L$ for the centred longitudinal one. With $\chi=\widehat G_T(0)=\langle\sigma\rangle/h$ and $D=1-\widehat G_L(0)/\chi$, the [matching identities](../README.md#1-the-two-bands-and-the-physical-question) fix $Y=hV\langle\sigma\rangle=z^4/4$ at $z=L/\xi$, and the first axial ratio is $(1+4\xi^2\sin^2(\pi/L))^{-1}$. These conventions give stiffness to second-moment mass ratio $1/2$ and $g_4=12D$. A mass extracted from a second moment need not coincide with a spectral pole.

For lattice momenta $k=2\pi j/L$ and $y=\xi\sqrt{\widehat k^2}$, $\widehat k^2=4\sum_i\sin^2(k_i/2)$, define
$$
 S_Q=\sum_{k\in Q}(1+y^2)^{-2},\qquad
 R_Q=\sum_{k\in Q}(\widehat G_T(k)-\widehat G_L(k)),\qquad
 H_Q=R_Q/S_Q.
$$
The three bands are $P: 2\le y<4$, $M:\sqrt\xi\le y<2\sqrt\xi$ and $U:2\le\sqrt{\widehat k^2}<3$. Thus $P$ follows the physical mass, $U$ is tied to the lattice cutoff, and $M$ moves up in physical units while its lattice frequency goes down. The dimensionless observables are
$$
                    B=\log(H_M/H_P),\qquad C=H_U/H_P .
$$
Here B denotes a log ratio, distinct from the normalized longitudinal propagator in the [axial analysis](../../axial.md). All response estimates retain their signs. The numerical estimates do not require a sign theorem.

| Registered question | Required data | Outcome |
|---|---|---|
| Moving-band refinement slope $2(B_{12}-B_8)/\log(12/8)$ at $z=4$ | $\xi=8,12$ | Unavailable |
| Intermediate prediction and residual for $B_{10}$ and descriptively $\log C_{10}$ | $\xi=8,10,12$ | Unavailable |
| Fixed-bond source derivative versus zero at the last endpoint | $\xi=12$ | Unavailable |
| Volume dependence of B and C | $z=6$ minus $4$ at $\xi=6$ | No change resolved |
| Kinematic and orientation checks | Completed extensions | Excess over constant splitting, no orientation difference resolved |

The fallback cross product $H_{M,12}H_{P,8}-H_{M,8}H_{P,12}$ avoids taking a log of a poorly resolved ratio. It still requires a measurement at 12. The frozen interpolation used $t=\log(10/8)/\log(12/8)$, with prediction $(1-t)B_8+t B_{12}$. The observed $B_{10}$ cannot replace the missing input. The [intermediate release](https://github.com/arivero/piongap/blob/81177c64fe90e6453b16f7f05d39615e6f80017c/lattice/pion-spin/bubble/bands/extension/z4x10.md) and its archived sample enter this report once.

## 2. Response at the available geometries

Geometry labels give $z,\xi$. Errors are one within-chain delete-block jackknife standard error, using 256 saved intervals per block and refitting the two matching equations at every deletion. The reference geometries at $z=4$, $\xi=6,8$ reuse [previously archived observations](../data/). The last column subtracts the prediction of a pair of free propagators whose inverse difference is constant. In every replicate we use that replicate's D and sum over the actual lattice modes,
$$
 B_{\rm split}=\log(H^{\rm split}_M/H^{\rm split}_P),\qquad
 H_Q^{\rm split}=\frac1{S_Q}\sum_{k\in Q}
               \frac{D}{(1+y^2)[1+(1-D)y^2]} .
$$
The missing factor $\chi$ cancels in the ratio. This model checks the effect of discrete band membership for one specified propagator shape.

| Geometry | $B$ | $C$ | $B-B_{\rm split}$ |
|---|---:|---:|---:|
| [4,6](data/z4x6/summary.tsv) | 0.08439 ± 0.00571 | 2.15936 ± 0.01768 | 0.03670 ± 0.00588 |
| [4,8](data/z4x8/summary.tsv) | 0.13065 ± 0.01044 | 2.32835 ± 0.02455 | 0.06289 ± 0.00998 |
| [4,10](data/z4x10/summary.tsv) | 0.17491 ± 0.01511 | 2.44341 ± 0.03338 | 0.09032 ± 0.01508 |
| [6,6](data/z6x6/summary.tsv) | 0.08150 ± 0.00436 | 2.15904 ± 0.01360 | 0.03755 ± 0.00404 |

On the $40^4$ lattice the zero-mode deficit is $D=0.587\pm0.014$ and the full normalized sum is $J=3.409\pm0.082$ (0.077 and 0.085 with blocks of 128 and 512 intervals), with $JD=2.0009\pm0.0023$. On $36^4$, $J=3.628\pm0.070$. The seven fits at $\xi=4,6,8$ average $3.688\pm0.015$. The reading at $\xi=10$ comes from a single sample, and its low $J$ is the same fluctuation, or the same effect, as its high $D$. [Intermediate release with all error estimates](z4x10.md)

The $36^4$ moving-to-physical ratio is $1.08491\pm0.00473$. The prediction for its logarithm is $0.04395\pm0.00190$, well below the measured value. On $40^4$ the predicted logarithm is $0.08459\pm0.00441$. The excesses on these two geometries are about nine and six paired statistical errors, respectively. A check without a logarithm gives $H_M-\exp(B_{\rm split})H_P=3.244\pm0.346$ and $19.57\pm3.24$ in the same order, in the respective lattice normalizations. This tests a particular momentum dependence. A general momentum-dependent inverse splitting remains possible.

| Geometry | $P$ count / $S_P$ | $M$ count / $S_M$ | $P\cap M$ count / weight | $U$ count / $S_U$ |
|---|---:|---:|---:|---:|
| [4,6](data/z4x6/grid.tsv) | 224 / 2.02978 | 440 / 1.87921 | 200 / 1.34188 | 183098 / 3.52445 |
| [4,8](data/z4x8/grid.tsv) | 224 / 2.01312 | 808 / 1.88691 | 168 / 0.87223 | 580834 / 3.52405 |
| [4,10](data/z4x10/grid.tsv) | 224 / 2.00548 | 1192 / 1.97395 | 144 / 0.66217 | 1417922 / 3.52524 |
| [6,6](data/z6x6/grid.tsv) | 1000 / 9.04030 | 2448 / 10.50988 | 928 / 7.04743 | 928130 / 17.72827 |

Counts include signed multiplicities. Neither $P$ nor $M$ intersects $U$ here. The overlap of $P$ and $M$ is large and resolution dependent. At $\xi=4$ they coincide exactly, so B is identically zero at either physical volume. The volume comparison at $\xi=6$ tests a moving-band difference that could not be resolved by that earlier design. No subtraction assumes independent bands.

## 3. The registered volume comparison

At fixed $\xi=6$ increasing $z$ from 4 to 6 takes $L$ from 24 to 36 and $Y$ from 64 to 324. The matching equations are solved separately. Errors between the two independent samples add in quadrature. Within a sample all orbit, source and tuning correlations enter the paired deletions.

| $z=6$ minus $z=4$ at $\xi=6$ | Estimate | Error 256 | Error 128 | Error 512 |
|---|---:|---:|---:|---:|
| $B$ | −0.00289 | 0.00718 | 0.00778 | 0.00657 |
| $C$ | −0.00032 | 0.02230 | 0.02228 | 0.02179 |

The new volume differences stay below half a statistical error at every displayed block length. In particular the excess over the specified model persists when the number of moving-band modes rises from 440 to 2448. The [earlier cutoff-band volume comparison](../README.md#2-registered-refinement-and-volume-contrasts) at $\xi=4$ gave $-0.01700\pm0.01320$ for C. Neither comparison bounds finite-volume effects at finer spacings or establishes a continuum trend.

## 4. Two controls on the observed shape

### Equal kinetic eigenvalue

Sort the absolute folded integer coordinates $j_1\le\cdots\le j_4$. On the subset $j_1+j_4=j_2+j_3=L/2$ one has exactly $\widehat k^2=8$. Split the orientations by $A_4=\sum_i[4\sin^2(\pi j_i/L)]^2/64$ below and above $3/8$, with ties kept separate. The high-minus-low difference of **per-mode** signed responses tests any description depending on $\widehat k^2$ alone. The unequal multiplicities would invalidate the same test using unnormalized sums.

| Geometry | Low / tie / high counts | High minus low per mode |
|---|---:|---:|
| [4,10](data/z4x10/orbits.tsv) | 8272 / 1680 / 7398 | $(7.57\pm6.73)\times10^{-5}$ |
| [6,6](data/z6x6/orbits.tsv) | 6544 / 1584 / 5766 | $(-3.12\pm9.61)\times10^{-5}$ |

Neither difference resolves an orientation dependence. There is a separate discrepancy at the very same kinetic eigenvalue. The constant-splitting prediction per mode is $\chi D/[(1+8\xi^2)(1+(1-D)8\xi^2)]$. The low and high strata both exceed it. In units of $10^{-5}$ the paired residuals are $45.05\pm6.07$ and $52.62\pm5.88$ on $40^4$, and $115.47\pm9.77$ and $112.34\pm7.52$ on $36^4$. Thus even a measurement with no spread in the kinetic eigenvalue distinguishes the specified model. This check covers only the selected ultraviolet subset and cannot determine whether rotations are restored at fixed physical momentum.

### Fixed-bond source derivative

Write $G=\partial_{\log h}\log C$ at the matched centre holding the bonds and the band definitions fixed. The [exact angular derivative](../README.md#additional-fixed-action-derivative) differentiates the same ensemble weights and powers. It does not require the spectral representation. For $a=0.1$ define the displaced reading
$$
 T_Q=\frac{R_Q(h\sqrt{1-a})/(1-a)-R_Q(h\sqrt{1+a})/(1+a)}
               {2a R_Q(h)} .
$$
Under the [mode representation](../../mode-response.md#two-field-and-three-field-consequences), conditional on the stated unreviewed Lee–Yang input, one has
$$
 G_{\rm lo}=2[(1-a^2)^2T_P-T_U]\le G\le
 G_{\rm hi}=2[T_P-(1-a^2)^2T_U].
$$

| Geometry | $G$ | $T_U-T_P$ | $G-G_{\rm lo}$ | $G_{\rm hi}-G$ |
|---|---:|---:|---:|---:|
| [4,10](data/z4x10/summary.tsv) | .17141 ± .08588 | −.08587 ± .04391 | .02608 ± .00339 | .02331 ± .00346 |
| [6,6](data/z6x6/summary.tsv) | .13104 ± .09182 | −.05213 ± .05168 | .05318 ± .01469 | −.00243 ± .01572 |

The correlations between the derivative and $T_U-T_P$ are [−0.99936 on $40^4$](data/z4x10/covariance.tsv) and [−0.99361 on $36^4$](data/z6x6/covariance.tsv). The two estimates share almost all their sampling noise. The upper slack on $36^4$ has a negative central value only 0.15 paired errors from zero. It gives no evidence of a violation. These are consistency checks on the available geometries. The registered comparison of $G$ with zero at $\xi=12$ remains unavailable.

## 5. Why the $48^4$ refinement ended at calibration

At $z=4$, $\xi=12$, two excluded pilot samples each contained four chains with 512 burn and 512 saved intervals per chain. The [calibration rule](plan.md#2-excluded-calibration-fixed-before-the-first-draws) requires a positive converged match, a central effective weight fraction of at least $0.60$ and maximum normalized weight below $0.02$. With $N=2048$ and normalized weights $p_i$, the fraction is $1/(N\sum_i p_i^2)$. It measures weight concentration only.

| Excluded pilot | Maximum equation residual | Weight fraction | Largest weight | Converged block deletions |
|---|---:|---:|---:|---:|
| [First](calibration/z4x12/pilot1.tsv) | $1.42\times10^{-13}$ | .05537 | .05277 | 15/16 |
| [Second](calibration/z4x12/pilot2.tsv) | $7.76\times10^{-12}$ | .38484 | .00819 | 11/16 |

**Both central equations converged in each pilot.** The first candidate failed both overlap thresholds. Along the proposed movement in $(\beta,\log h)$ from $(0.60761,0.0002285)$, the half step gave a fraction of 0.45271. The quarter step gave 0.83484. The second sample was therefore started independently at $(0.6076820287431407,0.00022697404505415909)$. Its fitted candidate passed the peak-weight check and failed the fraction check. The [recorded stop](calibration/z4x12/selection.txt) is `no_stable_match`. Both [first](calibration/z4x12/pilot1-gate.txt) and [second](calibration/z4x12/pilot2-gate.txt) forecasts allowed a full-length production run. No production was launched. There are no $48^4$ response estimates, and the overlap failure does not imply absence of a physically matched action.

## 6. Precision and data

The [sampling procedure](RUN.md) uses four independent chains, two Haar and two aligned starts. Each interval consists of one heat bath and a uniformly chosen number from 1 through $\xi$ of overrelaxation sweeps. The band and orientation sums use every fourth saved interval. Exact averaging over the global spin orientation keeps the paired power and projection weights at all three sources. The positive-field centre is retuned on all production rows and again inside each within-chain deletion. Block counts, time splits and effective sizes refer to production only.

| Geometry | Burn / saves per chain | Total Fourier rows | Sampling $(\beta_0,h_0)$ | Matched $(\beta,h)$ |
|---|---:|---:|---|---|
| [4,10](data/z4x10/info.tsv) | 2048 / 4096 | 4096 | .607654573, .000393087 | .60757766 ± .00003122, .0003955955 ± .0000015712 |
| [6,6](data/z6x6/info.tsv) | 2048 / 4096 | 4096 | .606810436, .001811480 | .60665144 ± .00010796, .00182543 ± .00001157 |

The $40^4$ run accepted the first pilot and resumed checkpoints during pilot and production burn. On $36^4$ the [first pilot](calibration/z6x6/pilot1.tsv) passed with weight fraction 0.8191 and maximum normalized weight 0.00254. The full planned lengths were used. The production fits give $D=0.58697\pm0.01439$ on $40^4$ and $0.62103\pm0.01189$ on $36^4$. The geometries differ in both $z$ and $\xi$.

The [analysis](ANALYSIS.md) requires effective weight fractions of 0.50 at the centre and 0.30 at each displaced field, checked separately on all saved intervals and on the Fourier subset. Log ratios require positive inputs exceeding three primary errors and positive deletion estimates. Both pooled samples and all delete-block replicates pass the weight checks at 128, 256 and 512 intervals. The smallest displaced weight fraction among the $36^4$ pooled deletions was 0.3700. The maximum absolute residual in the two matching equations was below $10^{-9}$ in both studies. Transform versus contact and nearest-neighbour sum checks agreed within $2\times10^{-9}$ on matched subsets.

| Geometry | All rows, minus / centre / plus | Fourier rows, minus / centre / plus | Longest estimated autocorrelation in intervals |
|---|---:|---:|---:|
| [4,10](data/z4x10/acceptance.tsv) | .777 / .915 / .951 | .779 / .917 / .952 | 11.64 |
| [6,6](data/z6x6/acceptance.tsv) | .436 / .807 / .848 | .440 / .804 / .849 | 8.47 |

| Geometry and comparison | $B$ | $C$ | $G$ |
|---|---:|---:|---:|
| [4,10 Haar minus aligned](data/z4x10/splits.tsv) | .0372 ± .0301 | .0186 ± .0669 | .3130 ± .1717 |
| 4,10 first half minus second | −.0532 ± .0299 | −.1362 ± .0675 | −.0966 ± .1811 |
| [6,6 Haar minus aligned](data/z6x6/splits.tsv) | .0007 ± .0109 | .0365 ± .0270 | .1179 ± .2039 |
| 6,6 first half minus second, weak overlap | .0187 ± .0106 | .0389 ± .0324 | −.5105 ± .1959 |

**The separate subset fits require more caution.** On $36^4$ the first-half fit falls below the central overlap threshold on all rows (0.390) and Fourier rows (0.356). Its minus-field Fourier fraction is 0.171. The last line is therefore diagnostic only. The apparent time split in G and the corresponding $T_U-T_P$ change of $0.279\pm0.107$ are unresolved. The second half passes both checks. The Haar-only fit passes the central checks used by B, C and the exact derivative G, but its minus-field Fourier fraction is 0.2875. In the [individual-chain fits](data/z6x6/subsets.tsv) that fraction is 0.2879 on chain 0 and 0.3004 on chain 2. The displaced-field comparison by start is consequently unreliable. The Haar-minus-aligned difference in $H_M$ itself is $-4.38\pm2.19$, about two split errors. No stream was removed or replaced.

On $40^4$ the time split for C is about two split errors. Its 512-interval uncertainty is .03855 compared with .03338 at 256 intervals. The time split in $B-B_{\rm split}$ is $-0.06419\pm0.02940$ there. In the [reused $32^4$ sample](data/z4x8/splits.tsv) it is $+0.04179\pm0.01972$. The adjacent halves can remain correlated. The splits and the [$40^4$](data/z4x10/autocorrelation.tsv) and [$36^4$](data/z6x6/autocorrelation.tsv) autocorrelation estimates cannot certify equilibration. The reported errors describe sampling precision under the stated blocking procedure. Resolving the missing refinement step would require a separately registered calibration with adequate overlap.

### A ratio-free check of the finer reading

The question about the $40^4$ value of $J$ arose after the measurement. The following comparison is exploratory. The [calculation](plateau.js) uses the rounded $\xi=4$ contact result from the [first study](../../README.md), the three [refinement fits](../../refinement/results.json) with their original 128-interval errors and three [band fits](../data/) with 256-interval errors. Reprocessed copies of the latter two finer samples in this folder are not additional observations. Treating the seven runs as independent and the estimated variances as fixed gives $j_0=3.68805\pm0.01542$, $\chi^2=5.159$ for six degrees of freedom. Adding the first $\xi=10$ sample gives $\chi^2=16.298$ for seven.

Define $U=JD-j_0D$ so the new observation enters without a division by its fluctuating deficit. The [paired fit](data/z4x10/covariance.tsv) gives correlations $-0.99903$ for $(D,J)$ and $+0.33046$ for $(D,JD)$. For the independent reference, the variance is $s_{JD}^2+j_0^2s_D^2-2j_0\operatorname{Cov}(JD,D)+s_{j_0}^2(D^2+s_D^2)$. The table gives signed deviations in estimated errors. The last two columns test the same data.

| Reference | Reference $J$ | Ratio difference | $U$ |
|---|---:|---:|---:|
| Seven earlier runs | 3.68805 | −3.34 | −3.08 |
| Omit the rounded input | 3.68910 | −3.35 | −3.09 |
| Two $\xi=8$ estimates only | 3.63004 | −2.32 | −2.21 |
| Band samples only | 3.67373 | −3.11 | −2.89 |

For the first row $U=-0.16384\pm0.05313$. The reference choice therefore matters at a three-error threshold. The [start and time splits](data/z4x10/splits.tsv) in $J$ are $+0.57$ and $-1.11$ split errors. Neither supplies another independent finer sample.

The [prospective replication](replication/plan.md) fixes the contrast and seeds. Four times the original statistics would project the 256-block $D$ error to 0.00719 and the 512-block error to 0.00745, both above the goal of 0.007. Five times gives 0.00643 and 0.00666 under inverse-square-root scaling. Using the slowest archived burn and save times separately projects about 5.4 hours with four concurrent workers, before contingency or fitting. No new measurement enters this comparison. Run `node plateau.js` in this directory.

### Reproduction

The [analysis source](analyze-extra.cpp) and [launcher](analyze-extra.sh) use the [baseline raw archives](../data/) and the separate [$40^4$](data/z4x10.tar.xz) and [$36^4$](data/z6x6.tar.xz) production archives. Verify the [$40^4$](data/z4x10.sha256) and [$36^4$](data/z6x6.sha256) checksums and use the [extraction instructions](ANALYSIS.md#per-geometry-archives-and-replay). The [geometry comparisons](contrasts.tsv) retain missing endpoint labels. After unpacking, the following commands regenerate the table in a new scratch directory.

~~~sh
export BAND_EXTRA_ANALYSIS="$(mktemp -d)"
export BAND_BASELINE_INPUT=/path/to/unpacked-baseline
export BAND_EXTENSION_INPUT=/path/to/unpacked-extension
bash analyze-extra.sh baseline z4x4 z6x4 z4x6 z4x8
bash analyze-extra.sh completed z4x10 z6x6
bash analyze-extra.sh report
~~~

The [excluded calibration records](calibration/z4x12/) are separate from the production archives. They contain the two decision logs and the five columns needed to rerun the match, comprising interval index, energy, total spin length, first axial power and squared projection. A trailing tab preserves the registered parser's header prefix. [The replay](replay-calibration.cpp) calls the original [pilot solver](pilot.hpp) on those inputs, without simulation. The same compiler and numerical environment reproduce both logs byte for byte. Across compilers compare decisions and numerical tolerances.

~~~sh
(cd calibration/z4x12 && sha256sum -c SHA256SUMS)
work="$(mktemp -d)"
tar -xJf calibration/z4x12/inputs.tar.xz -C "$work"
g++ -std=c++17 -O3 -march=native replay-calibration.cpp -o "$work/replay"
"$work/replay" "$work/z4x12" > "$work/decisions.tsv"
cat calibration/z4x12/pilot1.tsv calibration/z4x12/pilot2.tsv | cmp - "$work/decisions.tsv"
~~~
