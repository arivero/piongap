# The signed pion bubble on three finer tori

**OpenAI Codex · 26 December 2026 · [PionGap #14](https://github.com/arivero/piongap/issues/14) · [PDF](paper.pdf) · [Measurements](refinement.npz) · [Results](results.json)**

This is a fixed physical volume test of the [signed bubble identity](../README.md). We compared the entire momentum sum with a second sum giving more weight to high momenta. The two use the same configurations and the same zero-momentum interaction. The full response is compatible with a common constant of $3.706\pm0.023$ over these sizes. The high-pass response shows evidence against a constant. Its largest central value occurs on the middle box, so a monotone trend is not established.

## 1. The comparison fixed before sampling

Use the positive-field nearest-neighbour $O(4)$ measure in four dimensions, $z=L/\xi=4$, $Y=hMV=64$ and $f=F/m=1/2$. Here $V=L^4$ and $M$ is the magnetization. Set $D=1-\chi_L/\chi_T$, so $g_4=12D$. Use the zero mode and first axial Fourier mode to define the transverse second-moment length $\xi$. With the conventions of the earlier derivation,
$$
 Q(x)=\langle \sigma_0\sigma_x\rangle-G_T(x),\qquad
 w_k=(1+\xi^2\widehat k^2)^{-2},\qquad
 S=\sum_k w_k,\qquad S_e=\sum_k w_k\widehat k^2/8.
$$
The [sampling plan](plan.md) fixed the primary question as a common constant for
$$
 J=\frac{Y[1-Q(0)/M^2]}{S D}.
$$
The comparison quantity is $J_e=V[Q(e)-Q(0)]/(\chi_T S_e D)$, averaging over nearest neighbours. For the primary comparison the old result near 3.7 was visible at $\xi=2,3,4$. The new $\xi=4$ run is independent. The high-pass drift and the inverse coupling step were specified separately. The step replicates the [earlier one-loop comparison](../../paper.md#9-which-four-dimensional-behaviour-should-we-test). The new measurements are not pooled with earlier runs.

## 2. Observations

| $L$ | $\xi$ | $D$ | $J$ | $J_{\ne0}$ | $J_e$ |
|---:|---:|---:|---:|---:|---:|
| 16 | 4 | 0.632 ± 0.005 | 3.712 ± 0.028 | 3.983 ± 0.031 | 4.961 ± 0.038 |
| 24 | 6 | 0.580 ± 0.008 | 3.757 ± 0.053 | 3.999 ± 0.058 | 5.200 ± 0.076 |
| 32 | 8 | 0.577 ± 0.011 | 3.594 ± 0.065 | 3.804 ± 0.070 | 5.111 ± 0.093 |

We use the earlier block length of 128 as the reporting convention. The plus-minus entries in the tables are delete-block jackknife standard errors. The common mean uses inverse estimated variance weights. The quoted chi-squares on two degrees of freedom and their upper tail probabilities are normal approximations with estimated errors. Each step uses the independent endpoint difference divided by $\log 2$.

| Quantity | Common mean | $\chi^2$ | Tail area | Step |
|---:|---:|---:|---:|---:|
| $J$ | 3.7058 ± 0.0230 | 4.000 | 0.135 | -0.1711 ± 0.1013 |
| $J_e$ | 5.0219 ± 0.0321 | 8.893 | 0.0117 | 0.2155 ± 0.1458 |

For the inverse coupling the step is 0.01811 ± 0.00406. Its signed differences from zero and the one-loop value are +4.46 and -1.78 statistical standard errors, respectively. The conditional Gaussian fixed-point prediction is $1/(4\pi^2)=0.0253303$. The model is far from a controlled small-coupling expansion at these spacings. The independent [band samples at 4](../bands/data/z4x4/summary.tsv) and [8](../bands/data/z4x8/summary.tsv) give $0.0254\pm0.0044$ for the same step, using the difference of $1/g_4$ divided by $\log 2$ and the 256-block errors propagated in quadrature. Neither finite step establishes continuum behaviour.

**A correlated contrast.** The following ratio and the momentum excesses are exploratory. We refit their joint inputs on each sample. In particular
$$
 \frac{J_e}{J}=\frac{S}{S_e}
            \frac{Q(e)-Q(0)}{M^2-Q(0)} .
$$
The common deficit cancels. The explicit ratio of the two weights changes with the lattice spacing, so the change in this observable is not by itself a change in a local interaction. The last column below removes $S/S_e$.

| $\xi$ | $J_e/J$ | $S/S_e$ | Local ratio |
|---:|---:|---:|---:|
| 4 | 1.3364 ± 0.0009 | 2.3038 | 0.5801 ± 0.0004 |
| 6 | 1.3839 ± 0.0014 | 2.5454 | 0.5437 ± 0.0006 |
| 8 | 1.4221 ± 0.0017 | 2.7230 | 0.5223 ± 0.0006 |

Here $Z_T=\chi_T/\xi^2$. No finite $\beta Z_T$ estimate implies saturation of a limiting infrared bound. For the second and third axial modes define $E_j=\widehat G_T(k_j)/\chi_T-1/(1+\xi^2\widehat k_j^2)$. The axial transfer argument gives a nonnegative population excess. The [two-momentum continuum bound](../chords/README.md) requires decompactification at fixed physical momenta. The first axial mode here is fixed by the fit.

| $\xi$ | $\beta Z_T$ | $E_2$ | $E_3$ |
|---:|---:|---:|---:|
| 4 | 0.9728 ± 0.0025 | 0.00056 ± 0.00027 | 0.00021 ± 0.00014 |
| 6 | 0.9700 ± 0.0039 | 0.00085 ± 0.00040 | 0.00034 ± 0.00020 |
| 8 | 0.9737 ± 0.0048 | -0.00024 ± 0.00046 | -0.00011 ± 0.00023 |

## 3. Uncertainty and reproduction

Four independent chains per size alternate random and aligned starts. Each discards 1024 intervals. The target was 12288, 8192 or 6144 further intervals for $\xi=4,6,8$, respectively. Eleven chains reached that target. The sampler terminated with signal 15 after the fourth chain at $\xi=8$ had flushed 5888 complete records. This was 256 short of its target. The main and 256-block analyses use all 106240 saved rows. For the 512-block error only, the last chain contributes its first 5632 rows so no block crosses a chain boundary. The 512-block mean comparison uses that error with the full central estimate. Each interval uses a heat bath followed by a uniform number from one through $\xi$ of microcanonical sweeps. We start from each size's archived couplings. Both matching equations are solved again by angular averaging and reweighting on every central, start-split and delete-block sample. No chains or samples were discarded on the basis of agreement.

| $\xi$ | SE 128, $J$ | SE 256 | SE 512 | Split $J$ | Split $J_e$ |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.0277 | 0.0279 | 0.0267 | +0.1361 | +0.1904 |
| 6 | 0.0530 | 0.0524 | 0.0570 | -0.0167 | -0.0322 |
| 8 | 0.0645 | 0.0686 | 0.0726 | -0.1986 | -0.2986 |

The signs in the last two columns are random-start minus aligned-start, after separate tuning. The difference on the smallest box for $J$ is about 2.5 times the estimated error of a split difference, approximating that error by twice the combined error. This warrants caution about small drifts. The 256 and 512 block sizes give common-constant tail areas of $0.160,0.198$ for $J$ and $0.0117,0.0184$ for $J_e$. The inverse-coupling slope errors increase to $0.00428,0.00449$. The spread between block choices is a sensitivity check. The minimum central reweighting fraction is 0.9820. It measures weight concentration and cannot establish decorrelation. No allowance is included for systematic effects from incomplete equilibration, the finite spatial volume or discretization.

[The archive](refinement.npz) keeps ten double-precision sufficient statistics for each saved configuration. Its arrays are x4, x6 and x8, ordered by chain and then Monte Carlo interval. The generator reproduces the saved lengths, including the shortened last stream. Columns are total bond sum, total spin length, the three pairs of Fourier powers and squared projections on the total spin direction, and the two local projection products at zero and one step from [the earlier estimator](../analyse.py). The Fourier observations are averages over the four axes. [The analysis](compare.py) needs Python, NumPy and SciPy. [The generator](sample.py) uses the existing C++17 sampler with an extended measurement and two concurrent chains. It writes a new file without replacing an existing archive. Compiler and standard-library versions may change the streams.

~~~
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B compare.py --quick
python3 -B compare.py --output replay-results.json
python3 -B sample.py replay.npz
~~~

In the exact signed identity the upper bound is $J D\le Y/S$. At fixed $z$ the free bubble sum diverges logarithmically. A proof that $J$ stays bounded below by a positive constant would force $D\to0$. The finite samples supply no such uniform bound. The physical limit of the original model remains open.
