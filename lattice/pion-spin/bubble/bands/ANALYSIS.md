# Matched momentum-band analysis

[Registered contrasts and bands](plan.md) · [Sampler and data format](RUN.md) · [C++17 estimator](analyze.cpp)

The [launcher](analyze.sh) reads completed four-chain batches only. It never writes to the sampling tree. Use one tag per completed geometry, in any order. Keep the results in a single analysis directory if the two registered between-geometry comparisons are desired.

~~~sh
bash analyze.sh z4x4
# When the corresponding batches finish
bash analyze.sh z4x8
bash analyze.sh z6x4
bash analyze.sh z4x6
~~~

By default the input is `/tmp/closures-cont-band-run` and the output is `/tmp/closures-cont-band-analysis`. Override with `BAND_OUT` and `BAND_ANALYSIS`. The launcher requires a successful geometry exit in `production.log` and checks chain completion from the archive. The standalone fitter also works with unpacked directories that have no supervisor log.

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic analyze.cpp -o /tmp/band-fit
/tmp/band-fit fit /path/to/inputs/z4x4 /path/to/results/z4x4
/tmp/band-fit compare /path/to/results/z4x8 /path/to/results/z4x4 > /path/to/results/z4x8-minus-z4x4.tsv
~~~

The tag and sampling parameters are read from the four parameter files. The grid calculation uses the nonnegative nodes of each axis and restores the multiplicities of both signs independently. Counts and lattice weights are compared with the stored real-transform masks. All production streams must be complete, use distinct seeds and share sampling parameters and lengths divisible by 512. The code can also evaluate a separately registered `z4x10` extension with the same format, $f=1/2$ and four chains. The shell widths use the target $\xi$ without refitting shell boundaries in displaced fields. An interrupted or unbalanced run needs explicit treatment of partial blocks before analysis. The launcher deliberately rejects it rather than silently dropping rows.

## Fit and uncertainties

The two matching equations at positive source use the entire per-interval archive. For a configuration with total spin length s, first axial power U, longitudinal projection P and energy E, set $x=us$, $y=x I_2(x)/I_1(x)$ and $A=y/x^2$. The weight at trial $(\beta,u)$ is proportional to $\exp[(\beta-\beta_0)E] [I_1(us)/(us)]/[I_1(h_0s)/(h_0s)]$. The two targets at $u=h$ are
$$
 \langle y\rangle=Y=z^4/4,\qquad
 \frac{h^2}3\langle U-P-A(U-4P)\rangle
 =\frac{Y}{1+4\xi^2\sin^2(\pi/L)} .
$$
A Newton solve uses $\partial_{\log u}y=x^2-2y-y^2$ and the covariance with y for differentiating a normalized weight. The energy is centred and scaled by a common constant for numerical conditioning only. The full-series and delete-block fits use the same equations. The Bessel implementation follows the earlier [two-field calculation](../compare_fields.cpp). It evaluates standard functions below $x=30$ and a 14-term scaled expansion above it.

At the fitted point, $\chi_T=Y/(h^2 V)$, $M=Y/(hV)$, $D=4+Y-\langle x^2\rangle/Y$ and $g_4=12D$. The contact determinations of J and $J_e$ use all intervals. The FFT determinations use just the indexed subset (every fourth saved interval) at the same fitted parameters. The exact identities on this subset use its own empirical $Y,\chi,M,D$ without imposing the targets again. Explicitly, with local projection products $q_0,q_e$ and $Q(0)=\langle(1-4A)(4q_0-1)/3\rangle$, $Q(e)=\langle(1-4A)(4q_e-E/(4V))/3\rangle$,
$$
 R_{\ne0}=V[M^2-Q(0)]-\chi D,\qquad R_{\rm grad}=V[Q(e)-Q(0)].
$$
The code checks these equalities before reporting the paired differences between the subset and all-interval estimators. For the planned $J_B$, the numerator uses the FFT subset while $\chi_T D$ uses all intervals. The signed differences are never clipped.

In each omitted block the two fitted parameters are recomputed from all remaining intervals and applied to the remaining FFT subset, including both field shifts. The central value is the full estimate. For N equal blocks, the variance is $(N-1)/N$ times the sum of squared deviations of the delete-block estimates from their mean. The diagnostic bias estimate is $(N-1)$ times the difference of this mean from the central value. Bias estimates for maxima are omitted. These are statistical diagnostics, with no bound on equilibration, cutoff effects or errors from poor overlap.

* `info.tsv` and `summary.tsv` report sizes, controls, estimates and 256-, 128- and 512-interval jackknife errors. The 256-column is primary. $C$, $C_{\rm split}$ and $T_U-T_P$ are constructed as in the plan in each replica. `split_linear` is $R_U/S_U-C_{\rm split}R_P/S_P$. `field_linear` is $N_U R_P-N_P R_U$ with $N_B=[R_B(h_-)/0.9-R_B(h_+)/1.1]/0.2$. Use these when ratios have weak denominators. A ratio with an exactly vanishing denominator is undefined.
* `shells.tsv` gives counts, bubble fractions, shifted and central raw responses, J, T and response fractions with errors. Combined bins have no prefix. P is p2 and U combines l4 and l5. The moving bin overlaps fixed bins. An empty bin is marked explicitly. The descriptive flag checks only whether its central R exceeds three jackknife errors. It excludes no data and gives no simultaneous coverage guarantee.
* `covariance.tsv` gives the full 256-block covariance among the primary quantities. `replicas.tsv` retains every delete-block result for all three block lengths, with zero-based chain and omitted block indices. `splits.tsv` gives separately refitted random versus aligned and first versus second half results, each with a fresh 256-block analysis. Quadrature of the half-sample errors is a diagnostic approximation for consecutive halves. `subsets.tsv` includes the response at unretuned sampling parameters and chains fitted separately.
* `autocorrelation.tsv` reports per-chain estimates for energy and radius, and fixed-parameter linearized influences for D, P, U, C and $T_U-T_P$. The latter four are evaluated on the FFT cadence. Starting at lag zero sum consecutive pairs of normalized sample autocovariances until the first nonpositive pair or a quarter-series cutoff, subtracting $1/2$ to obtain $\tau_{\rm int}$. Both row units and sampler intervals are shown. These diagnostics omit tuning derivatives. The refitted block jackknife supplies the errors. Kish fractions assess weight concentration separately from Markov-chain correlation.
* `compare` takes the first geometry minus the second with independent errors. The launcher produces the registered refinement and volume contrasts once the corresponding pairs exist. `C_cross_product` is the difference of cross-products of band means with the within-geometry paired P–U covariance and independent-geometry propagation, so it avoids dividing by either P estimate. Do not compare overlapping samples as independent.

## Distribution

[pack.sh](pack.sh) makes one tar.xz per completed geometry from exactly the parameter, bin, production progress and raw statistic files. It excludes timing, restarts, compiler artifacts and trial output. It writes one file-level SHA-256 manifest and an archive checksum per geometry. From the directory holding these archives, extract and verify with

~~~sh
sha256sum -c z4x4.sha256
tar -xJf z4x4.tar.xz
sha256sum -c z4x4.files.sha256
~~~

Create a package from an original run using `bash pack.sh z4x4`; further completed tags may be specified on the same command line. The packer normalizes tar headers and uses one low-priority compressor. The TSV bytes, including all 17 significant digits in the source files, remain unchanged. Identical numerical conclusions require the registered sampling and analysis conventions. Floating-point recomputation can differ in last-place digits across platforms.
