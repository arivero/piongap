# Analysis of the registered refinement extension

[Registration](https://github.com/arivero/piongap/blob/7201810089f2d9f88c1c73a730f960deef7d9ff0/lattice/pion-spin/bubble/bands/extension/plan.md) · [Standalone C++17 analysis](analyze-extra.cpp) · [Launcher and packaging](analyze-extra.sh) · [Original analysis](../ANALYSIS.md)

The extension uses the original matched estimator on the actual rows of each geometry. It adds momentum overlaps, equal-eigenvalue orbits, the exact source derivative and the registered cross-geometry contrasts. No sampler, FFT library, pilot events or Python environment is needed for analysis. Baseline rows enter only through separately fitted reference geometries. The primary extensions require the baseline references z4x8 and z4x6. The earlier z4x4 and z6x4 comparison remains separate.

## Commands on the measurement host

Use this directory. The first command compiles and enumerates geometries only. The next recomputes baseline fits from previously unpacked baseline archives. For an existing working tree with these completed baseline fits, skip that step. Supply individual extension tags **only after completion of all four production chains**. The optional z6x6 is a separate volume control.

~~~sh
bash analyze-extra.sh grid
bash analyze-extra.sh baseline z4x8 z4x6 z4x4 z6x4
bash analyze-extra.sh completed z4x10
bash analyze-extra.sh pack z4x10
bash analyze-extra.sh completed z4x12
bash analyze-extra.sh pack z4x12
bash analyze-extra.sh completed z6x6
bash analyze-extra.sh pack z6x6
bash analyze-extra.sh report
~~~

By default the launcher writes only under `/tmp/closures-cont-band-extension-analysis` and reads the roots `/tmp/closures-cont-band-analysis/unpacked` and `/tmp/closures-cont-band-extension-run`. Set `BAND_EXTRA_ANALYSIS`, `BAND_BASELINE_INPUT` and `BAND_EXTENSION_INPUT` to replace them. Use a fresh results directory when changing archives. The launcher retains earlier fits in hidden backup directories when explicitly refitting a tag. It regenerates `contrasts.tsv` after each successful fit. Missing geometries remain labelled as missing. Inspect `fits/TAG/acceptance.tsv` and the underlying diagnostics before interpreting any numbers.

## Per-geometry archives and replay

The launcher requires an accepted decision and four complete production markers matching seed, tag, branch, 17-digit parameters, burn and planned production length. The permitted production lengths are 2048, 3072 and 4096 per chain. A prior interrupted session is admissible if resumed to its frozen target. Missing or partial production, a pilot tag, mixed lengths and inconsistent checkpoints cannot be treated as a completed comparison. The preflight reads no observations until all four completion markers have been found. The C++ reader then checks every index and exactly the required number of rows. The raw rows and FFT streams are validated against the original contact and gradient identities and the stored multiplicities. An analysis failure is grounds to withhold the comparison, never to select a different start or rerun a physical sample.

The `pack` command requires a fit of the same completed geometry. It compares current raw-file hashes with that fit's manifest and verifies the extracted archive before retaining it. It writes the following files in `packages/` for each requested tag.

* `TAG.tar.xz` contains `selection/TAG.txt` and all four `production/TAG/cJ/` subdirectories, each holding only `parameters.txt`, `bins.tsv`, `orbit-counts.tsv`, `rows.tsv`, `bands.tsv`, `orbit.tsv`, `progress.log` and `complete.txt`.
* `TAG.files.sha256` authenticates the extracted files against the recording hashes. `TAG.sha256` checks both the archive and the file-level manifest. Check the trusted revision of the manifests before use.
* No pilot observations, timing chains, random states or restart images enter a data archive. Report the accepted parameters, pilot selection summary and stop decision separately when documenting acquisition. Do not mix the original package format, which predates the orbit stream, with this one.

For a replay, unpack the original archives into one directory and these extension archives into another one. Repeat for each available tag. For instance, starting at a directory with verified copies of the archive and its two manifests, use

~~~sh
tag=z4x10
dest=/path/to/unpacked-extension
mkdir -p "$dest"
sha256sum -c "$tag.sha256"
tar -xJf "$tag.tar.xz" -C "$dest"
manifest=$(realpath "$tag.files.sha256")
(cd "$dest" && sha256sum -c "$manifest")
~~~

Baseline archives extract directly to `TAG/cJ`. Extension archives extract to `production/TAG/cJ` with their selection record at the same root. Point the launcher at the two respective roots. Alternatively use the C++ program directly and give it the full geometry directory, without a trailing slash. Supply a **new** output subdirectory for each fit. The standalone command below illustrates the refinement comparison.

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic analyze-extra.cpp -o /tmp/band-extra
/tmp/band-extra grid > /tmp/extra-grid.tsv
mkdir -p /tmp/extra-fits
/tmp/band-extra fit /path/to/unpacked-baseline/z4x8 /tmp/extra-fits/z4x8
/tmp/band-extra fit /path/to/unpacked-extension/production/z4x10 /tmp/extra-fits/z4x10
/tmp/band-extra fit /path/to/unpacked-extension/production/z4x12 /tmp/extra-fits/z4x12
/tmp/band-extra combine /tmp/extra-fits > /tmp/extra-contrasts.tsv
~~~

## Geometry before measurements

Use $y=\xi\sqrt{\widehat k^2}$ with $\widehat k^2=4\sum_i\sin^2(k_i/2)$. P is $2\le y<4$, M is $\sqrt\xi\le y<2\sqrt\xi$ and U is $2\le\sqrt{\widehat k^2}<3$. The code counts signed modes by enumerating each absolute coordinate $0,\ldots,L/2$ and multiplying by two for each coordinate away from zero and Nyquist. It also recomputes all free sums $S_B=\sum_B(1+y^2)^{-2}$, treating values within $10^{-12}$ of a registered boundary as equal. Both U intersections are empty. The table is pure geometry.

| Tag | P | M | P and M | Orbit low | Tie | Orbit high |
|---|---:|---:|---:|---:|---:|---:|
| z4x8 | 224 | 808 | 168 | — | — | — |
| z4x10 | 224 | 1192 | 144 | 8272 | 1680 | 7398 |
| z4x12 | 224 | 1808 | 144 | 12208 | 2064 | 11142 |
| z4x6 | 224 | 440 | 200 | — | — | — |
| z6x6 | 1000 | 2448 | 928 | 6544 | 1584 | 5766 |

The grid command includes purely geometric orbit counts for baseline tags, but no orbit observation was saved there. In the extensions the sorted folded coordinates must satisfy $j_1+j_4=j_2+j_3=L/2$. Consequently $\widehat k^2=8$. We partition by $A_4=\sum_i[4\sin^2(\pi j_i/L)]^2/64$ below, at or above $3/8$, with ties within $10^{-12}$. The analysis independently validates counts, checks indices against every fourth saved interval and checks the sum of the three raw powers and projections against their enclosing off-axis lattice bin. The test is **high minus low per signed mode**, $R_{\rm high}/n_{\rm high}-R_{\rm low}/n_{\rm low}$. Different counts matter. Summed powers without division would give a spurious difference even under the null. The tie group is retained separately. The test detects orientation dependence in the specified UV subset. It does not characterize all momenta on the shell or assert anything about continuum rotations.

## Estimation and interpretation

The [baseline analysis](../ANALYSIS.md) gives the two matching equations and global angular integrations. The positive-field centre is retuned from all saved low-cost rows in each fit. Use these same bonds for all shifted responses on the FFT subset, always aligning each fourth observation to its block. Signed response sums $R_B$ are never clipped. Every reported jackknife error on a nonlinear function uses that function on the paired delete-block estimates. Central values use all production rows, without a bias correction.

* `grid.tsv` supplies counts and free weights including overlap and set differences. `info.tsv` records geometry, sampling parameters, raw lengths, transform errors and maxima of the matching and contact residuals over the full sample and block deletions. The matching residual tolerance is $10^{-9}$ on the sample equations. It does not describe uncertainty of the physical parameters.
* `summary.tsv` reports full values, standard errors for 256, 128 and 512 intervals and the leading 256-block bias diagnostic. `replicas.tsv` gives the paired estimates and omitted-block indices, and `covariance.tsv` covers the named contrasts including $H_P,H_M,H_U$. `shells.tsv` includes signed estimates at all three sources. `orbits.tsv` applies only to extension ensembles. Its per-mode residual compares to $\chi_T D/[(1+8\xi^2)(1+(1-D)8\xi^2)]$. The separate `orbit.high-low` tests any dependence on the kinetic eigenvalue alone, without requiring this propagator model. The reported normalized difference divides by $\chi_T D/(1+8\xi^2)^2$.
* `splits.tsv` reports separately refitted random versus aligned starts and early versus late halves. Quadrature of the half-sample errors is a diagnostic approximation for consecutive halves. `subsets.tsv` keeps separate-chain and nominal sampling-action values. `autocorrelation.tsv` uses the initial-positive-pair rule on energy, radius and fixed-action influences including the moving-band ratio, exact field slope and orbit difference. Time units reflect the four-interval FFT cadence. These estimates omit tuning derivatives. The block errors include them.
* `acceptance.tsv` evaluates the declared Kish fractions on all rows and on FFT rows. Below 0.50 at the centre, or below 0.30 at a displaced field, the corresponding claim is unresolved. The shifted-field flag requires the central thresholds as well. Counts of weak deletion replicates are exposed for sensitivity assessment. Kish fractions assess weight concentration, not Markov independence. `insufficient_overlap` in the comparison table retains the diagnostic value with a warning. A failed geometry must not be resampled or dropped to change a comparison.

For $H_B=R_B/S_B$, the registered logarithm is $B=\log(H_M/H_P)$. The primary step is $2(B_{12}-B_8)/\log(12/8)$. The held-out prediction uses $t=\log(10/8)/\log(12/8)$ and $(1-t)B_8+t B_{12}$, and the residual is observed minus predicted. The same calculation for $\log C$ is descriptive. All logarithms are withheld unless both arguments are positive and more than three primary standard errors above zero, and positive in all used delete-block estimates. The $M,P$ cross product at 12 and 8 remains available even when a log is withheld. Its standard error propagates the paired covariance of the two band means independently in each geometry to first order. Between-geometry differences and the interpolation residual combine independent-geometry errors in quadrature. Comparisons sharing a geometry cannot then be combined as independent.

The two-free-propagator prediction is summed separately over the actual nodes of each band, with common members counted in each. The same fitted D enters all of these sums in every replica. `B-Bsplit` is the difference of the two logarithms. `M_split_linear` keeps the signed residual $H_M-(H_M^{\rm split}/H_P^{\rm split})H_P$. The volume comparison is z6x6 minus z4x6, keeping the older z6x4 minus z4x4 comparison separate.

At the central action define $x=hs$, $y=x I_2(x)/I_1(x)$, $c=1-4y/x^2$, $c'=-4(x^2-4y-y^2)/x^2$. The derivative G is the difference between the U and P values of $\langle(c'+c(y-Y))X_B\rangle/\langle c X_B\rangle$. The subtracted centring term cancels. The registered comparison to zero is at z4x12. `G-lo` and `hi-G` are the correlated slacks of the symmetric finite-step bounds. The derivative uses the total-spin orientation integral. The bounds additionally use the stated cone and mode assumptions in the registration. The results are finite-resolution comparisons, with no extrapolation of three moving bins to a continuum law.
