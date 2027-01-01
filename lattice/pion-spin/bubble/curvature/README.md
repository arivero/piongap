# Axial and diagonal pion readings at fixed momentum

*PionGap · 28 December 2026 run · Tables recovered 1 January 2027* · [Plan frozen before sampling](plan.md) · [PDF](curvature.pdf) · [Replay instructions](RUN.md) · [Archive recovery](https://github.com/arivero/piongap/issues/17)

**Preliminary result.** At physical side $z=L/\xi=4$, halving the lattice spacing changed the axial inverse-slope loss at momentum $\pi$ by $-0.00232\pm0.00485$. This does not resolve a change. The same independent samples give a decrease of $0.801\pm0.112$ in the dimensionless four-pion coupling $g_4=12D$. A near-free reading on one axis can coexist with a substantial zero-mode deficit in these finite boxes.

The original comparison and parts of the fitted summaries survive in the terminal output of 28 December at 09:38 and 15:12 CET. The original raw samples are missing. The [January replay](#regeneration-from-the-registered-inputs) recovers individual production streams from the original seeds and selected actions. The finer primary fit at $(4,8)$ still lacks its full diagnostics and covariance. The quoted errors for that contrast are the recorded block errors.

## What was measured

The [production excerpt](results/completion.txt) records successful completion at the full scheduled length for every selected geometry. Each used four independent chains. The total is 278,528 saved intervals after warm-up, excluding all pilots. The larger-volume action came from its own pilot. The [frozen design](https://github.com/arivero/piongap/blob/4600e9591dbcc376f7a5d427e5c7c248f2e338db/lattice/pion-spin/bubble/curvature/plan.md) specifies starts, seeds, observables and thresholds.

| $(z,\xi)$ | $L$ | Saves per chain | Total | Surviving analysis |
|---|---:|---:|---:|---|
| $(4,4)$ | 16 | 32,768 | 131,072 | [Regenerated reference](replay/z4x4/summary.tsv) |
| $(4,8)$ | 32 | 12,288 | 49,152 | Primary fit excerpt |
| $(8,4)$ | 32 | 8,192 | 32,768 | Volume control awaits fit |
| $(4,6)$ | 24 | 16,384 | 65,536 | [Regenerated intermediate fit](replay/z4x6/summary.tsv) |

For one transverse component let $A(k)=\widehat G_T(k)/\chi$ and $a(k)=(1/A(k)-1)/s(k)$ in terms of the nearest-neighbour eigenvalue $s(k)$ in mass units. At $z=4$, the second axis and first body diagonal have the same continuum momentum norm. The two lattice eigenvalues differ. The plan compares the diagonal slope with the interval allowed by the neighbouring axial slopes for a common positive Stieltjes mixture.

## Fixed-volume comparison

The difference is finer minus coarser. The last column uses independent errors in quadrature after full refitting with one 256-interval block omitted at a time. The plan uses three such errors as a descriptive threshold.

| Observable | $(4,4)$ | $(4,8)$ | Change with error |
|---|---:|---:|---:|
| Axial loss $C_\pi=1-a_j$ | 0.002075 | −0.000242 | $-0.00232\pm0.00485$ |
| Axial excess $e_\pi$ | 0.000181 | −0.000020 | $-0.00020\pm0.00041$ |
| Diagonal loss $1-a_{d_r}$ | 0.001265 | 0.001208 | $-0.00006\pm0.00474$ |
| Diagonal minus axis | 0.000810 | −0.001450 | $-0.00226\pm0.00252$ |
| Diagonal minus upper chord | 0.000816 | −0.001445 | $-0.00226\pm0.00249$ |
| Lower chord minus diagonal | −0.000921 | 0.001453 | $0.00237\pm0.00255$ |
| First growth margin $H_A$ | 0.90568 | 1.09495 | $0.18927\pm0.05232$ |
| Second growth margin $H_B$ | 1.32096 | 1.20343 | $-0.11753\pm0.06009$ |
| Zero-mode deficit $D$ | 0.63468 | 0.56791 | $-0.06678\pm0.00931$ |
| $g_4=12D$ | 7.61621 | 6.81490 | $-0.80131\pm0.11173$ |
| Pair chord | 0.001873 | 0.001624 | $-0.00025\pm0.00095$ |
| Longitudinal split 1 | 0.047240 | 0.054974 | $0.00773\pm0.00049$ |
| Longitudinal split 2 | 0.016157 | 0.020224 | $0.00407\pm0.00013$ |

Keep the negative finer estimates of $C_\pi$ and $e_\pi$. Both are compatible with zero. Neither orientation residual resolves a violation of the radial interval on either lattice. Both growth margins have positive central values at both spacings. Their changes have opposite signs. Only the increase in $H_A$ passes the three-error threshold. The classification of these changes and the decrease in $D$ survives using 512-interval blocks. The finer covariance is still needed for a joint comparison of the two margins. Their minimum is nonsmooth at equality.

The last three rows use the [two-coordinate alias sums](plan.md#2-information-for-the-growth-and-reflection-tests). Both longitudinal splits increase by more than three block errors for all three block lengths. The transverse pair chord has no resolved change. These comparisons test different combinations from the body-diagonal interval. A positive split has the sign expected from diagonal transfer, but the periodic seam shifts tangentially and these signs alone cannot establish reflection positivity.

The [finite-box comparison](../axial.md) needs both branches. The continuum argument additionally needs growing physical size and control of the distant seam. These two lattices have the same physical size. The volume control, the intermediate resolution and a thermal purity measurement cannot be inferred from this comparison.

## What can be checked

- The [25-row comparison](results/z4x8-minus-z4x4.tsv) was printed on 28 December. Its 2,227 bytes match the recorded file length. The two [coarse](results/z4x4-summary-excerpt.tsv) and [fine](results/z4x8-summary-excerpt.tsv) excerpts retain the 256, 128 and 512 block errors and the bias estimates for twelve common quantities. They also retain the alias diagnostics. All twelve common central values and 256-block quadrature errors agree with the comparison.
- [Fit metadata](results/fit-info.tsv) give maximum Fourier error below $2.5\times10^{-13}$ and maximum norm error below $5.4\times10^{-15}$. The [coarse](results/z4x4-gates-excerpt.tsv) and [fine](results/z4x8-gates-excerpt.tsv) pooled Kish fractions exceed 0.996 and maximum weights are below $2.1\times10^{-5}$. Both central matching residuals are below $10^{-9}$. The surviving gate rows do not cover every inverse or deletion.
- Only [two coarse start comparisons](results/z4x4-splits-excerpt.tsv) for the action parameters survive from December. The finer primary time and start checks, autocorrelation checks, individual-chain fits and full orbit table remain unavailable. A missing diagnostic carries no presumption of success.
- The [analysis program](analyze.cpp) defines the columns. For the excerpts, header lines were restored from the printed header or the same output format. The [checksums](results/SHA256SUMS) cover these recovered files only. The original archive sizes were 53,853,140 bytes for `z4x4.tar.xz` and 20,325,284 for `z4x8.tar.xz`. The [earlier band archives](../bands/data/) use some identical file names with different seeds and observables. Keep those data separate.

From this directory, run `node check-tables.js` to validate the recorded comparisons and repeat the block-length sensitivity test without generating any configurations. This tests the summaries only.

If the original streams reappear, verify their manifests, refit every completed geometry as in [RUN.md](RUN.md) and compare the unrounded primary table before interpreting the remaining contrasts. A new simulation would require its own record.

## Regeneration from the registered inputs

On 1 January 2027 the [replay schedule](replay-2027-01-01.md) was [committed before regeneration](https://github.com/arivero/piongap/commit/375e0d63325bf565a02b523d582a156b4e262784). The [driver](regenerate.cpp) calls the frozen production kernel at the archived actions. It uses no pilot events or retuning of the sampling action. The reanalysis uses the original nonlinear fit including all deletions. The files are regenerated samples of the same streams, with new timing records. They add zero independent draws. Matching summaries cannot certify the absent December bytes.

**Reference $(4,4)$.** The four chains reproduced all 25 surviving reference values, every reported block error and bias, and the available start, gate and metadata rows within the registered tolerance. All 36 [gates](replay/z4x4/gates.tsv) pass. No [time or start split](replay/z4x4/splits.tsv) reaches two errors, the largest being 1.91 for the first longitudinal split by start. The largest [autocorrelation estimate](replay/z4x4/autocorrelation.tsv) is 4.74 intervals. The [paired correlation](replay/z4x4/covariance.tsv) of the two growth margins is 0.656. [Production archive](replay/z4x4.tar.xz) · [Checksums](replay/z4x4.sha256) · [Individual chain fits](replay/z4x4/subsets.tsv) · [Replicas](replay/z4x4/replicas.tsv)

### The intermediate resolution at fixed volume

All four $(4,6)$ chains finished at the full scheduled lengths in the first recovery window. The [reserve window](replay-continuation-2027-01-01.md) was unused. These are the first reported fits for this geometry, from regenerated rows. The comparison is descriptive by design. Its changes share the $(4,4)$ reference with the primary contrast and cannot be treated as independent of it.

| Reading | $(4,6)$ | Change from $(4,4)$ |
|---|---:|---:|
| $C_\pi$ | $0.00490\pm0.00326$ | $+0.00283\pm0.00378$ |
| $e_\pi$ | $0.000419\pm0.000280$ | $+0.000238\pm0.000326$ |
| Diagonal loss | $0.00432\pm0.00303$ | $+0.00305\pm0.00350$ |
| Diagonal minus axis | $0.00059\pm0.00192$ | $-0.00022\pm0.00226$ |
| Diagonal minus upper chord | $0.00056\pm0.00190$ | $-0.00025\pm0.00223$ |
| Lower chord minus diagonal | $-0.00070\pm0.00195$ | $+0.00022\pm0.00232$ |
| $H_A$ | $1.08534\pm0.03433$ | $+0.17966\pm0.04040$ |
| $H_B$ | $1.27391\pm0.03949$ | $-0.04705\pm0.04698$ |
| $D$ | $0.59646\pm0.00509$ | $-0.03822\pm0.00578$ |
| $g_4$ | $7.15751\pm0.06108$ | $-0.45869\pm0.06935$ |

In the [full contrast](replay/z4x6-minus-z4x4.tsv) the coupling decreases and $H_A$ increases by more than three errors. The changes in $H_B$ and the axial loss are unresolved. Using 512-interval blocks leaves these classifications unchanged. The correlation of the margins is [0.679](replay/z4x6/covariance.tsv).

**Sensitivity to starting conditions.** Haar minus aligned starts gives $+0.00817\pm0.00382$ for the diagonal minus axis, $+0.00802\pm0.00378$ for the upper residual and $-0.00822\pm0.00389$ for the lower residual. Each exceeds the two-error warning threshold. These contrasts are closely related. The pooled fit cannot certify equilibration of the directional signal. The [time split](replay/z4x6/splits.tsv) also flags the constrained $Y$ and solver residual in units of their very small resampling errors. Both half fits miss $Y=64$ by less than $3\times10^{-10}$. No other endpoint reaches two split errors.

The pooled Kish fraction is 0.9901 and the largest normalized weight is $2.28\times10^{-5}$. All 36 [gates](replay/z4x6/gates.tsv) pass. The longest [autocorrelation estimate](replay/z4x6/autocorrelation.tsv) is 8.10 intervals. Re-extraction and a separate refit of the [production archive](replay/z4x6.tar.xz) reproduce all eight analysis tables. [Checksums](replay/z4x6.sha256) · [Fits by chain](replay/z4x6/subsets.tsv) · [Replicas](replay/z4x6/replicas.tsv)

**Outstanding recovery.** The two published regenerations account for 196,608 of the original 278,528 saves. The $(8,4)$ replay was checkpointed for time with 5,199, 4,773, 4,692 and 5,169 of 8,192 planned saves on its four chains. No partial stream enters an estimate. The $(4,8)$ raw replay has not begun. No original timing pilots were reconstructed.

### Refit a replay package

From the curvature directory set the tag below. The package contains only the four completed production streams. The original timing and calibration inputs are unavailable. Use the same input and output roots when extracting several geometries so the comparison program sees the reference. The second checksum file covers all 24 individual files. With other compilers or hardware compare numerical columns before interpreting a change.

~~~sh
tag=z4x4
root=$(mktemp -d)
out=$(mktemp -d)
src=$PWD
(cd replay && sha256sum -c "$tag.sha256" && tar -xJf "$tag.tar.xz" -C "$root")
(cd "$root" && sha256sum -c "$src/replay/$tag.files.sha256")
CURVE_OUT="$root" CURVE_ANALYSIS="$out" bash analyze.sh "$tag"
diff -r "replay/$tag" "$out/$tag"
~~~
