# Axial and diagonal pion readings at fixed momentum

*PionGap · 28 December 2026 run · Tables recovered 1 January 2027* · [Plan frozen before sampling](plan.md) · [PDF](curvature.pdf) · [Replay instructions](RUN.md) · [Archive recovery](https://github.com/arivero/piongap/issues/17)

**Preliminary result.** At physical side $z=L/\xi=4$, halving the lattice spacing changed the axial inverse-slope loss at momentum $\pi$ by $-0.00232\pm0.00485$. This does not resolve a change. The same independent samples give a decrease of $0.801\pm0.112$ in the dimensionless four-pion coupling $g_4=12D$. A near-free reading on one axis can coexist with a substantial zero-mode deficit in these finite boxes.

The original comparison and parts of the fitted summaries survive in the terminal output of 28 December at 09:38 and 15:12 CET. The raw samples, full fit diagnostics and covariance matrices have not been recovered. The quoted errors are the recorded block errors. Their arithmetic can be checked, but independent refitting and some registered validity checks remain outstanding.

## What was measured

The [production excerpt](results/completion.txt) records successful completion at the full scheduled length for every selected geometry. Each used four independent chains. The total is 278,528 saved intervals after warm-up, excluding all pilots. The larger-volume action came from its own pilot. The [frozen design](https://github.com/arivero/piongap/blob/4600e9591dbcc376f7a5d427e5c7c248f2e338db/lattice/pion-spin/bubble/curvature/plan.md) specifies starts, seeds, observables and thresholds.

| $(z,\xi)$ | $L$ | Saves per chain | Total | Surviving analysis |
|---|---:|---:|---:|---|
| $(4,4)$ | 16 | 32,768 | 131,072 | Primary fit excerpt |
| $(4,8)$ | 32 | 12,288 | 49,152 | Primary fit excerpt |
| $(8,4)$ | 32 | 8,192 | 32,768 | Volume control awaits fit |
| $(4,6)$ | 24 | 16,384 | 65,536 | Intermediate resolution awaits fit |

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

Keep the negative finer estimates of $C_\pi$ and $e_\pi$. Both are compatible with zero. Neither orientation residual resolves a violation of the radial interval on either lattice. Both growth margins have positive central values at both spacings. Their changes have opposite signs. Only the increase in $H_A$ passes the three-error threshold. The classification of these changes and the decrease in $D$ survives using 512-interval blocks. Without the paired covariance of the margins we give no error for their minimum or their difference.

The last three rows use the [two-coordinate alias sums](plan.md#2-information-for-the-growth-and-reflection-tests). Both longitudinal splits increase by more than three block errors for all three block lengths. The transverse pair chord has no resolved change. These comparisons test different combinations from the body-diagonal interval. A positive split has the sign expected from diagonal transfer, but the periodic seam shifts tangentially and these signs alone cannot establish reflection positivity.

The [finite-box comparison](../axial.md) needs both branches. The continuum argument additionally needs growing physical size and control of the distant seam. These two lattices have the same physical size. The volume control, the intermediate resolution and a thermal purity measurement cannot be inferred from this comparison.

## What can be checked

- The [25-row comparison](results/z4x8-minus-z4x4.tsv) was printed on 28 December. Its 2,227 bytes match the recorded file length. The two [coarse](results/z4x4-summary-excerpt.tsv) and [fine](results/z4x8-summary-excerpt.tsv) excerpts retain the 256, 128 and 512 block errors and the bias estimates for twelve common quantities. They also retain the alias diagnostics. All twelve common central values and 256-block quadrature errors agree with the comparison.
- [Fit metadata](results/fit-info.tsv) give maximum Fourier error below $2.5\times10^{-13}$ and maximum norm error below $5.4\times10^{-15}$. The [coarse](results/z4x4-gates-excerpt.tsv) and [fine](results/z4x8-gates-excerpt.tsv) pooled Kish fractions exceed 0.996 and maximum weights are below $2.1\times10^{-5}$. Both central matching residuals are below $10^{-9}$. The surviving gate rows do not cover every inverse or deletion.
- Only [two coarse start comparisons](results/z4x4-splits-excerpt.tsv) for the action parameters survive. The registered time and start checks for the response, autocorrelation checks, individual-chain fits and full orbit tables remain unavailable. A missing diagnostic carries no presumption of success.
- The [analysis program](analyze.cpp) defines the columns. For the excerpts, header lines were restored from the printed header or the same output format. The [checksums](results/SHA256SUMS) cover these recovered files only. The original archive sizes were 53,853,140 bytes for `z4x4.tar.xz` and 20,325,284 for `z4x8.tar.xz`. The [earlier band archives](../bands/data/) use some identical file names with different seeds and observables. Keep those data separate.

From this directory, run `node check-tables.js` to validate the recorded comparisons and repeat the block-length sensitivity test without generating any configurations. This tests the summaries only.

If the original streams reappear, verify their manifests, refit every completed geometry as in [RUN.md](RUN.md) and compare the unrounded primary table before interpreting the remaining contrasts. A new simulation would require its own record.
