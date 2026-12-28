# First completed geometry, z=4 and ξ=4

[Measurement plan](plan.md) · [Analysis](ANALYSIS.md) · [Raw records](data/z4x4.tar.xz) · [Checksums](data/z4x4.sha256) · [Estimates](data/z4x4/summary.tsv) · [Shells](data/z4x4/shells.tsv)

In the four-dimensional nearest-neighbour spin model at $Y=64$, the physical band P covers $2\leq \xi|\widehat k|<4$ and the cutoff band U covers $2\leq|\widehat k|<3$. Each response is the band sum of the transverse susceptibility minus the connected longitudinal susceptibility. Each weight is the band sum of the squared free lattice propagator in matched units.

**The cutoff band has more response per unit free bubble weight than the simple split model predicts.** The registered ratio $C=(R_U/S_U)/(R_P/S_P)$ is $1.89238\pm0.01106$. The matched two-propagator prediction is $1.18203\pm0.00349$. The paired difference is $0.71035\pm0.01187$. The linear residual $R_U/S_U-C_{\rm split}R_P/S_P=30.243\pm0.378$ confirms the distinction without dividing by the physical band response. This challenges the two-free-propagator ansatz at $L=16$. The single torus does not determine the continuum behavior, refinement contrast or volume dependence.

Four independent chains of 12,288 observations each after the registered 1,024 discarded intervals give 49,152 total rows and 12,288 transform rows. Sampling at $\beta_0=0.605744218$, $h_0=0.00617823478$, the match gives $\beta=0.6057446(585)$, $h=0.00616497(853)$ and $Y=64$. The 256-interval delete-block errors use all 192 omissions and refit both parameters in every replica. $D=0.63953(460)$, $J=3.6706(259)$ and $J_e=4.9021(363)$. The transform-minus-full matched differences are $-0.00752(1282)$ in J and $-0.01506(1798)$ in $J_e$. The independent contact identities on the identical transform subset agree within the analysis tolerance. Maximum stored transform error is $9.66\times10^{-14}$ or smaller.

| Band | Modes | Bubble share excluding zero | Response share excluding zero | $J_B$ | $T_B$ |
|---|---:|---:|---:|---:|---:|
| P | 224 | 0.20766 | 0.13666(64) | 2.5909(223) | 0.7186(121) |
| U | 36,106 | 0.34437 | 0.42888(89) | 4.9030(380) | 0.6311(67) |

The two source responses give $T_U-T_P=-0.08753\pm0.01275$ at unchanged matched bonds, including their $0.174$ correlation. The direct cross-product residual is $-2151\pm314$. This is a coarse-box field dependence. The plan reserves the primary field test for the finest common geometry. The moving band here coincides with P. The last occupied physical bin p5 contains only one Nyquist mode and has an unresolved response. No negative readings were clipped.

For blocks 128, 256, 512 the C errors are 0.01089, 0.01106, 0.01072. The corresponding field-contrast errors are 0.01247, 0.01275, 0.01212. For C the Haar-minus-aligned split is $+0.01208\pm0.02217$ and early-minus-late is $-0.02451\pm0.02214$. The same splits for $T_U-T_P$ give $+0.01250\pm0.02547$ and $-0.02507\pm0.02548$. Half-chain errors use quadrature as a diagnostic only. At the original sampling parameters the unretuned C is 1.89308. The 256-block jackknife bias diagnostic is $+0.000063$ for both C and the field contrast. The log ratio of weights was evaluated using the integrated global orientation. Transform Kish fractions for minus, central, plus are 0.9386, 0.9999, 0.9556. The maximum initial-positive-pair autocorrelation estimate is 5.10 intervals over the listed chain diagnostics. Both start and autocorrelation checks are finite-run diagnostics. They cannot certify equilibrium.

The completed geometry was analyzed in isolation. The exact raw TSV package with 20 files compressed to 8.8 MiB and checked on re-extraction. Archive SHA-256 d4f13bee9ad5f950f3e8d50e1a289917f26a9c8ed92036015d136f1e04b1a199.

## Reproducing the estimates

Run from this directory with a fresh scratch directory. The raw archive contains the per-chain measurements and diagnostics. The estimator regenerates every deletion replica. Compare the output with [the reported tables](data/z4x4/).

~~~sh
out=$(mktemp -d)
(cd data && sha256sum -c z4x4.sha256 && tar -xJf z4x4.tar.xz -C "$out")
(cd "$out" && sha256sum -c "$OLDPWD/data/z4x4.files.sha256")
g++ -O3 -std=c++17 analyze.cpp -o "$out/analyze"
mkdir "$out/results"
"$out/analyze" fit "$out/z4x4" "$out/results"
~~~
