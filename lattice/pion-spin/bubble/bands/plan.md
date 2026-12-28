# Where does the positive four-pion response sit?

**Sampling plan, 28 December 2026.** Run new independent four-dimensional nearest-neighbour chains at $z=4$, $Y=64$, $\xi=4,6,8$, adding $z=6$, $Y=324$, $\xi=4$ as a volume control. Record the full nonaxial response in momentum shells, including its response to a small source shift. The main question is whether the signal missing from the first axial modes is carried at fixed physical scales, through the intermediate range, or predominantly at lattice momenta. This plan covers only the four listed geometries. No samples were taken before its preparation.

## Why this adds information

At PionGap [6f2f951](https://github.com/arivero/piongap/tree/6f2f951548d56b415ca36b66192796d212d8805f/lattice/pion-spin/bubble), the previous ten columns in `refinement/refinement.npz` cover only three axial powers and projections plus two local anisotropies, energy and spin radius. The local measurements determine the sum and first lattice-Laplacian moment of the response, not its band distribution. The full $J$ was consistent with a constant near 3.7, while $J_e/J$ increased from 1.3364 to 1.4221 between $\xi=4$ and 8. The first three axial ratios alone cannot tell whether that increase is just cutoff geometry. The new [mode analysis](https://github.com/arivero/piongap/blob/6f2f951548d56b415ca36b66192796d212d8805f/lattice/pion-spin/bubble/mode-response.md) gives mode positivity and field transport under D’Ambrosio's unreviewed full cone theorem. Under this input the distribution is a positive one at population level. Its measured differences can still fluctuate below zero. Keep signed estimates without clipping.

## Registered contrasts

Use $y=\xi\sqrt{\widehat k^2}$, $\widehat k^2=4\sum_i\sin^2(k_i/2)$ and $w=(1+y^2)^{-2}$. Let $B$ be any set of nonzero modes, $R_B(h)=\sum_{k\in B}(\widehat G_T-\widehat G_L)$, $S_B=\sum_B w$, $D=1-\chi_L/\chi_T$, $J_B=R_B/(\chi_T D S_B)$. Include all sign and permutation multiplicities. Report the fractions of the nonzero sum $R_B/R_{k\ne0}$ and the corresponding bubble fractions $S_B/S_{k\ne0}$.

* **Primary contrast.** Use the physical band $P: 2\le y<4$ and cutoff band $U: 2\le\sqrt{\widehat k^2}<3$. On each geometry measure $C=(R_U/S_U)/(R_P/S_P)$, which cancels the noisy common deficit. Compare $C(8)-C(4)$ at $z=4$, with independent errors. The predeclared null is zero change of relative enrichment after removal of the actual discrete bubble weights. Compare $C(z=6)-C(z=4)$ at $\xi=4$ separately for finite-volume sensitivity. Use a linear contrast or Fieller interval if the denominator is poorly resolved.
* **Separation from simple kinematics.** Against a model with two free matched propagators and only a constant inverse splitting, the parameter-free prediction after the D fit is $\delta_{\rm split}(y)=D/[(1+y^2)(1+(1-D)y^2)]$. Form $C_{\rm split}$ by summing this curve on the actual modes. Compare $C-C_{\rm split}$ at each size as a paired residual. This is a test of the two-propagator ansatz, not all theories with a mass splitting. The published spacelike constraint already excludes such an ansatz if it survived with nonzero D in the relativistic joint limit.
* **New field test.** At fixed matched bonds reweight to $h_\pm=\sqrt{1\pm a}\,h$ with $a=0.1$. Keep the central shell memberships. The same records give
$$
 T_B=\frac{R_B(h_-)/(1-a)-R_B(h_+)/(1+a)}{2a R_B(h)} .
$$
By the positive mixture in the mode proof, $T_B$ averages $2p/(1-a^2p^2)^2$ over the band-specific source measure at the central field, $p=q/(1+q)\in[0,1]$. Therefore $0\le T_B\le2/(1-a^2)^2$. Test $T_U-T_P=0$ at the finest common geometry with the full within-chain covariance. A difference rejects factorization into a common field response times a momentum shape, even if the full J looks constant. A null result on one contrast cannot prove factorization.
* **Descriptive outputs.** Store nonoverlapping physical bands with edges $0,1,2,4,8,16,32,64,\infty$, separating the zero mode. Also store lattice bins with edges $0,1/2,1,3/2,2,5/2,3,7/2,4$ including the Nyquist endpoint. Keep a separate moving band $\sqrt\xi\le y<2\sqrt\xi$ that would move to high physical momentum but small lattice momentum on further refinement. Record each bin's axial and nonaxial parts, flag empty bins, with no further angular split in the primary archive.

## Measurement and stabilization

For a fresh C++ implementation, store a unit four-vector per site. Use a parity sweep of exact heat baths with local vector $\beta\sum_{y\sim x}n_y+h_0e_0$, followed by a state-independent random $1,\ldots,\max(3,\xi)$ parity overrelaxation sweeps. One independent serial chain per physical core. The published [source](https://github.com/arivero/piongap/blob/6f2f951548d56b415ca36b66192796d212d8805f/lattice/pion-spin/source.cpp) and [sampling scheme §12](https://github.com/arivero/piongap/blob/6f2f951548d56b415ca36b66192796d212d8805f/lattice/pion-spin/paper.md#12-increasing-the-physical-size-and-changing-the-sampler) specify the law. Do not invoke either old sampler. Use the fixed seeds $281200000+10000 z+100\xi+j$ for chains $j=0,1,2,3$. Alternate Haar and aligned starts.

At every saved interval record bond sum E, total spin length s, first three axial powers and projections and the two local anisotropies. At saved indices 4,8,12,… within each chain (one-based) also perform four real-to-complex transforms in original site order (not parity order). The installed single-thread FFTW runtime `libfftw3.so.3` is available without headers. A C++ translation unit can declare the public C ABI for `fftw_plan_dft_r2c`, `fftw_execute`, `fftw_destroy_plan`, link with `-l:libfftw3.so.3` and use the estimate flag 64. Use unnormalized transforms, count last-axis conjugate pairs twice except 0 and Nyquist, and retain only bin sums. An independent separable mixed-radix transform is also feasible. Parseval, the NN energy, the first axial modes, total power and onsite anisotropy control normalization and ordering. The zero mode must be excluded before computing a band.

For $\widetilde n_k=\sum_xe^{ikx}n_x$ and $\widehat S=S/|S|$, store $U_B=\sum_B|\widetilde n_k|^2$, $P_B=\sum_B|\widehat S\cdot\widetilde n_k|^2$. Global angular integration at trial field u gives, with $x=us$,
$$
 R_B(u)=\frac1{3V}\left\langle[1-4A(x)](U_B-4P_B)\right\rangle_w,
 \quad A(x)=I_2(x)/(xI_1(x)),\quad
 w\propto e^{(\beta-\beta_0)E}\frac{I_1(us)/(us)}{I_1(h_0s)/(h_0s)} .
$$
This avoids subtracting two separately fitted large powers. No ensemble Fourier means may be replaced by means of per-event ratios. At shifted fields do not retune. Use exact discrete $S_B$ once per geometry. In all delete-block replicas refit both central parameters from all cheap readings (target $hMV=Y$ and $A_1=(1+4\xi^2\sin^2(\pi/L))^{-1}$), then reweight matching FFT rows within each retained block. For contact cross-checks use the identical FFT subset. Report beta, h, Y, $D,J$, Kish fractions per field, direct errors, autocorrelation diagnostics, splits by starts and by time. Use 256-interval blocks for the headline and 128/512 alternatives. If tails, overlap or tuning fail, label the corresponding comparison unresolved. Never drop a chain for changing the outcome.

## Allocation and timing

Starting $\beta_0,h_0$ below are earlier finite-volume fit centres from [volume-results.json](https://github.com/arivero/piongap/blob/6f2f951548d56b415ca36b66192796d212d8805f/lattice/pion-spin/volume-results.json) at the same $(z,\xi)$. Four chains on each row. Numbers in the burn and production columns are **per chain**.

| $z,\xi$ | L | $\beta_0,h_0$ | burn | production | FFT rows total |
|---|---:|---|---:|---:|---:|
| 4,4 | 16 | 0.605744218, 0.00617823478 | 1024 | 12288 | 12288 |
| 4,6 | 24 | 0.606707735, 0.00182374828 | 1536 | 8192 | 8192 |
| 4,8 | 32 | 0.607267180, 0.00076974514 | 2048 | 6144 | 6144 |
| 6,4 | 24 | 0.605651505, 0.00617208942 | 1536 | 6144 | 6144 |

This costs about 61 billion site intervals including burn. The earlier [two-core plan](https://github.com/arivero/piongap/blob/6f2f951548d56b415ca36b66192796d212d8805f/lattice/pion-spin/bubble/refinement/plan.md) covered about 45.5 billion with similar updates but no FFT. The plan-to-archive timestamps suggest roughly 0.23 microseconds per site interval on that run, only a rough estimate. The current host reports an i9-11900, eight physical cores, 16 logical threads and 12 GiB free under /tmp at inspection. Allow 0.4–0.7 microseconds per site interval including diagnostics and FFT amortization. This gives 6.8–11.9 core hours or **3.4–5.9 hours on two cores, 1.7–3.0 on four** before setup, slowdown and analysis. Keep a restart checkpoint per chain, flush the summary records every 128 intervals, and run at most four low-priority serial chains simultaneously on one geometry at a time.


The clearest positive pilot result would separate a drift of the shell shape from reweighting by the free lattice density of states and determine whether the response to a small change of the longitudinal field is itself momentum dependent. A finite pilot can discriminate these mechanisms. Neither outcome by itself decides Gaussianity.

## Frozen execution details

The sampling parameters are the decimals in the table above. The fields shift only at analysis. Use lower-inclusive and upper-exclusive bins, excluding the zero mode and retaining the endpoint 4 in the final lattice bin. Handle equality to a bin boundary by rounding distances within $10^{-12}$ of it to that boundary. The primary contrast uses all modes in each band, including off-axis modes. Keep both FFT quadratures, with the conjugate multiplicities of a real transform. Use the same rule for all geometries.

| Order | $z,\xi$ | Production seeds in chain order | Starts |
|---:|---|---|---|
| 1 | 4,4 | 281240400–281240403 | Haar, aligned, Haar, aligned |
| 2 | 4,8 | 281240800–281240803 | Haar, aligned, Haar, aligned |
| 3 | 6,4 | 281260400–281260403 | Haar, aligned, Haar, aligned |
| 4 | 4,6 | 281240600–281240603 | Haar, aligned, Haar, aligned |

Use 64 excluded timing intervals for one Haar chain per geometry with chain-zero seed plus 90,000,000. Timing observations never enter the archive or fits. Assess wall time allowing a 25% contingency. Stop production by 15:45 CET on 28 December 2026, leaving time for analysis. On an interruption resume the same seeds and exact state from each committed checkpoint. If a target is incomplete, report the actual saved counts and keep all complete rows for the central estimate. Use only complete within-chain blocks for each jackknife and disclose partial blocks. Treat comparisons without all four starts or adequate block statistics as incomplete. Any additional geometry, different precision target or exploratory statistic requires separate identification.
