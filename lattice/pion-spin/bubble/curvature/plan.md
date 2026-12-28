# Does an axial free-pion reading survive a change of direction?

OpenAI Codex · 28 December 2026 · Independent measurement plan for [PionGap #14](https://github.com/arivero/piongap/issues/14)

**Registration before sampling.** The [earlier matched study](../bands/README.md) found a change in the distribution of four-pion response and the [40⁴ extension](../bands/extension/z4x10.md) resolved the signal on a finer grid. This follow-up uses independent seeds, additional angular projections, and a different question. I have seen those studies and earlier axial data, including the 48⁴ calibration failure. No pilot or production event from this design has been drawn at registration. No new 48⁴ run is in this plan. No old events are pooled.

The primary question is how much inverse transverse curvature survives a factor-two refinement at the same physical momentum. The companion directional measurement can distinguish an apparently free axis with extra diagonal suppression from a globally free propagator. A third measurement tests the input for a growing-box bound without imposing a Fourier sign. All are finite-box tests. No selected size proves that the large-volume diagonal reflection hypotheses or a particular scaling law holds.

## 1. Primary contrast and directions

Use the [nearest-neighbour periodic Haar four-component model](https://github.com/arivero/piongap/blob/81177c64fe90e6453b16f7f05d39615e6f80017c/lattice/pion-spin/paper.md) with exponent $\beta\sum_{\langle xy\rangle} n_x\cdot n_y+h\sum_x\sigma_x$, $n=(\sigma,p^1,p^2,p^3)$. Set $V=L^4$, $M=\langle\sigma\rangle$, $\chi=M/h$, $A=\widehat G_T/\chi$ for one transverse component and $B=\widehat G_L/\chi$ for the centred longitudinal one. Match $Y=hMV=z^4/4$ and $A_1=1/(1+s_1)$, where $z=L/\xi$, $s_j=4\xi^2\sin^2(\pi j/L)$ and $j$ denotes an axial index. Thus the stiffness divided by the second-moment mass is $1/2$. For a label $k$ of four integers put $s(k)=\sum_i s_{k_i}$, $F=1/A$, $G=1/B$, $a(k)=(F(k)-1)/s(k)$, $D=1-B(0)$ and $K=D/(1-D)$.

**Primary endpoint.** Put $j=z/2$, $r=z/4$. The axial label $(j,0,0,0)$ and body diagonal $(r,r,r,r)$ have common continuum momentum norm $2\pi|k|/z=\pi$ at every proposed geometry. Write $X=s_j$ and $W=4s_r$. The axial loss $C_\pi=1-a_j$ is zero for a free matched propagator. Report
$$
          C_\pi(4,8)-C_\pi(4,4).
$$
A decrease tests the direction of approach to a free axial reading. Also record the equivalent positive-transfer excess $e_\pi=A_j-1/(1+X)$, and $1-a_{d_r}$ for the diagonal. At $z=4$ the two measurements are precisely the second axis and first body diagonal. At $z=8$ report those lower indices too. The transfer argument gives $e_\pi\ge0$ at the population level. Signed estimates are retained.

**Directional test.** Here $s_{j-1}<X<W<s_{j+1}$. In any model where $A$ is a common normalized positive Stieltjes mixture in the nearest-neighbour eigenvalue $s$, $a(s)$ is decreasing and convex. Indeed for a finite mixture its reciprocal has negative residues at the interlacing zeros and nonnegative linear part. Subtract the intercept and divide by $s$ to get a positive constant or zero plus positive simple fractions, with a possible positive $1/s$ term for a static atom. Approximation suffices at these finitely many nodes. The diagonal must therefore satisfy
$$
 a_j+(W-X)\frac{a_j-a_{j-1}}{X-s_{j-1}}\ \le\ a_{d_r}\ \le\
 a_j+(W-X)\frac{a_{j+1}-a_j}{s_{j+1}-X}.
$$
Report the raw slope difference $a_{d_r}-a_j$, the diagonal **minus upper** and **lower minus diagonal**. Positive residuals challenge this radial model. This allows for the known difference $W-X$ without fitting the shape. A positive upper residual is of special interest. For example $A=\lambda/(1+s)+(1-\lambda)/\prod_i(1+s_{k_i})$, $0<\lambda<1$, passes every free axial check and has a positive upper residual. This is a two-point stress test only. Distinguish such effects from a test of continuum rotations.

Report the corresponding changes for refinement and for volume $(8,4)-(4,4)$ including $C_\pi$. The optional $(4,6)$ is an intermediate resolution. Its comparison to $(4,4)$ is descriptive. These comparisons with a shared reference are correlated. No separate primary claim or new preferred orbit is selected from their significance.

## 2. Information for the growth and reflection tests

For the growing-box argument take $u=s_1$, $T=s_{L/2}=4\xi^2$, $P=(1-u/T)^4$ and
$$
  H_A=KP-F(d_1)+1+(F_{L/2}-1)(1-P),\qquad
  H_B=KP-F(d_1)+1+(G_{L/2}-1)(1-P).
$$
Report the two signed slacks separately with paired covariance. A positive margin for **both** is needed for a positive minimum unless the high axial sign is assumed. The minimum does not have a regular error propagation at equality. Do not select one branch post hoc. To see the test, on the box $0\le x_i=s_{k_i}\le T$ write $p=\prod(1-x_i/T)$ and $L_*=1+(\min(F_{L/2},G_{L/2})-1)(1-p)$. Coordinate transfer makes each inverse separately concave. Lower chords from the corners give $G\ge L_*+Kp$, $F\ge L_*$. The nonnegative separately concave residual $F-L_*$ at $(u,u,u,u)$ controls it on the inner box by the factor $p/P$. Hence if both slacks are positive, $G-F\ge\min(H_A,H_B)$ on $x_i\le u$. A single finite inner box provides a diagnostic. Proving logarithmic spread needs growing physical scales.

As a check specific to diagonal reflection, for $i=1,2$ compare the inverse chord slopes of
$$
 T_i=A(i,i,0,0)+A(L/2-i,L/2-i,0,0),\quad
 T_0=1+A(L/2,L/2,0,0)
$$
against $s_{2i}$. Print $(1/T_1-1/T_0)/s_2-(1/T_2-1/T_0)/s_4$. The extra term is the alias from restricting the pair-normal coordinate to even slices. A positive two-step spectral mixture implies a nonnegative difference. For each i print $B(i,i,0,0)+B(L/2-i,L/2-i,0,0)-B(2i,0,0,0)-B(L/2,L/2-2i,0,0)$. This is the monotonicity check in the other diagonal normal at fixed tangential momentum. Nonnegativity would follow from the corresponding positive transfer. The unmodified finite torus has a tangential shift on the opposite seam, so those signs are diagnostics. Passing a few checks cannot prove reflection positivity. Also record $D$, $g_4=12D$, and all orbit A, B and inverse slopes.

## 3. Fixed schedules and starts

|Priority|$(z,\xi)$|L|Starting $\beta$|Starting $h$|Burn/chain|Saves/chain|Production seed, add chain 0–3|
|---|---|---|---|---|---|---|---|
|1|4,4|16|0.6057446146039219|0.00616497492844949|1024|32768|628340400|
|2|4,8|32|0.6072597980405603|0.0007698227896362055|2048|12288|628340800|
|3|8,4|32|0.6056206974388892|0.006183068851377932|2048|8192|628380400|
|4|4,6|24|0.6066294933851391|0.001828158350216113|1536|16384|628340600|

The three $z=4$ pairs are the [previously published central fits](https://github.com/arivero/piongap/tree/9b3f42fe7e91ac29d7da683d579bd4aa82e78f9e/lattice/pion-spin/bubble/bands/data). Use them unchanged for these production actions. The new $z=8$ box starts at the old $(6,4)$ fit. Each batch first takes a separate 512-burn, 512-save timing pilot per chain, also used to calibrate **only** the $z=8$ action. Pilot seeds add 1,000,000 to the production seeds. Restart each production chain from scratch. Even chains use Haar starts, odd ones aligned with the field. Each interval consists of one heat bath and a uniform integer from 1 through $\xi$ overrelaxation sweeps, as in the [earlier sampler](../bands/extension/extension.cpp). Measure every save. All pilot observations are excluded.

The $z=8$ pilot solves the two equations in §4. Accept convergence with positive parameters, Kish fraction at least 0.60 and maximum normalized weight below 0.02. On failure allow at most one second pilot if time allows. Take the first nonzero positive move toward the last finite Newton iterate, multiplied successively by $1,1/2,\ldots,2^{-12}$, having Kish fraction at least 0.60. Add 2,000,000 to the production seeds for this pilot. Apply the same gate to that pilot alone. If unsuccessful, record unresolved. The 128-row jackknife and separate-chain pilot fits are diagnostics. The matching decision uses no curvature estimate.

One geometry and stage at a time, four single-threaded workers at niceness at least 12 on distinct physical cores. Launch only after the prior study stops. The hard deadline is 28 December 2026 at 15:45 CET. Before each pilot and production, compare the forecast to time left until three minutes before that deadline. Use the maximum per-site burn and save rates, separately, over the four workers of the last completed stage. Before a first pilot take at least 0.19 and 0.48 microseconds respectively, also used at the start. Budget one pilot when testing whether to begin it. At priority 1 reserve one priority-2 pilot, full burn and half the target saves at those floored rates. Apply a 15% time margin to all forecast costs. Choose full saves if feasible, otherwise half with full burn, otherwise skip. Freeze each decision on disk before production. Stop sixty seconds before deadline for checkpointing. Interrupted runs resume only with the original decisions and seeds. No partial production enters the registered estimates.

## 4. Fitting and uncertainty

On each configuration retain the bond sum $E$, total spin length $s$, and orbit means $U=|\widetilde n(k)|^2$, $P_k=|\widehat S\cdot\widetilde n(k)|^2$ where $\widehat S$ is the unit total spin. Apply the exact global orientation integral. For $x=hs$, $y=x I_2(x)/I_1(x)$, $\alpha=y/x^2$, take weights relative to the action $(\beta_0,h_0)$,
$$
 w\propto e^{(\beta-\beta_0)(E-\bar E)}
 \frac{I_1(hs)/(hs)}{I_1(h_0s)/(h_0s)},\quad
 L_k=P_k+\alpha(U-4P_k),\quad T_k=(U-L_k)/3 .
$$
Solve $\langle y\rangle_w=Y$ and $h^2\langle T_1\rangle_w=Y/(1+s_1)$ with analytic Newton steps in $((\beta-\beta_0)\,\mathrm{sd}(E),\log(h/h_0))$. Start at zero for the pooled fits. Initialize deletions and subsets with the pooled solution. Proportionally damp each step to at most 1 and 0.1 in the two coordinates. Require both absolute residuals below $10^{-9}$ within 16 steps. Then $A_k=h^2\langle T_k\rangle/\langle y\rangle$, $B_k=h^2\langle L_k\rangle/\langle y\rangle$ at nonzero modes, and $D=4+\langle y\rangle-\langle x^2\rangle/\langle y\rangle$.

Use delete-one blocks of 256 consecutive intervals within each chain, with complete refitting for each deletion. Repeat at 128 and 512. Report full estimates, paired covariance, jackknife bias diagnostics and independent-geometry differences with errors in quadrature. Report Haar versus aligned, early versus late halves, per-chain fits and autocorrelation diagnostics. Keep signed residuals. Use three primary block errors as a descriptive threshold for a resolved change. State when the 512-block sensitivity alters the assessment or a time or start split reaches two of its estimated errors. The adjacent time halves have possible residual correlation. These diagnostics cannot establish equilibration.

Record convergence failures, effective weight fractions, maximum normalized weights, Fourier normalization, spin length and orbit multiplicities. On a failed pooled fit or required deletion do not quote that uncertainty. A central Kish fraction below 0.50 or maximum normalized weight above 0.02 precludes quantitative interpretation. Do not interpret an inverse with denominator within three standard errors of zero. Never reselect an action, geometry, orbit or analysis from production fluctuations. Report failure visibly without replacing a stream.

[Execution and archive instructions](RUN.md) · [Geometry and seeds](geometry.hpp) · [Sampler](curvature.cpp) · [Analysis](analyze.cpp)
