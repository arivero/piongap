# Refining the matched four-pion momentum scan

**Decision.** Prioritize two new spacings $z=4$, $\xi=10,12$. If the deadline permits, double-check physical volume at $z=6$, $\xi=6$ against the original $z=4$, $\xi=6$. The new information is the change between fixed physical momentum and momentum growing like $\sqrt\xi$ while remaining small in lattice units. A separate exact equal-Laplacian comparison can test whether even a general momentum-dependent response depending only on the nearest-neighbour kinetic eigenvalue is sufficient at cutoff momenta.

**Registration, 28 December 2026.** This plan was recorded before sampling the extension. No extension pilot or production chain had run at registration. The [original plan](https://github.com/arivero/piongap/blob/5334432cb812d6b33cd6db42035cc8dd7428e534/lattice/pion-spin/bubble/bands/plan.md) and its four primary geometries, assignments and contrasts stay unchanged. I have seen the completed $z=4,\xi=4$ values including $C=1.89238(1106)$ and its signed field difference. I used only progress timing from the running $\xi=8$ batch. Comparisons specified here are follow-ups. No extension row can replace a baseline row, and no new result may change the original primary endpoint.

## 1. Registered design and schedule

Retain the same nearest-neighbour four-component positive-source action, $f=F/m=1/2$, Fourier conventions and exact global orientation average as the original. Use four simultaneous serial processes at niceness at least 12 on distinct physical cores, one geometry at a time, after the original plan finishes. Use a separate extension source tree, binary, lock, pilot directories, production output and analysis directory. The working directories are `/tmp/closures-cont-band-extension-{src,run,analysis}`. Keep the old runner and outputs untouched. Preserve exact restarts and every complete production record. Do not mix pilots into production.

|Order|$z,\xi$|L|Y|Pilot starting $\beta,h$|Production burn per chain|Production saves per chain|Production seeds, j = 0,1,2,3|
|---|---|---:|---:|---|---:|---:|---|
|1|4,10|40|64|0.60747, 0.000395|2048|4096|281241000+j|
|2|4,12|48|64|0.60761, 0.0002285|2560|4096|281241200+j|
|3|6,6|36|324|0.606666735, 0.00182474858|2048|4096|281260600+j|

The first two $\beta$ values are rounded extrapolations linear in $\xi^{-2}$ from [archived F6,F8](https://github.com/arivero/piongap/blob/6f2f951548d56b415ca36b66192796d212d8805f/lattice/pion-spin/bubble/compare-fields.md#which-rows-enter). The field guess holds $h\xi^3$ near 0.395. The volume control starts at the old `volume-results.json` centre. Use Haar starts for even j, aligned starts for odd j, also in pilots. One heat bath plus a uniform number of overrelaxation sweeps from 1 through $\xi$ per interval. Measure low-cost rows every saved interval and all FFT summaries at indices 4,8,…, exactly as before. Run 4 × (512 burn + 512 saved) excluded tuning intervals per geometry. Pilot seeds are the production seeds plus 80,000,000. A second pilot, if required by the rule below, adds 81,000,000 instead. Start production afresh. With full targets each geometry has 16,384 production rows, 4,096 FFT measurements and 64 headline blocks across the four chains.

## 2. Excluded calibration, fixed before the first draws

For a pilot action $(\beta_0,h_0)$ let $E,s,U_1,P_1$ be each row's bond sum, total spin length, first Fourier power and its squared projection on the total spin. Reweight by
$$
 w\propto e^{(\beta-\beta_0)(E-\bar E)}
 \frac{I_1(hs)/(hs)}{I_1(h_0s)/(h_0s)} .
$$
Use all four chains together and the four disjoint starts as diagnostics. Put $x=hs$, $A=I_2(x)/(xI_1(x))$, $y=x^2 A$, $F=h^2[(U_1-P_1)-A(U_1-4P_1)]/3$. The target vector is
$$
 (\langle y\rangle,\langle F\rangle)
 =\left(Y,\frac{Y}{1+4\xi^2\sin^2(\pi/L)}\right).
$$
Use the existing C++ analytically differentiated Newton equations in $((\beta-\beta_0)\,\mathrm{sd}(E),\log(h/h_0))$, starting at zero. Each step is proportionally damped to at most 1 energy-standard-deviation unit and 0.1 in log field, at most 16 iterations to max absolute residual below $10^{-9}$. Refit on deletion of each 128-row pilot block to report tuning uncertainty. Select no parameters by the measured D or shell response.

Accept the first fit if converged with positive parameters, central Kish fraction at least 0.60 and maximum normalized weight below 0.02. Use the fitted pair to 17 significant digits as the fixed sampling action. If this fails, take one further excluded pilot only if timing allows. Recenter on the furthest point along the first Newton trajectory towards its candidate for which the pilot Kish fraction remains at least 0.60, using a factor $1,1/2,1/4,\ldots$ of the total displacement up to the last finite iterate, with a maximum of 12 halvings. If no finite nonzero direction is available, mark unresolved. Apply the same acceptance rule to the second pilot **by itself**, or stop that geometry as unresolved. Record both pilot summaries, selection and exact final parameters before production. An unstable pilot is evidence against an accurate centre, not grounds for selecting a favourable start. A pilot fit is only used for choosing simulation parameters.

Always solve the two matching equations again with all production low-cost rows and on each within-chain delete-block replicate. For each fitted replicate recompute every shell and both displaced fields at the same bonds. No reoptimization of shell edges or source ratios. Report weight overlap separately for all rows, FFT subsets and both displaced fields. Treat a central Kish fraction below 0.50 or a displaced fraction below 0.30 as insufficient for the corresponding quantitative claim. Report weaker readings with the caveat. Do not restart or discard production data for poor results.

## 3. Contrasts

Write $y_k=\xi\sqrt{\widehat k^2}$, $w_k=(1+y_k^2)^{-2}$, $S_B=\sum_B w_k$, $R_B=\sum_B(\widehat G_T-\widehat G_L)$ and $H_B=R_B/S_B$. These are unchanged from the baseline. For well-resolved central responses the ratios of H are independent of $\chi_T D$. Avoid logarithms when either input is unresolved. Retain all signed values.

**Primary extension measurement.** Keep $P: 2\le y_k<4$, $U: 2\le\sqrt{\widehat k^2}<3$, $M: \sqrt\xi\le y_k<2\sqrt\xi$. Measure
$$
 B_\xi=\log(H_M/H_P),\qquad
 b_{8,12}=\frac{2(B_{12}-B_8)}{\log(12/8)} .
$$
Test zero change in M relative to P. The factor two expresses the observed slope per logarithm of the moving momentum scale. The points at $\xi=8,10,12$ each use different discrete memberships. Print all counts, overlaps and free weights. This finite step has no assumed asymptotic power law. In particular P and M overlap at these resolutions, and only at $\xi\ge16$ do they become disjoint. Compute the full paired covariance, never independent errors within a geometry.

**A frozen intermediate prediction.** If the above log-ratio is affine in $\log\xi$ across these sizes, then $B_{10}=(1-t)B_8+t B_{12}$, $t=\log(10/8)/\log(12/8)$. Report the residual and its independent-geometry standard error, with the held-out coefficient fixed as written. Repeat descriptively for $\log C=\log(H_U/H_P)$. The primary extension uses M because the lattice frequency of U stays of order one. Report the no-log cross product $H_{M,12}H_{P,8}-H_{M,8}H_{P,12}$ as the alternative when any ratio denominator or numerator is within three standard errors of zero.

**Kinematic and volume controls.** Alongside B report $B_\xi-B^{\rm split}_\xi$ where the reference is the exact sum over the actual nodes of $D/[(1+y^2)(1+(1-D)y^2)]$ with D fitted jointly. This controls changing shell membership in the specific constant-splitting model. Also report $B_{z=6,\xi=6}-B_{z=4,\xi=6}$ and the analogous difference of C. Keep the primary baseline volume check at $\xi=4$ separate. A growth of C alone can arise from UV lattice distortions, even after dividing by $S_B$.

**Model-free field drift with no new rows.** For the same total length s and $x=hs$ define $c(x)=1-4A(x)$, $c'=d c/d\log h=-4(x^2-4y-y^2)/x^2$. With $X_B=(U_B-4P_B)/(3V)$ computed for each saved FFT record, the weight derivative is y. Consequently
$$
 \partial_{\log h}\log C=
 \frac{\langle(c'+cy) X_U\rangle}{\langle c X_U\rangle}
 -\frac{\langle(c'+cy) X_P\rangle}{\langle c X_P\rangle}.
$$
This identity differentiates the actual action at fixed bonds and fixed bands. It needs no Lee–Yang assumption, fitted propagator or field step. Recompute it inside the same jackknife and compare to zero at $\xi=12$. The common centring term cancels, and replacing y in both numerators by $y-Y$ is numerically preferable. Compare with the registered symmetric displaced-field estimator. Under the mode-response representation alone it must lie in the interval
$$
 2[(1-a^2)^2 T_P-T_U]\ \le\ \partial_{\log h}\log C\ \le\
 2[T_P-(1-a^2)^2 T_U],\qquad a=0.1 .
$$
Indeed $\partial_{\log h}\log R_B=2-4\mathbb E_B p$ and $T_B=2\mathbb E_B[p/(1-a^2p^2)^2]$. Estimate both slacks jointly. The same statistic can be computed without resampling on the four baseline geometries. Do not alter their registered primary tests.

## 4. A kinetic-eigenvalue control with two extra Fourier sums

In the extensions only, use the already computed transform to record two extra power/projection pairs plus a tie stratum. Fold the integer momentum labels into $[0,L/2]$, sort them as $j_1\le j_2\le j_3\le j_4$, and require $j_1+j_4=j_2+j_3=L/2$. This gives exactly $\widehat k^2=8$, since $4\sin^2\theta+4\cos^2\theta=4$ in each pair. The sorted rule avoids multiple counting, and use the original signed conjugate multiplicities. Define
$$
 A_4=\frac{\sum_i(4\sin^2(\pi j_i/L))^2}{64}.
$$
Split at $A_4=3/8$, with equal values within $10^{-12}$ saved as ties. For each side compute $R_B$ divided by its count. The difference must vanish in **any** model where $\widehat G_T-\widehat G_L$ depends only on the nearest-neighbour eigenvalue. This tests orientation dependence independently of the size of the splitting. It probes the lattice UV and is not a claim about continuum rotations. Retain the existing schema of `rows.tsv` and `bands.tsv`. Write the sidecar `orbit.tsv` with indices matching every FFT row and the three pairs, with counts and a separate committed byte offset for restart. If implementation proves impossible, mark this control deferred before sampling.

## 5. Precision, resources and stop discipline

Use 256-interval within-chain deletions in the primary report and 128/512 as sensitivity checks. Show random versus aligned and first versus second half, autocorrelation diagnostics, exact counts, tuning residuals, Kish overlap, and FFT-to-contact consistency on matched subsets. Geometry comparisons use independent samples. Priors on number of powers or slopes do not enter the jackknife. No continuum extrapolation based on three moving bins.

The original four concurrent $16^4$ chains took 157 s wall. The slowest initial $32^4$ chain used 0.164 microseconds per site in burn and about 0.24 microseconds per site in the first 384 saved intervals including FFT and checkpoints. Allow 0.32–0.45 microseconds per site for $40^4$ and $48^4$ until measured, and use 0.32 for $36^4$. At four workers each the projected wall times include one pilot per geometry.

| L | Sites per chain times intervals | At 0.32 microseconds | At 0.45 microseconds |
|---:|---:|---:|---:|
|40|18.35 billion|1.63 h|2.29 h|
|48|40.77 billion|3.62 h|5.10 h|
|36|12.04 billion|1.07 h|1.51 h|

At 0.32 the combined projection is 6.32 hours or 7.90 hours with a 25% contingency. At 0.45 the first two alone cost 7.39 hours before contingency. Thus the third geometry is genuinely optional. The allocation is four physical cores and less than 12 GiB of temporary storage. The $48^4$ batch needs approximately 3–4 GiB for four workers, plus about 650 MiB for their spin restarts and another 650 MiB transient at simultaneous checkpoint replacement. Use one geometry at a time. No FFT thread pool. Use independent pilot outputs and exact 17-digit saved summaries including both field displacements' sufficient statistics. Keep all original data and code.

**Time gate.** Stop all new production by 14:45 UTC on 28 December 2026, leaving at least 75 minutes before 17:00 CET for reporting. At each gate, use the slowest chain wall seconds per interval at the corresponding pilot, separated into burn and saved portions. Forecast unknown larger sizes with the slower of 0.32 microseconds per site and 1.25 times the most recent measured cost per site. Before the first pilot reserve time for both higher-priority rows and at least 25% contingency. After each pilot, launch a full target only if its projected time with that contingency fits before cutoff. Otherwise use the largest of 3072 or 2048 saves per chain that fits with the **same burn**, fixed in advance of the production draws. If neither fits, skip that row. Do not sacrifice $\xi=12$ for an unneeded increase in $\xi=10$ statistics. If an extra pilot would compromise the next priority, skip the uncertain geometry and record why. Attempt the volume control only after both refinements have finished or been labelled unresolved. No radius, seed or stopping choice may depend on the observed shell contrasts.
