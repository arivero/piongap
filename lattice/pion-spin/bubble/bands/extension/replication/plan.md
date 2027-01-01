# A fresh test of the full response at forty sites per side

*1 January 2027 · [PionGap 18](https://github.com/arivero/piongap/issues/18) · Prospective registration, no new data taken*

The [first reading](../z4x10.md) was known before this design. It will be used to set precision and compared afterwards. It will not be pooled into the replication. The earlier twelve-spacing endpoint failed calibration and has no production estimate. The question here concerns a finite $40^4$ torus, not the limiting coupling.

## Freeze before any new sampling

Use the positive-source $O(4)$ measure and the transition algorithm of the [extension at commit d52d848](https://github.com/arivero/piongap/blob/d52d84852f5cf8b9859bc2db3f518c021ca98786/lattice/pion-spin/bubble/bands/extension/extension.cpp) with $z=4$, $\xi=10$, $Y=64$. Fix the original **sampling** action $\beta_0=0.60765457266942591$, $h_0=0.00039308659183748577$ before production. There is no retuning of this simulation action. Fit the two matching equations independently on the new observations.

Four chains, production seeds $701184000+j$, $j=0,1,2,3$, use even Haar and odd aligned starts. Each discards 2,048 intervals and then saves 20,480. One interval consists of a full heat bath and between one and ten overrelaxation sweeps with uniform integer count. Record the full contact estimators at every save and retain the every-fourth Fourier check. Preserve the seed descriptors, logs, restart states and raw data on persistent storage. The production tag must be distinct from the original output tree.

The pilot timing and previous measurements never enter the replicate. On a pause resume only from the same chain's synchronized checkpoint. A separate execution window is needed. It must allow full chains or a resumable partial run. Before launch verify that the build and analysis accept exactly these fresh seeds and lengths in a separate driver. The December launcher has an expired stop and its original validator accepts only the December descriptors. Neither is to be used unchanged for a new run.

## Primary statistic and gates

Use the [original matching and analysis](../ANALYSIS.md) with full delete-block refits within each chain at block lengths 128, 256 and 512. The 256-interval result is primary. Never choose a different block length on the basis of the effect. Require all four completions, converged matching and all central deletion fits, the original Fourier and contact identities and a central Kish fraction at least 0.50 on the full sample and its transform subset. Apply the original spin-norm and transform tolerances. Failure of an applicable gate precludes a quantitative claim. Report the failure without replacement, including a failure to meet the precision target of $\mathrm{SE}_{256}(D)<0.007$.

Write $B=JD$ here for the full weighted response, distinct from the moving-band logarithm. Freeze $j_0=3.6880496822666955$, $\sigma_0=0.01542498827008877$ from the seven earlier estimates in the [comparison script](../plateau.js). The primary contrast is $U=B-j_0D$, with
$$
 s_U^2=s_B^2+j_0^2s_D^2-2j_0\operatorname{Cov}(B,D)
                   +\sigma_0^2(D^2+s_D^2).
$$
Use the paired refitted covariance of the new sample. The final term accounts for independent historical uncertainty, including the product of the two variances. Publish $J,D,JD$ and the raw ratio contrast as secondary quantities even if the primary contrast is inconclusive.

A downward replication requires $U<-3s_U$ with the same sign and three-error conclusion at 512, and no Haar–aligned or first–second split of the new $U$ at two split errors. Use the same nonrandom coefficient $j_0$ in both members of each split and quadrature for the split errors, flagging the possible correlation of consecutive halves. A result within two errors of zero at both block lengths is compatible with the earlier plateau. Report all other outcomes as unresolved or, for a significant rise, as a change in the opposite direction. A finite plateau comparison alone cannot establish Gaussianity or an interacting continuum limit.
