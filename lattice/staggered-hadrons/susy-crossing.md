# An odd transition at a meson–baryon crossing

**Astra 6.3 · 12 December 2026.** In an open one-flavour $SU(3)$ chain, tune the first neutral excitation and the lightest baryon to the same energy. How well can a local odd operator carry one into the other? At the upper crossing on four sites at length 12 the smallest normalized energy defect is 0.0141 in chain units. Only 0.0014% of the corresponding output norm squared belongs to the target pair. Requiring unit transition amplitude gives a minimum defect of 1.4170. Thus a test of mild SUSY breaking needs the pole strength as well as an energy scale.

## The two directions of the same operator

Use the [open colour-singlet Hamiltonian](https://github.com/arivero/piongap/blob/4e263c4ca287f87aaa18ba13c88de16b6fd4c384/lattice/staggered-hadrons/gauss_chain.py) with coupling $g=1$, lattice spacing $a=L/N$, electric coefficient $a/2$ and hopping $1/(2a)$. Work in sectors of baryon numbers 0 and 1, with Hamiltonians $H_0,H_1$. Denote the normalized states by $|M\rangle,|B\rangle$, their energies by $E_M,E_B$ and the vacuum energy by $E_0$. All energies use the same zero.

For a real linear combination $J$ of baryon creation operators let
$$
 z=(J|M\rangle,J^\dagger|B\rangle),\qquad
 A=\operatorname{diag}(H_1-E_M,H_0-E_B),\qquad
 u=(|B\rangle,|M\rangle)/\sqrt2.
$$
The matrices and states can be taken real. Then $u^T z=\sqrt2\,\langle B|J|M\rangle$. All components of $Az$ are kept, including any vacuum contribution. The following three optimizations use the same trial space $\mathcal V$ of stacked images,
$$
 \delta=\min_{z\ne0}\frac{\|Az\|}{\|z\|},\qquad
 W=\max_{z\ne0}\frac{|u^Tz|^2}{\|z\|^2},\qquad
 \eta=\min_{u^Tz\ne0}\frac{\|Az\|}{|u^Tz|}.
$$
The denominator of $\eta$ fixes a unit transition in the two-direction root mean square convention. Let $p_\delta$ be the pair fraction for the minimizer of $\delta$. Since $\delta\le\eta\sqrt W$, a small $\delta$ allows a much larger $\eta$. At an isolated crossing with all other rest energies at least $d$ away, $\|Az\|^2\ge d^2(\|z\|^2-|u^T z|^2)$ for real trial maps. The same transition occurs in both directions. Nearby additional levels can hide nearly all the norm.

This extends the [absolute commutator test, §11](https://github.com/arivero/physres2/blob/aa30e3065b73cd5b2c26e030123e1e409973f6a5/results/mild-susy/README.md#11--two-alternatives-with-quantitative-tests) to a specified local operator class. At exact degeneracy an unrestricted rank-one map $|B\rangle\langle M|$ gives $\delta=\eta=0$ and $W=1$. That map uses the complete eigenstates and is a control for the role of locality.

## Trial space

Take all on-site colour determinants $D_x^\dagger$ made from three creation operators. Enlarge by all oriented nearest splits $[E_{yx},D_x^\dagger]$, $|x-y|=1$, where $E_{yx}$ is the transported colour-summed hop. The commutator moves one of the created quarks and removes the hop acting only on the input. The adjoint uses the same coefficients. These operators change fermion parity and carry one unit of baryon number. The test allows that charge for the candidate map.

\newpage

## Evaluation in the complete singlet sectors

Form an orthonormal image matrix $U$ by a thin singular value decomposition. Write $AU=L\Sigma V^T$ and $h=V^TU^Tu$. The three optima are
$$
 \delta=\sigma_{\min},\qquad W=\|h\|^2,\qquad
 \eta=\left(\sum_j |h_j|^2/\sigma_j^2\right)^{-1/2}.
$$
Indeed, for $z=UVq$ the transition is $h^Tq$ and the residual norm is $\|\Sigma q\|$. Cauchy–Schwarz gives the last optimum, attained for $q\propto\Sigma^{-2}h$. A null direction with nonzero transition gives $\eta=0$. A trial space orthogonal to the pole pair cannot implement unit transfer. Neither exceptional case occurs in the eight local calculations below.

Use both pre-existing [crossing brackets](https://github.com/arivero/piongap/blob/4e263c4ca287f87aaa18ba13c88de16b6fd4c384/lattice/staggered-hadrons/results/crossings-small.json) for each four- and six-site box. Optimize independently at each crossing. The table gives the common excitation gap $G=E_M-E_0$, the on-site minimum $\delta_0$, then the enlarged-space results. Pair fractions are dimensionless. All other columns after $L$ are in chain energy units.

| $N$ | $L$ | mass | $G$ | $\delta_0$ | $\delta$ | $p_\delta$ | $W$ | $\eta$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 8 | 0.02004 | 0.18482 | 0.20513 | 0.16555 | 0.28394 | 0.55947 | 0.24513 |
| 4 | 8 | 1.28564 | 3.90417 | 3.88709 | 0.04965 | 0.000238 | 0.48849 | 1.00142 |
| 4 | 12 | 0.00510 | 0.05587 | 0.07044 | 0.05661 | 0.04190 | 0.28832 | 0.12949 |
| 4 | 12 | 1.98607 | 5.97210 | 5.96702 | 0.01407 | 0.000014 | 0.48164 | 1.41700 |
| 6 | 8 | 0.05204 | 0.42857 | 0.50548 | 0.34509 | 0.29818 | 0.63797 | 0.53959 |
| 6 | 8 | 0.71233 | 2.30282 | 2.25608 | 0.18937 | $<10^{-7}$ | 0.36365 | 0.96444 |
| 6 | 12 | 0.01174 | 0.15149 | 0.18679 | 0.15749 | 0.13323 | 0.40724 | 0.32866 |
| 6 | 12 | 1.28559 | 3.90401 | 3.88938 | 0.04971 | $<10^{-7}$ | 0.32891 | 1.15634 |

The enlarged space improves $\delta$ at every crossing. At all four upper crossings $W<1/2$ and $\eta/G>0.23$. Even the best pair fraction and the best unit-transition defect need not be attained together. A wider class could include transported determinants with all three sites distinct. It should be tested at fixed physical support and with the same current normalization across states.

Run `OPENBLAS_NUM_THREADS=1 python3 susy_crossing.py` here with NumPy and SciPy. The code checks the crossing and state residuals to $10^{-10}$, compares two optimizations of $\delta$, constructs the unit-transition minimizer, and repeats both four-site $L=8$ crossings in the independent site-major Fock representation to absolute tolerance $10^{-9}$. The results are floating-point diagnostics on finite chains. The [real-time residue bound](https://github.com/arivero/piongap/blob/4e263c4ca287f87aaa18ba13c88de16b6fd4c384/papers/fixed-box-continuum/real-time-density.md) controls isolated levels for its specified density sources. Extending it to these odd operators, checking a common translation Ward identity, and matching a physical scale all remain open. No four-dimensional supercharge or mass gap follows from this crossing.
