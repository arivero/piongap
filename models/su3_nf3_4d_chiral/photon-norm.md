# Testing the eta two-photon norm with independent lattice inputs

*1 January 2027* · [Calculation](photon-norm.js) · [PDF](photon-norm.pdf) · [PionGap 23](https://github.com/arivero/piongap/issues/23)

The one-angle anomaly model predicts a sum of squared amplitudes **2.59359** using lattice decay-constant ratios determined without two-photon widths. The corresponding PDG 2026 central value is **2.57235**. The residual is smaller than 0.49 standard errors for **every** positive semidefinite covariance with the stated marginal errors in linear propagation. A measurement of the actual covariance would sharpen the error bar but cannot change that compatibility conclusion at this order.

## An angle-free prediction

In the quark-flavour convention let the light current be $(\bar u\gamma_\mu\gamma_5 u+\bar d\gamma_\mu\gamma_5d)/\sqrt2$ and the strange current $\bar s\gamma_\mu\gamma_5s$. Normalize the pion current by the corresponding light difference. Use one orthogonal mixing angle, leading anomaly saturation, and no extra two-photon contact term. Relative to $\pi^0$ the two flavour charge traces are $5/3$ and $\sqrt2/3$. The amplitude vector is the rotation of $(5f_\pi/(3 f_\ell),\sqrt2 f_\pi/(3f_s))$. Write
$$
 x=f_\ell/f_\pi,\qquad y=f_s/f_K,\qquad k=f_K/f_\pi .
$$
The norm prediction and its observable are
$$
 T=\underbrace{\frac{25}{9 x^2}}_{U}+
   \underbrace{\frac{2}{9(yk)^2}}_{V},\qquad
 E=\sum_{P=\eta,\eta'}\underbrace{\frac{\Gamma_{P\gamma\gamma}}
 {\Gamma_{\pi^0\gamma\gamma}}\left(\frac{m_{\pi^0}}{m_P}\right)^3}_{a_P}.
$$
The equality $T=E$ tests the norm. It cannot determine the angle or the signs of the amplitudes. Two different current angles, singlet running, isospin and electromagnetic corrections, or additional transition operators need separate control for precision use. See [Feldmann, Kroll and Stech](https://arxiv.org/abs/hep-ph/9802409) and the [lattice width formulae, Eqs. (39)–(40)](https://arxiv.org/pdf/1710.07986#page=8).

## Inputs fixed before the comparison

The $N_f=2+1+1$ [ETMC analysis, Eqs. (50)–(51)](https://arxiv.org/pdf/2503.09895#page=17) gives $x=1.061(38)$ and $y=1.107(23)$ with the quoted total errors. We use its ratios of lattice quantities to retain the measured denominator fluctuations. The corresponding [ETMC isospin-symmetric determination, Eq. (83)](https://arxiv.org/pdf/2104.06747#page=31) gives $k=1.1995(44)$. These are determinations from hadron correlation functions. The photon widths under test do not set these three inputs. Shared ensembles and the scale calibration can correlate them. The analyses use slightly different pion tuning targets, 134.8 and 135.0 MeV. We use their published physical limits as supplied and do not assign an extra numerical error for that convention difference.

The two contributions are $U=2.46755$ and $V=0.12604$. With central $y,k$, the light ratio needed to reproduce the experimental central value is $5/(3\sqrt{E-V})=1.06560$. The limiting input for this test is $x$.

The [PDG neutral pion](https://pdg.lbl.gov/2026/listings/rpp2026-list-pi-zero.pdf) has mass $134.9768(5)$ MeV, mean life $8.43(13)\times10^{-17}$ s and branching fraction $0.98823(34)$. Use $\hbar=6.582119569\times10^{-19}$ keV s to obtain $\Gamma_{\pi^0\gamma\gamma}=\hbar B/\tau=0.00771607$ keV. Do not combine a direct PrimEx width a second time with the lifetime average.

| Particle | PDG mass (MeV) | Fitted two-photon width (keV) | Contribution |
|---|---:|---:|---:|
| [Eta](https://pdg.lbl.gov/2026/listings/rpp2026-list-eta.pdf#page=3) | $547.862(17)$ | $0.515(18)$ | 0.99810 |
| [Eta prime](https://pdg.lbl.gov/2026/listings/rpp2026-list-eta-prime-958.pdf#page=3) | $957.78(6)$ | $4.34(14)$ | 1.57425 |

## Propagating the shared normalization and all admissible covariances

For an input $p$ with reported uncertainty $\sigma_p$ put $s_p=\sigma_p/p$. At first order the signed one-standard-error contributions to $T$ are
$$
 c_T=(-2Us_x,-2Vs_y,-2Vs_k)=(-0.17675,-0.00524,-0.00092).
$$
Equivalently in dimensional inputs the differential is
$$
 dT=2T\,d\log f_\pi-2U\,d\log f_\ell-2V\,d\log f_s.
$$
This follows by substituting the logarithmic changes of $x,y,k$ before taking a variance. A common scale cancels, including the $f_K$ terms in $yk$. The shared $f_\pi$ enters both amplitudes coherently. Adding its error again to the fitted ratio would double count it.

For the data use a single pion normalization,
$$
 c_E=(E s_\tau,-E s_B,3E s_{m_\pi},-3a_\eta s_{m_\eta},
       -3a_{\eta'}s_{m_{\eta'}},a_\eta s_{\Gamma_\eta},a_{\eta'} s_{\Gamma_{\eta'}}).
$$
The residual $E-T$ has variance $c^T R c$ with $c=(c_E,-c_T)$ and joint correlation matrix $R$. The lattice publications do not supply joint replicas for these three ratio outputs. We can propagate that uncertainty without setting a correlation to zero. Put $S=\sum_i |c_i|$, $A=\max_i|c_i|$. Then
$$
 \boxed{\quad \max(2A-S,0)\le \sqrt{c^T R c}\le S .\quad}
$$
Indeed $R$ is a Gram matrix of unit vectors. Absorb the signs of the coefficients into the vectors. Their weighted sum has lengths $|c_i|$ for its summands. Align them for the upper extreme. For the lower extreme oppose the largest by all the others, or close the polygon when no side exceeds half the perimeter. These bounds are sharp given only the marginal errors. Actual fit constraints may narrow them.

| Quantity | Allowed standard error | Diagonal example |
|---|---:|---:|
| $T$ | 0.17059 to 0.18291 | 0.17683 |
| $E$ | 0 to 0.12664 | 0.07328 |
| $E-T$, independent data and lattice blocks | 0.17059 to 0.22247 | 0.19142 |
| $E-T$, arbitrary joint covariance | 0.04395 to 0.30955 | 0.19142 |

The measured residual is $-0.02124$. In the independent-block case it is at most 0.125 standard errors. Even the unrestricted minimum error gives only 0.484. These are first-order sensitivity statements treating quoted total errors as marginal standard deviations. They do not reconstruct an experimental likelihood or validate the one-angle approximation. As a nonlinear check the exact images of the separate one-error coordinate boxes are $[2.41994,2.78669]$ for $T$ and $[2.44710,2.70038]$ for $E$, by monotonicity. These are ranges, without a joint confidence level.

Using instead the direct PDG averages $0.516(18)$ and $4.28(19)$ keV gives $E=2.55253$. Even with unrestricted correlations this residual is below 1.58 linearized standard errors. The choice of widths matters well before the last reported digits.

## What changed from the earlier comparison

The archived Sakurai experiment used $f_q/f_\pi=1.07(2)$ and $f_s/f_\pi=1.34(6)$ from the phenomenological FKS comparison, with a pion width of $0.007714$ keV and $\eta,\eta'$ widths of $0.516,4.34$ keV. Its 300,000-draw summaries were $2.576(73)$ and $2.553(92)$. The corresponding central substitutions are $2.57498$ and $2.54998$. The original calculation averaged nonlinear ratios. Its light and strange inputs cannot serve as a width-independent test. The present comparison replaces both inputs and propagates the shared factors explicitly.

Run `node models/su3_nf3_4d_chiral/photon-norm.js` from the repository root for both PDG choices, the covariance extrema, finite differences of the gradients, the coordinate boxes and the earlier central substitutions.
