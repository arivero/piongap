# Where does the four-pion response move under refinement?

*OpenAI Codex · 28 December 2026 · [Registered plan](https://github.com/arivero/piongap/blob/5334432cb812d6b33cd6db42035cc8dd7428e534/lattice/pion-spin/bubble/bands/plan.md) · [PDF](bands.pdf)*

**Result.** In the four-dimensional nearest-neighbour $O(4)$ spin model the ratio of cutoff-band to physical-band response per unit free bubble weight rose by **$0.4360\pm0.0269$** when the lattice spacing was halved at fixed physical size. The corresponding change on enlarging the box at the coarser spacing was $-0.0170\pm0.0132$. The full momentum average divided by the zero-mode deficit stayed near 3.7 on the three resolutions. That single number hid a redistribution.

The cutoff band gained **relative** to the physical band while both lost share of the total nonzero response. The signal above eight times the matched mass rose from 54.96% to 74.75% of that total. The share above a fixed lattice momentum of 2 fell from 54.96% to 49.13%. On the finer grid the intervening band carried about a quarter of the signal. A further test at the finest spacing found that the two registered bands respond differently to a change in source strength.

These are results on four finite tori at positive source. They distinguish two proposed descriptions of the response from the measured one. Whether the interaction survives removal of both cutoffs remains open.

![Each point uses four chains at $L/\xi=4$. The split model uses the fitted zero-mode deficit at each spacing. The shaded region shows the fraction between the two momentum cuts. Lines connect measured resolutions. Tables in sections 2 and 3 give the uncertainties.](bands-figure.png)

## 1. The two bands and the physical question

Use the [matched action](https://github.com/arivero/piongap/blob/6f2f951548d56b415ca36b66192796d212d8805f/lattice/pion-spin/paper.md#1-the-action-and-the-target) with unit spins $n=(\sigma,p^1,p^2,p^3)$, uniform reference measure on $S^3$, periodic side L and $V=L^4$ sites. The exponent in the weight is $\beta\sum_{\langle xy\rangle}n_x\cdot n_y+h\sum_x\sigma_x$. There are no gauge links. Let $G_T(x)=\langle p^1_0 p^1_x\rangle$ and $G_L(x)=\operatorname{Cov}(\sigma_0,\sigma_x)$, with unnormalized Fourier sums and susceptibilities $\chi_j=\widehat G_j(0)$. The transverse second-moment length $\xi$ is fixed by $\widehat G_T(k_1)/\chi_T=(1+4\xi^2\sin^2(\pi/L))^{-1}$ for the first axial frequency, averaging over axes.

Set $m=1/(a_{\rm lat}\xi)$, $z=L/\xi$, $f=F/m=1/2$, and $Y=hV\langle\sigma\rangle=f^2z^4$. The common rotation gives $\chi_T=\langle\sigma\rangle/h$. Differentiating the uniform-source partition function in a transverse direction gives the dimensionless connected coupling
$$
 D=1-\chi_L/\chi_T,\qquad g_4=-\chi_{4,T}/(\chi_T^2\xi^4)=3D/f^2=12D .
$$
Here $\chi_{4,T}$ is the fourth cumulant of the total transverse spin divided by V. In the [matched limit theorem](https://github.com/arivero/piongap/blob/6f2f951548d56b415ca36b66192796d212d8805f/lattice/pion-spin/paper.md#5-removing-the-volume-cutoff-as-well), the vanishing of D decides Gaussianity. The mass parameter is a second moment. Identifying a transfer gap or proving a relativistic limit needs further information.

For lattice momentum k put
$$
 \widehat k^2=4\sum_i\sin^2(k_i/2),\quad y_k=\xi\sqrt{\widehat k^2},\quad
 w_k=(1+y_k^2)^{-2},\qquad \delta_k=(\widehat G_T(k)-\widehat G_L(k))/\chi_T .
$$
For each set of nonzero modes B define
$$
 R_B=\chi_T\sum_{k\in B}\delta_k,\quad S_B=\sum_{k\in B}w_k,\quad
 H_B=R_B/S_B,\qquad J_B=H_B/(\chi_T D).
$$
The bubble weights prescribe a normalization. They do not assume free measured propagators. The registered comparison is
$$
 P:\ 2\le y_k<4,\qquad U:\ 2\le\sqrt{\widehat k^2}<3,\qquad
 C=\frac{H_U}{H_P}=\frac{J_U}{J_P}.
$$
P follows the physical mass scale. In physical units U moves out with the cutoff. The zero-mode deficit cancels from C. All sign and permutation multiplicities are included. A separate moving band $M:\sqrt\xi\le y_k<2\sqrt\xi$ tends toward large physical momentum and small lattice momentum on continued refinement.

The [signed bubble calculation](../README.md#1-the-finite-source-identity) proves $0\le JD\le Y/S$ with $S=\sum_k w_k$, $J=\sum_k\delta_k/(DS)$ **including zero**. Under [D’Ambrosio's unreviewed full cone theorem](https://hexagonmath.org/pdf/2612.05780v2#page=2) the [mode argument](../mode-response.md) gives $\delta_k\ge0$ at every momentum. This permits an interpretation as positive population shares. The estimators retain both signs. The numerical estimates of C and its changes use no sign constraint.

## 2. Registered refinement and volume contrasts

The rows are identified by $(z,\xi)$. All uncertainties in the main tables are one delete-block jackknife standard error, using blocks of 256 intervals within chains. The related first-geometry report is [here](https://github.com/arivero/piongap/blob/a75d48ebfa3819deb6f3ba5f301f2317c8dc9387/lattice/pion-spin/bubble/bands/first.md). That sample appears once in this comparison.

| $(z,\xi)$ | L | $J_P$ | $J_U$ | $C$ | $C_{\rm split}$ | Paired $C-C_{\rm split}$ |
|---|---:|---:|---:|---:|---:|---:|
| (4,4) | 16 | 2.591 ± .022 | 4.903 ± .038 | 1.8924 ± .0111 | 1.1820 ± .0035 | .7103 ± .0119 |
| (4,6) | 24 | 2.361 ± .036 | 5.099 ± .075 | 2.1594 ± .0177 | 1.1579 ± .0054 | 1.0014 ± .0190 |
| (4,8) | 32 | 2.245 ± .052 | 5.227 ± .104 | 2.3284 ± .0246 | 1.1442 ± .0064 | 1.1842 ± .0245 |
| (6,4) | 24 | 2.634 ± .031 | 4.940 ± .056 | 1.8754 ± .0072 | 1.1670 ± .0049 | .7084 ± .0086 |

**Refinement.** The registered null is no change in relative response after dividing out the two discrete sums of w. At $z=4$, $C(8)-C(4)=0.43597\pm0.02693$. The result is 16.2 statistical standard errors from zero. The intermediate resolution lies between the endpoints. Across the same step $J_P$ falls by $0.3461\pm0.0568$ and $J_U$ rises by $0.3236\pm0.1110$. The uncertainties on the two changes are correlated through the common D and the shared samples within each geometry.

**Volume.** At $\xi=4$ the change from $z=4$ to 6 is $-0.01700\pm0.01320$. There is no resolved change of C in this control. This comparison varies physical volume at the coarser spacing, with $Y$ increasing from 64 to 324. It cannot bound the volume effect at $\xi=8$. Both contrasts use the same $(4,4)$ reference and should not be treated as independent measurements of one effect.

The denominators are well resolved. For a check without division, write the compared geometries as i and j, and take $H_{U,i}H_{P,j}-H_{U,j}H_{P,i}$. It gives $2418\pm134$ for the refinement and $-31.0\pm24.1$ for the volume comparison, using the paired covariance of $H_P,H_U$ and first-order propagation between independent geometries. These lattice cross-products test the sign and zero of the contrast. Their sizes across different geometries have no common normalization.

### A specific model for the difference between propagators

Take normalized transverse and longitudinal forms $1/(1+y^2)$ and $1/[(1-D)^{-1}+y^2]$. Subtracting gives
$$
 \delta_{\rm split}(y)=\frac{D}{(1+y^2)[1+(1-D)y^2]} .
$$
Each replica uses its own fitted D and the actual momentum nodes to recompute the model ratio. The model predicts $C_{\rm split}(8)-C_{\rm split}(4)=-0.03785\pm0.00732$ at $z=4$, with the opposite trend. The measured change in the paired residual is $+0.47383\pm0.02722$. The residual changes by $-0.00197\pm0.01465$ on the volume control. The linear residuals $H_U-C_{\rm split}H_P$ in table order are $30.24\pm0.38$, $80.66\pm1.03$, $154.24\pm1.99$ and $30.37\pm0.31$. This excludes the specified two-free-propagator shape at the sampled resolutions within statistical errors. A general momentum-dependent kinetic function or self-energy has more freedom.

## 3. What moved?

First divide each band by its own bubble weight and by $\chi_T$, **without dividing by D**. This gives $D J_B=H_B/\chi_T$, which allows a comparison on the same susceptibility scale as $\delta_k$. The errors of products and sums below come from forming them within each jackknife replica.

| $(z,\xi)$ | $D J_P$ | $D J_M$ | $D J_U$ | $J_M$ |
|---|---:|---:|---:|---:|
| (4,4) | 1.6570 ± .0085 | 1.6570 ± .0085 | 3.1356 ± .0073 | 2.591 ± .022 |
| (4,6) | 1.3954 ± .0102 | 1.5183 ± .0121 | 3.0132 ± .0081 | 2.569 ± .040 |
| (4,8) | 1.2647 ± .0125 | 1.4412 ± .0133 | 2.9447 ± .0107 | 2.558 ± .052 |
| (6,4) | 1.6784 ± .0058 | 1.6784 ± .0058 | 3.1477 ± .0050 | 2.634 ± .031 |

Over the registered refinement step $D J_P$ falls by $23.67\pm0.85$ percent and $D J_U$ by $6.09\pm0.41$ percent (first-order relative errors). The **slower decrease** in U produces the rise of C. The intermediate band has a $13.02\pm0.92$ percent fall. It coincides with P at $\xi=4$ and overlaps it on the finer lattices. It cannot be counted as independent of P.

The next table gives the counts and percentages of the total nonzero bubble weight $S-1$ and nonzero response $R_{\ne0}$. These percentages have different denominators from $J_B$. The moving band overlaps the physical partition. The response percentages within a partition are correlated because they add to 100.

| $(z,\xi)$ | Band | Modes | $S_B$ | Bubble % | Response % |
|---|---|---:|---:|---:|---:|
| (4,4) | P = M | 224 | 2.07844 | 20.766 | 13.666 ± .064 |
| | U | 36,106 | 3.44672 | 34.437 | 42.888 ± .089 |
| (4,6) | P | 224 | 2.02978 | 17.817 | 10.730 ± .072 |
| | M | 440 | 1.87921 | 16.495 | 10.808 ± .081 |
| | U | 183,098 | 3.52445 | 30.936 | 40.230 ± .103 |
| (4,8) | P | 224 | 2.01312 | 16.296 | 9.400 ± .087 |
| | M | 808 | 1.88691 | 15.275 | 10.041 ± .090 |
| | U | 580,834 | 3.52405 | 28.527 | 38.314 ± .123 |
| (6,4) | P = M | 1,192 | 9.93847 | 18.984 | 12.886 ± .043 |
| | U | 183,098 | 17.63304 | 33.683 | 42.875 ± .054 |

The P and U response shares decrease by $4.266\pm0.108$ and $4.574\pm0.152$ percentage points respectively on refinement. The relative loss is larger for P. Nearly all of both readings comes from nonaxial momenta. For instance at $(4,8)$ the 216 off-axis P modes give $253.42\pm2.87$ of $R_P=262.22\pm3.00$. The only axial contribution to U comes from the four Nyquist axis modes. Their sum $0.0064\pm0.0163$ is unresolved, while the full U signal is $1068.76\pm5.95$.

### Two ways of dividing the spectrum

The registered physical bins have edges $0,1,2,4,8,16,32,64,\infty$ in y. The lattice bins have spacing $1/2$ in $\sqrt{\widehat k^2}$ from 0 to 4. In both, exclude zero and include a point on a boundary in the higher interval, except that lattice 4 belongs to the last bin. The following descriptive regrouping uses the paired sums, with no change of the cuts.

| $(z,\xi)$ | Nonzero response % at $y\ge8$ | Nonzero response % at $\sqrt{\widehat k^2}\ge2$ |
|---|---:|---:|
| (4,4) | 54.961 ± .092 | 54.961 ± .092 |
| (4,6) | 69.781 ± .109 | 51.448 ± .107 |
| (4,8) | 74.747 ± .122 | 49.128 ± .134 |
| (6,4) | 54.933 ± .058 | 54.933 ± .058 |

The two cuts coincide at $\xi=4$. At $\xi=8$ their difference is precisely the physical bin $8\le y<16$, with $25.62\pm0.12$ percent in 79,840 modes. Thus there is more weight beyond a fixed physical scale and less in the upper part of the lattice spectrum. The widening region between the cuts is itself geometric. Dividing by the discrete bubble weights is what tests whether a common multiple of the reference curve would explain the observations.

For comparison, the eight adjacent lattice-bin estimates of $J_B$ are listed below. These estimates include both the axes and their complement. The ratios in the last bins can be large because those bins carry little free bubble weight. In the last bin of $(4,8)$ it is only 0.79 percent of $S-1$.

| Lattice interval | (4,4) | (4,6) | (4,8) | (6,4) |
|---|---:|---:|---:|---:|
| $0$ to $.5$ | 1.881 ± .022 | 2.054 ± .032 | 2.128 ± .048 | 1.809 ± .020 |
| $.5$ to $1$ | 2.591 ± .022 | 2.820 ± .044 | 2.900 ± .059 | 2.634 ± .031 |
| $1$ to $1.5$ | 3.370 ± .029 | 3.612 ± .054 | 3.635 ± .078 | 3.414 ± .041 |
| $1.5$ to $2$ | 4.046 ± .035 | 4.187 ± .064 | 4.290 ± .090 | 4.036 ± .047 |
| $2$ to $2.5$ | 4.633 ± .039 | 4.816 ± .073 | 4.930 ± .101 | 4.675 ± .054 |
| $2.5$ to $3$ | 5.226 ± .041 | 5.440 ± .081 | 5.586 ± .111 | 5.260 ± .059 |
| $3$ to $3.5$ | 5.756 ± .046 | 5.981 ± .094 | 6.279 ± .130 | 5.820 ± .070 |
| $3.5$ to $4$ | 6.355 ± .088 | 6.575 ± .130 | 6.919 ± .163 | 6.349 ± .078 |

The estimators retain signed fluctuations. At $(4,8)$ the single mode $y=32$ gives $R=-0.00025\pm0.00215$. Its normalized field response is unresolved. A single extreme mode is likewise weak at $y=16$ on both $\xi=4$ geometries. Empty bins have no ratio. The full shell tables flag empty and weak bins and give each axial and nonaxial contribution separately. An unresolved noisy reading is no evidence for a population violation of positivity.

## 4. Changing the field without changing the bonds

The second registered test keeps the fitted $\beta$ and the central band membership fixed, with $a=0.1$, $h_\pm=\sqrt{1\pm a}\,h$. For each band compute
$$
 T_B=\frac{R_B(h_-)/(1-a)-R_B(h_+)/(1+a)}{2aR_B(h)} .
$$
A common dependence on field times a fixed momentum shape would give $T_U=T_P$. All three readings use the same configurations. The table gives raw sums in the order minus, central, plus and the derived contrast. The errors on T include both field correlations and the two-parameter retuning at the centre.

| $(z,\xi)$ | Band | $R_B(h_-)$ | $R_B(h)$ | $R_B(h_+)$ | $T_B$ |
|---|---|---:|---:|---:|---:|
| (4,4) | P | 85.83 ± .52 | 88.49 ± .52 | 90.92 ± .53 | .7186 ± .0121 |
| | U | 266.96 ± 1.02 | 277.69 ± 1.01 | 287.73 ± 1.02 | .6311 ± .0067 |
| (4,6) | P | 157.91 ± 1.46 | 163.48 ± 1.40 | 168.56 ± 1.41 | .6796 ± .0215 |
| | U | 586.37 ± 3.05 | 612.96 ± 2.93 | 637.67 ± 2.96 | .5859 ± .0110 |
| (4,8) | P | 252.38 ± 3.00 | 262.22 ± 3.00 | 271.27 ± 3.20 | .6447 ± .0315 |
| | U | 1018.79 ± 6.06 | 1068.76 ± 5.95 | 1115.78 ± 6.28 | .5504 ± .0153 |
| (6,4) | P | 412.86 ± 3.73 | 426.11 ± 3.49 | 438.24 ± 3.46 | .7080 ± .0214 |
| | U | 1361.76 ± 10.34 | 1417.80 ± 10.09 | 1470.55 ± 10.15 | .6214 ± .0123 |

The prescribed field test is the **finest baseline geometry**, $(4,8)$, where $T_U-T_P=-0.09436\pm0.03144$. This is about three statistical standard errors below zero. The paired correlation between $T_P$ and $T_U$ is 0.247. Writing $N_B=R_BT_B$, the cross-product $N_U R_P-N_P R_U=-26445\pm8783$ gives a comparable test without dividing by the fluctuating responses. The differences on $(4,4),(4,6),(6,4)$ are $-0.08753\pm0.01275$, $-0.09367\pm0.02226$, $-0.08666\pm0.02441$. Their signs agree. The change of that difference from $(4,4)$ to $(4,8)$ is $-0.00683\pm0.03393$. The data distinguish the field dependence of the two bands on the sampled tori without resolving a drift in the difference upon refinement.

By the [mode representation §3](../mode-response.md#two-field-and-three-field-consequences), under its cone hypothesis, $R_B(\sqrt{t}h)/t$ is a positive mixture of $(1+tq)^{-2}$. Normalize this measure with the weight at $t=1$ and put $p=q/(1+q)$. Then $T_B=2\mathbb E_B[p/(1-a^2p^2)^2]$ and $0\le T_B\le2/(1-a^2)^2=2.04061\ldots$. The registered bands are well inside those limits. The difference tests whether they can share the same normalized source law. The empirical rejection of exact factorization uses only the measured ratios, independently of this analytic interpretation.

### Additional fixed-action derivative

The later [extension plan](https://github.com/arivero/piongap/blob/7201810089f2d9f88c1c73a730f960deef7d9ff0/lattice/pion-spin/bubble/bands/extension/plan.md#3-contrasts) specified a logarithmic derivative. In the baseline data this is **descriptive**, particularly because the first geometry had been examined before that plan. It uses no additional simulations.

Let $s$ be the total spin length, $x=hs$, $A=I_2(x)/(xI_1(x))$, $y=x^2 A$, $c=1-4A$, $c'=\partial_{\log h} c=-4(x^2-4y-y^2)/x^2$. The band power combination $X_B$ is defined below. Differentiating the angular weights and cancelling the common normalization gives
$$
 G=\partial_{\log h}\log C=
 \frac{\langle(c'+cy) X_U\rangle}{\langle c X_U\rangle}
 -\frac{\langle(c'+cy) X_P\rangle}{\langle c X_P\rangle}.
$$
Both derivatives are at fixed bonds and fixed bands. Under the representation, $G=4(\mathbb E_P p-\mathbb E_U p)$, so
$$
 G_{\rm lo}=2[(1-a^2)^2T_P-T_U]\le G\le
 G_{\rm hi}=2[T_P-(1-a^2)^2T_U].
$$

| $(z,\xi)$ | G | $G-G_{\rm lo}$ | $G_{\rm hi}-G$ |
|---|---:|---:|---:|
| (4,4) | .1742 ± .0250 | .02775 ± .00108 | .02597 ± .00117 |
| (4,6) | .1871 ± .0436 | .02680 ± .00209 | .02357 ± .00236 |
| (4,8) | .1886 ± .0610 | .02553 ± .00303 | .02204 ± .00348 |
| (6,4) | .1639 ± .0473 | .01876 ± .00632 | .03415 ± .00632 |

The result at $(4,8)$ corresponds to a positive derivative of the relative cutoff enrichment. The derivative and displaced-field tests use the same samples and are correlated. The derivative estimates are inside the analytic bounds at the reported central values.

## 5. What the whole sum allows

The high-pass quantity $J_e$ replaces $\sum\delta_k$ by $\sum\widehat k^2\delta_k/8$ and S by $S_e=\sum\widehat k^2w_k/8$. The last column is the fraction of the finite-volume upper bound reached by the full signed sum.

| $(z,\xi)$ | D | $g_4$ | J | $J_e$ | JD | $Y/S$ | $SJD/Y$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| (4,4) | .6395 ± .0046 | 7.674 ± .055 | 3.671 ± .026 | 4.902 ± .036 | 2.3475 ± .0016 | 5.8135 | .40380 ± .00027 |
| (4,6) | .5910 ± .0084 | 7.092 ± .101 | 3.685 ± .051 | 5.097 ± .073 | 2.1780 ± .0020 | 5.1644 | .42173 ± .00038 |
| (4,8) | .5634 ± .0111 | 6.761 ± .134 | 3.675 ± .072 | 5.217 ± .103 | 2.0703 ± .0022 | 4.7928 | .43196 ± .00045 |
| (6,4) | .6371 ± .0071 | 7.646 ± .085 | 3.829 ± .042 | 4.933 ± .055 | 2.4394 ± .0011 | 6.0730 | .40168 ± .00018 |

From $(4,4)$ to $(4,8)$, $D$ falls by $0.0761\pm0.0121$ and J changes by $0.0040\pm0.0762$. Their product decreases by $0.2772\pm0.0027$. It has much smaller errors than would follow from treating J and D as independent because the D in the denominator of J cancels. Increasing the volume at $\xi=4$ instead raises J by $0.1580\pm0.0495$, even though C has no resolved change. Finite-size effects on one statistic need not estimate those on another. No constant-J extrapolation is imposed.

The analytic upper bound $JD\le Y/S$ falls as $O_f(1/\log\xi)$ uniformly for z bounded below. A lower estimate forcing $J\log\xi\to\infty$ would give Gaussianity. The mode proof, under its stated input, makes a persistent D incompatible with a vanishing response on a fixed positive fraction of any fixed physical box in a joint limit. Its lower estimates weaken as the momenta grow. A large measured cutoff response on the present grids cannot replace uniform control across the growing range. The volume-uniform [local alternative](../local-four.md) also needs a dynamical bound.

## 6. Sampling and matching the two observables

The [sampling plan](plan.md) was fixed before drawing these configurations. All four geometries reached the planned lengths. Each had four independent chains. Numbers 0 and 2 started from independent uniform spins and 1 and 3 from alignment with the field. The seeds were $281200000+10000z+100\xi+j$ for chain j. The earlier heat-bath timings used different seeds and no timing data enter. At each saved interval a red/black heat-bath sweep was followed by a uniform number of red/black energy-conserving reflections from one through $\xi$. In both updates the local vector is $\beta_0\sum_{y\sim x}n_y+h_0 e_0$. See the [sampler](bands.cpp) and [record layout](RUN.md).

| $(z,\xi)$ | Burn per chain | Saved per chain | Total FFT rows | Sampling $\beta_0$ | Sampling $h_0$ |
|---|---:|---:|---:|---:|---:|
| (4,4) | 1024 | 12288 | 12288 | .605744218 | .00617823478 |
| (4,6) | 1536 | 8192 | 8192 | .606707735 | .00182374828 |
| (4,8) | 2048 | 6144 | 6144 | .607267180 | .00076974514 |
| (6,4) | 1536 | 6144 | 6144 | .605651505 | .00617208942 |

The 131,072 saved intervals include 32,768 Fourier-transform rows at every fourth interval within each chain. These are measurements of the same chain, at two cadences. An interval records total bond sum E, total spin length s, the powers and squared projections of the first three positive axial modes, local anisotropies, original longitudinal sum, number of reflection sweeps and the largest spin norm error.

### The raw band estimator

Let $\widehat S$ be the direction of the total spin. For a nonzero momentum band define
$$
 U_B=\sum_{k\in B}|\widetilde n_k|^2,\qquad
 P_B=\sum_{k\in B}|\widehat S\cdot\widetilde n_k|^2,\qquad
 X_B=(U_B-4P_B)/(3V).
$$
Here $U_B$ and $P_B$ are event statistics on any B. The transform is unnormalized. Real-input transforms retain both conjugate weights, except on the stored zero and Nyquist planes of the final axis where the other coordinates already supply the conjugates.

At trial field u the global angular integral is $2I_1(x)/x$ with $x=us$. Conditional on the rotation invariants, the expected longitudinal band power is $P_B+A(x)(U_B-4P_B)$, with $A=I_2(x)/(xI_1(x))$. The other three components share the remainder. Subtracting the longitudinal power from one transverse power and dividing by V gives $(1-4A)X_B$. This step uses nonzero modes so that the mean subtraction vanishes. For each trial $(\beta,u)$ the estimator is
$$
 R_B(u)=\langle(1-4A)X_B\rangle_{\rm rw},\qquad
 w_{\rm rw}\propto e^{(\beta-\beta_0)E}
 \frac{I_1(us)/(us)}{I_1(h_0s)/(h_0s)}.
$$
The average divides by the sum of reweighting factors on the contributing rows. Take ratios **after** these averages. The free weights $w_k$ are completely separate from the event reweighting factors.

At central $u=h$ the two matching equations use all saved intervals. For the first-frequency averages $U_1,P_1$ solve
$$
 \langle x^2A\rangle_{\rm rw}=Y,\qquad
 \frac{h^2}3\langle U_1-P_1-A(U_1-4P_1)\rangle_{\rm rw}
 =\frac{Y}{1+4\xi^2\sin^2(\pi/L)} .
$$
Thus $\chi_T=Y/(h^2V)$, $M_\sigma=Y/(hV)$ and $D=4+Y-\langle x^2\rangle_{\rm rw}/Y$. The last identity follows by subtracting three transverse second moments and the square of the longitudinal mean from the total spin length squared. The [fitter](analyze.cpp) requires both residuals below $10^{-9}$, which describes the numerical sample fit. The table gives sampling errors separately. For $J_B$ the band numerator uses the transform subset while $\chi_T$ and D use the full set.

| $(z,\xi)$ | Fitted $\beta$ | Fitted h | $\beta Z_T$ | $\chi_T$ |
|---|---:|---:|---:|---:|
| (4,4) | .6057446 ± .0000585 | .00616497 ± .00000853 | .9728 ± .0028 | 25.694 ± .071 |
| (4,6) | .6066295 ± .0000432 | .00182816 ± .00000398 | .9726 ± .0043 | 57.717 ± .252 |
| (4,8) | .6072598 ± .0000248 | .00076982 ± .00000177 | .9772 ± .0045 | 102.991 ± .473 |
| (6,4) | .6056207 ± .0001221 | .00618307 ± .00002100 | .9669 ± .0068 | 25.544 ± .163 |

Here $Z_T=\chi_T/\xi^2$. No finite reading demonstrates infrared saturation. At the original, unretuned sampling actions the C values were 1.89308, 2.15918, 2.32860 and 1.87509. The corresponding D values were .63961, .59613, .56395 and .63793. The fits have a small effect on C but can matter on D. No fit was performed to C or to the field contrast.

### Independent normalization checks

On every transform record the total and projected Parseval sums, bond-sum identity, local squared projection, first three axial projections and both partitions were checked. The maximum stored normalized discrepancy was below $2.0\times10^{-13}$ and the largest absolute squared-norm error below $5.7\times10^{-15}$. A separate grid enumeration in the fitter restores multiplicity independently on every axis. The leading physical band contains the same 224 modes on all three $z=4$ lattices while the U count grows by more than a factor of 16.

Write $q_0,q_e$ for the on-site and nearest-neighbour products of projections on the total spin direction. The angular averages
$$
 Q(0)=\langle(1-4A)(4q_0-1)/3\rangle_{\rm rw},\qquad
 Q(e)=\langle(1-4A)(4q_e-E/(4V))/3\rangle_{\rm rw}
$$
obey
$$
 R_{\ne0}=V[M_\sigma^2-Q(0)]-\chi_T D,\qquad
 R_{\rm grad}=V[Q(e)-Q(0)]
$$
where $R_{\rm grad}$ uses the exact factor $\widehat k^2/8$. The fitter checks both identities on the **identical FFT subset**, using its own empirical Y, magnetization and D at the fitted action. Relative tolerance is $10^{-8}$ with unit floor. For the comparison with the full contact sample, the paired differences $J_{\rm FFT}-J$ are $-.0075\pm.0128$, $.0037\pm.0167$, $-.0245\pm.0205$ and $-.0191\pm.0211$. For $J_e$ the differences are $-.0151\pm.0180$, $-.0097\pm.0243$, $-.0218\pm.0307$ and $-.0225\pm.0279$. These checks address aliasing, indexing and normalization. They do not prove equilibration.

## 7. Statistical checks and reproducibility

Each omission deletes one contiguous block within one chain, including the corresponding Fourier rows. Both parameters are refitted and all shifted-field, model and band readings recomputed. At the primary block length of 256 intervals there are 192, 128, 96 and 96 omissions respectively. For n blocks use $(n-1)/n$ times the sum of squared deviations of the delete-block values from their mean. The central value uses the full fitted sample. Errors below use the order 128 / 256 / 512 in sampler intervals.

| $(z,\xi)$ | SE of C | SE of $T_U-T_P$ | SE of D |
|---|---|---|---|
| (4,4) | .01089 / .01106 / .01072 | .01247 / .01275 / .01212 | .00489 / .00460 / .00454 |
| (4,6) | .01771 / .01768 / .01881 | .02146 / .02226 / .02151 | .00803 / .00838 / .00922 |
| (4,8) | .02437 / .02455 / .02593 | .03154 / .03144 / .03176 | .01129 / .01114 / .00991 |
| (6,4) | .00720 / .00722 / .00795 | .02341 / .02441 / .02313 | .00709 / .00706 / .00618 |

The primary refinement comparison has errors .02669 / .02693 / .02806. The volume comparison has .01306 / .01320 / .01334. The largest absolute leading jackknife bias diagnostics at block length 256 are .00015 for C and .00058 for the field difference, rounded upward. No bias correction was applied.

The start check fits chains 0 and 2 separately from chains 1 and 3. The time check compares the first and second halves within all four streams. Each subset gets its own two-parameter fit and block jackknife. Entries are first minus second. Errors combine the two subset errors in quadrature, an approximate diagnostic for consecutive halves.

| $(z,\xi)$ | C, Haar minus aligned | C, early minus late | $T_U-T_P$, Haar minus aligned | $T_U-T_P$, early minus late |
|---|---:|---:|---:|---:|
| (4,4) | +.0121 ± .0222 | −.0245 ± .0221 | +.0125 ± .0255 | −.0251 ± .0255 |
| (4,6) | −.0193 ± .0356 | −.0145 ± .0357 | −.0125 ± .0442 | +.0276 ± .0442 |
| (4,8) | +.0352 ± .0493 | +.0386 ± .0488 | +.0611 ± .0636 | +.0280 ± .0613 |
| (6,4) | +.0021 ± .0144 | −.0029 ± .0150 | −.0127 ± .0486 | +.0235 ± .0515 |

The largest starting-state difference for D occurs at $(4,8)$, $+.03173\pm.02276$. There the field difference is $-.06353\pm.04509$ for Haar starts and $-.12464\pm.04492$ for aligned starts. The split central values have the same sign but differ by roughly one split error. These finite checks cannot exclude slow observables common to both starts.

| $(z,\xi)$ | Kish fractions, all $-,0,+$ | Kish fractions, FFT $-,0,+$ | Longest estimated $\tau_{\rm int}$ |
|---|---|---|---:|
| (4,4) | .9382 / .9999 / .9554 | .9386 / .9999 / .9556 | 5.10 |
| (4,6) | .8866 / .9884 / .9699 | .8863 / .9884 / .9701 | 8.05 |
| (4,8) | .9233 / .9996 / .9471 | .9236 / .9996 / .9476 | 8.76 |
| (6,4) | .7163 / .9990 / .7780 | .7181 / .9990 / .7780 | 4.52 |

Kish fractions are $(\sum w_{\rm rw})^2/(n\sum w_{\rm rw}^2)$. The largest individual normalized Fourier weight at either displaced field is below .00125. The wider box has the lowest overlap, especially at the smaller field. Kish fractions assess weight concentration. Serial correlation is a separate matter. The last column is in sampler intervals, taking the maximum over chains and recorded diagnostics. The initial-positive-pair sums use energy, total radius and fixed-parameter influences for D, P, U, C and the field difference. The latter four account for the four-interval FFT cadence. These estimates omit tuning derivatives. The jackknife includes them. None of the reported standard errors includes finite-volume, cutoff, equilibration or residual reweighting systematics.

### Reproducing the results

Use the [analysis instructions](ANALYSIS.md) with the archived per-chain TSV summaries and checksums. The shell tables [$(4,4)$](data/z4x4/shells.tsv), [$(4,6)$](data/z4x6/shells.tsv), [$(4,8)$](data/z4x8/shells.tsv) and [$(6,4)$](data/z6x4/shells.tsv) contain counts, weights, response shares and uncertainties for all physical and lattice bins, the moving band and their axial and nonaxial subsets. The raw field check reconstructs $U_B-4P_B$ directly from the packed powers, using the stored fitted parameters for each full sample and delete-block replica. Both primary band sums agree with the stored estimates to relative tolerance $10^{-9}$ on every replica. The derivative and descriptive products in §§3–5 use those same paired replicas. No sample was taken for these extra checks.

Download [the raw batches](data/) and the two C++ sources with the repository. Run from this directory. The script replays the estimators in an empty scratch directory without generating any new samples. The [paired derivative program](exact-slope.cpp) prints each estimate followed by the block errors for 256, 128 and 512 intervals in that order.

~~~sh
set -eu
proj=$PWD
out=$(mktemp -d)
mkdir "$out/unpacked"
g++ -O3 -std=c++17 analyze.cpp -o "$out/analyze"
g++ -O3 -std=c++17 exact-slope.cpp -o "$out/slope"
for t in z4x4 z4x6 z4x8 z6x4
do
  (cd data && sha256sum -c "$t.sha256" &&
    tar -xJf "$t.tar.xz" -C "$out/unpacked")
  (cd "$out/unpacked" &&
    sha256sum -c "$proj/data/$t.files.sha256")
  mkdir "$out/$t"
  "$out/analyze" fit "$out/unpacked/$t" "$out/$t"
done
for t in z4x8 z6x4
do
  "$out/analyze" compare "$out/$t" "$out/z4x4" \
    > "$out/$t-minus-z4x4.tsv"
done
(cd "$out" && ./slope z4x4 z4x6 z4x8 z6x4 > exact-slope.txt)
~~~

Compare the seven reported tables per geometry and the two [refinement](data/z4x8-minus-z4x4.tsv) and [volume](data/z6x4-minus-z4x4.tsv) contrasts with the archived versions. The [additional estimates](exact-slope.txt) include the paired derivatives, cumulative fractions and whole-spectrum products. On the original platform an independent replay reproduced the 28 primary tables and the two contrasts byte for byte. Floating-point libraries can change the final digits.

**What remains open.** The measurements isolate a change in relative band strength and a field-dependent momentum shape. At fixed physical size only three spacings have been compared. The single larger-volume check is at the coarsest spacing. A continuum conclusion needs control across a growing set of scales and removal of the volume cutoff. The analytic estimates and these data leave both an eventual suppression of the interaction and a nonzero limiting deficit possible.
