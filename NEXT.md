# Open questions in pion–quark equivalence

The [model comparison](models/README.md) records which observables and states match and which gap, if any, enters each argument. The central open question is how much of the equivalence survives a physical continuum limit with interactions.

## Does a four-dimensional nearest-neighbour pion interaction survive?

[When one axial reading forces a Gaussian pion field](lattice/pion-spin/bubble/axial.md) gives a sufficient growth condition for the physical box. Determine whether the matched axial excess vanishes on such a trajectory. At fixed physical size, use the [registered directional study](lattice/pion-spin/bubble/curvature/plan.md) to compare the second axial mode with the first body diagonal and to estimate both finite-box margins. The [recovered comparison](lattice/pion-spin/bubble/curvature/README.md) gives preliminary changes of $-0.00232\pm0.00485$ in $C_\pi$ and $-0.801\pm0.112$ in $g_4$ at $z=4$. The [coarse replay](lattice/pion-spin/bubble/curvature/replay/z4x4/summary.tsv) matches the December output. The [intermediate replay](lattice/pion-spin/bubble/curvature/README.md#the-intermediate-resolution-at-fixed-volume) gives $g_4=7.158\pm0.061$ at $\xi=6$. Recheck the directional dependence on starting conditions. [Recover the finer primary diagnostics](https://github.com/arivero/piongap/issues/17) and complete the larger-volume control before interpreting a volume effect. [PDF](lattice/pion-spin/bubble/axial.pdf)

[What an ordinary thermal trace tells us about diagonal pion reflections](lattice/pion-spin/bubble/seam.md) replaces the box growth condition with a thermal measurement. At unchanged bare couplings, compare the ordinary cube and the box with half its time circumference. Test whether $2\log Z_{1/2}-\log Z_L=o(L/\xi)$ along a joint limit where the [extra axial excess](lattice/pion-spin/bubble/axial.md#1-the-observables-and-the-main-theorem) vanishes. The [magnetization integral](lattice/pion-spin/bubble/seam.md#5-a-field-path-implementation-and-what-the-extra-axial-mode-misses) gives an alternative measurement. [PDF](lattice/pion-spin/bubble/seam.pdf)

The [moving-band study](lattice/pion-spin/bubble/bands/extension/README.md) resolved no change in the band ratios across the registered volume step at $\xi=6$. Test whether the excess over the two-free-propagator model survives at finer spacings. A new measurement of the refinement slope would need a separate calibration design with adequate weight overlap. Keep the [four earlier scans](lattice/pion-spin/bubble/bands/README.md) and their primary contrasts unchanged. [PDF](lattice/pion-spin/bubble/bands/extension/extension.pdf)

[Four-pion response at every momentum](lattice/pion-spin/bubble/mode-response.md) derives a nonnegative difference at every momentum from the replayed four-component Lee–Yang theorem. A surviving interaction must give a signal on almost every mode in each fixed physical momentum box in the joint limit. Unconditional control across a growing logarithmic range remains open. [PDF](lattice/pion-spin/bubble/mode-response.pdf) · [Six archived ensembles](lattice/pion-spin/bubble/compare-fields.md)

Use the [local four-pion test](lattice/pion-spin/bubble/local-four.md) to compare the susceptibility deficit with a connected correlation on a finite region at the same matched parameters. Keep the error from removing nearly coincident points separate from the error from truncating the fourth leg. A uniform bound on the separated measurement would test the proposed logarithmic decay as the box grows.

The [spacelike test](lattice/pion-spin/bubble/README.md) bounds a signed average of the longitudinal and transverse response by $O(1/\log\xi)$ on the matched tori. Control the ratio $J$ of this average to the susceptibility deficit, measured near 3.7 on the first three sizes at $z=4$. [Repeat the single $\xi=10$ measurement](https://github.com/arivero/piongap/issues/18) of $J=3.41\pm0.08$ with independent chains. The [registered repeat](lattice/pion-spin/bubble/bands/extension/replication/plan.md) uses five times the statistics and tests $JD-j_0D$ with the paired covariance. A lower bound uniform in refinement would force Gaussianity. For a relativistic limit with a proposed positive deficit, test the required crossover of the longitudinal propagator above the matched free curve using equation (5).

On the [matched action](lattice/pion-spin/paper.md#5-removing-the-volume-cutoff-as-well), keep the transverse second-moment mass $m$ and the stiffness $F^2$ fixed. The difference $1-\chi_L/\chi_T$ tests every limiting pion field for Gaussianity. In the growing-box limit a strictly positive deficit forces an interaction on separated supports. A bound tending to zero forces Gaussianity. Determine which occurs for four components. One possible first step is to bound the cumulative spectral weights in Section 6 or to extend the [positive longer-bond estimates](papers/pion-range/paper.md#appendix-a-how-much-can-the-bonds-be-shortened) to shorter interaction ranges.

For the gap, the needed estimate is a positive exponential moment of the limiting transverse time displacement in (B9). A bound at the cutoff that is uniform in physical units would pass to the limit. Test the order of the volume and spacing limits explicitly. The current [two-sampler data](lattice/pion-spin/) keep the physical side at two, four or six correlation lengths within a refinement series.

## Can an energy-density estimate give the pure Yang–Mills gap?

The [energy-density threshold theorem](papers/energy-density-gap/paper.md) makes a positive rate of the total $T_{44}$ correlator equivalent to positivity of the full physical gap. Use its matched bounded representatives at a fixed positive time padding. Subtract a translate by a fixed physical step. Test the slow configuration-space spectral weight in (18), first at fixed approximation level. The [Wilson calculation](papers/ym-gap/paper.md) gives an overlap and link-gradient test that could reject a proposed constant and an alternative using conditional prediction on alternating slices. The estimate must hold after removing the cutoff at fixed physical period and growing that period on the admitted sequence. A calculation for the stress trace alone cannot replace this test.

[Exact heat baths](papers/ym-gap/paper.md#9-exact-conditional-updates-on-links-and-overlapping-blocks) provide a second generator for the same matched increment. Compare unit-rate links at threshold $c_{\rm h}a^2$ with overlapping two-cell-wide regions at a fixed threshold. First estimate the sum of conditional variances along the evolved increment in (38). Keep the exterior means in the estimate. A large variance at auxiliary time zero can hide a slow tail. Use the disjoint Gaussian interface as a negative control and the exact overlapping gap (40) as a positive one. The [research handoff](https://github.com/arivero/ym-gap/blob/main/HANDOFF.md) sets out the comparison.

For the [gluino path](papers/ym-gap/gluino-decoupling.md), estimate the subtracted mixed susceptibility on the small source square before using the real-mass response. Use both time periods at the same coupling. Track the cost of the adjoint plaquette if taking the improved endpoint.

## Can renormalized pion products recover a gluonic observable?

The [Wilson Hamiltonian result](papers/pion-algebra/paper.md) uses arbitrary products of local pseudoscalars, first time derivatives and on-site commutators. At fixed spacing these recover much more than pion poles. The proof gives no uniform cost for those operations under refinement. In the six-flavour theory start with the actual renormalized off-diagonal sources and their adjoints. Compare one smooth, vacuum-subtracted scalar glue operator at positive physical time with products of pion sources at separated points.

At fixed physical box and excitation cutoff, bound the squared distance of that glue vector from the pion span using its norm, mixed correlations and the pion Gram matrix on the **same** measure. Track the coefficients and smearing widths under refinement. A surviving distance after optimizing a specified class of products would rule out that class. A vanishing distance with convergent coefficients would recover one new operator. Extending the estimate to a total family and then growing the volume would test neutral equivalence. For gap transfer alone, prioritize the total energy density. [Corollary 4](papers/energy-density-gap/paper.md#6-what-a-pion-theory-would-have-to-recover) asks for detection of its low-energy spectral support in every open subinterval. The [two-dimensional longitudinal reconstruction](papers/longitudinal-pion/paper.md) gives a worked example of recovering a missing field by local products.

The [separated-pair result for issue 15](papers/energy-density-gap/pion-pair.md) localizes the missing comparison to the band below twice the pion-space gap. With the local translation identity and covariance, equality of the total and projected energy-density edges truncated at $E_*$ suffices. Look for an independent lower bound on the visible edge and test the full-density ratio in §4 for hidden weight. A positive mixed test in §3 certifies visibility in a chosen interval. The two measurements use the same phase and stress normalization.

The [angular shear test](papers/energy-density-gap/pion-shear.md) · [PDF](papers/energy-density-gap/pion-shear.pdf) uses a single external stress insertion. The exact angular moment against shear is at least the density weight in every rotation-invariant window. Try to bound the remainder in (3) for the symmetrized pion pair against this same spectral window. The leading six-flavour coefficient is $3/17$ in the stated short-distance approximation. The free Wilson calculation tests the pair normalization and illustrates the need to keep the separation resolved during refinement.

For the [local spin-two filter](papers/energy-density-gap/spin-window.md), measure the trace and energy density together at one spatial point. In two-flavour QCD without electromagnetism, test whether the spin-two fraction of the ninth time moment approaches $1/18$ as the pion mass decreases. Estimate the joint covariance and missing time tails of the moments with powers $11,13,15,17$ before testing the predicted slope of their weighted combination. This chiral test leaves the six-flavour coverage question open.

For [a prescribed invariant-mass band](papers/energy-density-gap/pion-band.md), control the short-time part of the ninth spin-two moment and check for poles or cuts below the two-pion threshold in the crossed form factor. With an independent upper bound on the moment, choose the outgoing packet before comparing its overlap with the predicted minimum. This tests the stable-pion scattering channel and leaves possible lighter hidden stress open.

For [two independent neutral stress probes](papers/energy-density-gap/neutral-force.md), compare the three static interactions, including the mixed one, with the shear and trace correlators on the same ensembles. Use identical spatial profiles and a reference separation to extract the two radial dependences. In two-flavour QCD, test whether removing scalar exchange changes the leading two-pion potential from $e^{-2m_\pi R}/R^{5/2}$ to $e^{-2m_\pi R}/R^{9/2}$ when both threshold amplitudes are nonzero and no lighter channels contribute.

## What happens when the singlet and pion interact?

Use the [two-flavour Schwinger calculation](papers/schwinger-pions/paper.md) as the zero-Dirac-mass calibration. With the sum current gauged, turn on equal light Dirac masses and compare a symmetry-preserving deformation with a small mass difference. Test the neutral one-pion density, the centered spatial pair and the singlet on the same interval. Locate the first failure of the one-field description by both a state count and a mixed matrix element. The gap of the whole system and the first allowed singlet contribution are distinct observables already at zero Dirac mass.

## Can a physical two-pion interaction be predicted after the other channels are included?

The [maximal-isospin calculation](papers/two-pion-energy/paper.md) determines the two-pair shift in a number-conserving theory. On a single link, tuning the central electric cost reverses its sign without closing the vacuum gap. The [two-flavour Wilson calculation](models/su2_nf2_4d_wilson/fiveplet.md) gives the isoscalar pion and diquark pair matrix at fixed positions and short times. To extract scattering data, project total momentum, include relative momenta and vary the spatial volume in the singlet and traceless representations. The single-orbital determinant at maximal isospin and the Dirac scalar diquark at zero isospin have different quantum numbers. Use three colours as a control with a separately measured baryon threshold. Test a prediction for the shift in a second volume after fixing the one-particle dispersion and the coupled amplitudes in the first. A surviving negative finite-box shift alone does not establish a bound state.

## Supporting calculations

[Issue 1](https://github.com/arivero/piongap/issues/1) supplied certified finite-chain comparisons. [Issue 6](https://github.com/arivero/piongap/issues/6) delivered a chiral prediction, precision budget and ensemble specification. No pure-QCD ensemble measurement was made. These projects support the equivalence tests above.

## 1. Resolve the first light mesons and an interior baryon

Start with the [three-source theorem](papers/fixed-box-continuum/density-response.md)
at $gL=8$. It supplies the first-order amplitude of the previously
invisible neutral state. Compute the quadratic energy splitting of
the two grade-two branches and bound the range of $m/g$ in which
the three-source projection stays invertible. Compare the signed
density response against the two vacuum readings before assigning
a spectral line. Quantify the mesh error when the third column is
normalized by a factor growing as $1/|m|$.

The [unit-coupling sweep](papers/fixed-box-continuum/unit-coupling-box-sweep.md)
now gives $0.907<\Delta_1<4.725$ and at least 47 positive excitations
below $7.4$ at $L=8$, $m=2$. Bound the opposite side of the count
and match a source Gram matrix on the same interacting band. The
finite-coupling secant already falls below $2.045$ at $g^2=0.01$.
A lower bound on the secant would help delimit the useful range of (16).

The [quadratic band correction](papers/heavy-meson-band-count/paper.md#9-the-first-correction-lowers-every-energy-in-the-band) predicts a downward shift uniformly in volume at fixed $0<t^2/(mK)<2/3$. Measure the splitting of the nearest-bond mixing term separately from the wall term. The fixed-mass continuum refinement leaves this regime.

At length eight the [new trial bound](lattice/staggered-hadrons/radius-moments.md#six-finer-meshes-require-both-more-states-and-more-columns) gives at least 40 positive levels at fourteen sites and 78 at twenty-four. At fourteen sites [triality bounds the count above by 45](lattice/staggered-hadrons/radius-moments.md#an-upper-count-from-triality-at-fourteen-sites). Sharpen this interval and test the 48-column three-bond span. At twenty-four sites the one-link deficit is still at least 32. The dimension argument alone cannot persist under unlimited refinement.

For the bulk comparison, retain the [registered masses, wall controls
and momentum budget](lattice/staggered-hadrons/light-chain.md#a-registered-test-for-the-bulk-regime).
A compressed ground-state lower bound and an independent excited-level
count must replace full-sector enumeration. Test them first against the
[24 known settings](lattice/staggered-hadrons/results/light-chain.json).
The sine-Gordon ratio and both mass exponents still need certified
interior energies after cutoff removal and volume growth. Only the
first two breathers lie below the limiting two-meson threshold.

## 2. Carry one-time measurements to lower energies

For [the static inelastic strength](papers/fixed-box-continuum/bulk-density.md#10-static-inelastic-strength-and-a-single-fixed-probe), take the box limit at each fixed profile before increasing the time integral. At $g=1$ test separately at $m=2$ and $1/4$ whether $R W^+_{f_R}$ is unbounded as $R$ grows. Such a divergence forces a common density edge of zero, observable with a single fixed compact probe. Boundedness alone does not give a gap.

The [bulk estimate](papers/fixed-box-continuum/bulk-density.md) controls
a positive band and many directions at fixed physical support. The
next discriminating result would be a lower bound for a **specified
low meson**, followed by control of every direction below a specified
threshold. The current proof takes the continuum limit in each box
first. A simultaneous mesh and volume bound would also help.

The [local interval formula](papers/fixed-box-continuum/local-density.md)
concerns the closure of continuum smeared sources. Bound the number
and coefficient norms of actual finite-mesh probes needed at a chosen
width and tolerance. Test whether more singular mesh-dependent
observables improve the density-only optimum. For baryons, optimize
the leading constant in the [logarithmic diameter](papers/fixed-box-continuum/baryon-resolution.md)
and determine what physical range suffices for the
[massive orbital rotation](papers/fixed-box-continuum/massive-determinant.md).

## 3. Test the one-slice criterion on pure Wilson theory

[Navstokgap issue 18](https://github.com/arivero/navstokgap/issues/18)
concerns a different measure and dimension. A concrete test on the
same periodic rows uses the [three-time inequality](papers/fixed-box-continuum/single-slice-density.md#1-three-times-suffice-for-a-certificate).
For a centered unit-variance spatial-link function seek a uniform
positive lower bound for $(C(0)-C(a))/a$ and a uniform upper bound
for $(C(0)-2C(a)+C(2a))/a^2$. Examine spatial flow at fixed physical
radius and the loss when dropping the distant seam. The alternative
[Perron-subtracted trace test](https://github.com/arivero/navstokgap/blob/3de1043f29617e979a60f9e7198524262d46d971/notes/mass-gap-obligations-lattice.md#a-one-slice-source-from-a-thermal-trace-bound)
remains open. A surviving band alone cannot give a mass gap.

## 4. Separate the odd charge from the full stress tensor

The [interval supercurrent](papers/fixed-box-continuum/charge-supercurrent.md)
passes the density and baryon tests and fails on the electric energy.
For [DualSM](https://github.com/arivero/dualsm/blob/9543548db3ee01c8923d498f6a528551c00a1210/papers/paper-3-emergent-susy-lattice/FERMION-WARD.md)
the open four-dimensional test is one common renormalized current
acting on a gauge and a matter spectator in the six-plus-adjoint
theory. The [extended-charge restrictions](papers/charged-supercurrents/paper.md)
use separate hypotheses. The zero-temperature polarization comparison
needs control of the contact difference in a continuum-first limit.

For the [baryon mass test](papers/charged-supercurrents/baryon-breaking.md), fix a UV reference and subtract the measured motion of the light quark masses. Use the nucleon to predict both strange responses with (17). Independently measure the regular current divergence before interpreting the decay bounds.

For the doubled harmonic in [complementary colour minors](papers/fixed-box-continuum/complementary-minors.md),
check the normalization of the four-fermion perturbation, marginal
radius drift and boundary charge before interpreting the proposed
kink-to-baryon coefficient. The [microscopic quartic test](papers/fixed-box-continuum/charge-descent.md#the-microscopic-quartic-gives-a-distinguishable-current) finds a first-order obstruction on the free ultraviolet ray. Remove the auxiliary grade projection on
interacting two-site insertions if possible.

## 5. Confront the three-flavour predictions with a measurement

The [eta two-photon norm](models/su3_nf3_4d_chiral/photon-norm.md) gives $2.59359$ from an independent lattice calibration and $2.57235$ from fitted widths. The covariance range settles compatibility at current precision. A stronger test needs improved $f_\ell/f_\pi$ and control of the two-angle and isospin corrections.

An independent test of the [two neutral source predictions](models/su3_nf3_4d_chiral/two-source.md) needs the vector and axial Ward ratios on a physical point fixed independently of either candidate. Preserve the joint covariance with $m_u/m_d$ and match the prescription for switching off electromagnetism.

Measure the pilot covariance of the [two-box axial and mass contrasts](models/su3_nf3_4d_chiral/axial-volumes.md)
before committing to the [three-volume test](models/su3_nf3_4d_chiral/positive-volumes.md).
Keep the $1:4:9$ mass ray and disconnected contractions. Bound the
remaining chiral terms after scale projection. The
[anomalous two-pole and spacelike tests](models/su3_nf3_4d_chiral/anomalous-residues.md)
use infinite volume before the chiral limit and require independently
normalized vector currents and signed amplitudes.
