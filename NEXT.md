# Open research questions after 12 December 2026

The GitHub issue queue was empty at the end of this session. The two
closed studies have different exit conditions. [Issue 1](https://github.com/arivero/piongap/issues/1)
was narrowed by certified finite-chain comparisons. [Issue 6](https://github.com/arivero/piongap/issues/6)
delivered a chiral prediction, precision budget and ensemble specification.
No pure-QCD ensemble measurement was made. These questions remain open,
in suggested order of priority.

## 1. Resolve the first light mesons and an interior baryon

Start with the [three-source theorem](papers/fixed-box-continuum/density-response.md)
at $gL=8$. It supplies the first-order amplitude of the previously
invisible neutral state. Compute the quadratic energy splitting of
the two grade-two branches and bound the range of $m/g$ in which
the three-source projection stays invertible. Compare the signed
density response against the two vacuum readings before assigning
a spectral line. Quantify the mesh error when the third column is
normalized by a factor growing as $1/|m|$.

For the bulk comparison, retain the [registered masses, wall controls
and momentum budget](lattice/staggered-hadrons/light-chain.md#a-registered-test-for-the-bulk-regime).
A compressed ground-state lower bound and an independent excited-level
count must replace full-sector enumeration. Test them first against the
[24 known settings](lattice/staggered-hadrons/results/light-chain.json).
The sine-Gordon ratio and both mass exponents still need certified
interior energies after cutoff removal and volume growth. Only the
first two breathers lie below the limiting two-meson threshold.

## 2. Carry one-time measurements to lower energies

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

For the doubled harmonic in [complementary colour minors](papers/fixed-box-continuum/complementary-minors.md),
check the normalization of the four-fermion perturbation, marginal
radius drift and boundary charge before interpreting the proposed
kink-to-baryon coefficient. Remove the auxiliary grade projection on
interacting two-site insertions if possible.

## 5. Confront the three-flavour predictions with a measurement

Measure the pilot covariance of the [two-box axial and mass contrasts](models/su3_nf3_4d_chiral/axial-volumes.md)
before committing to the [three-volume test](models/su3_nf3_4d_chiral/positive-volumes.md).
Keep the $1:4:9$ mass ray and disconnected contractions. Bound the
remaining chiral terms after scale projection. The
[anomalous two-pole and spacelike tests](models/su3_nf3_4d_chiral/anomalous-residues.md)
use infinite volume before the chiral limit and require independently
normalized vector currents and signed amplitudes.
