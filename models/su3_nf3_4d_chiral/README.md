# Three light flavours and the chiral octet

With $u,d,s$ sufficiently light, matching the eight axial currents gives the three-flavour chiral action. At scales below the strange thresholds, strange dynamics enters the two-flavour low-energy constants. The singlet axial anomaly and any baryon sector require separate matching. [Review and matching equations](../../papers/gauge-to-hadrons/teaching/paper.md#11-three-colours-and-the-hadronic-force)

The [Kähler flag comparison](flag_matching.md) tests the two-derivative pion charge-exchange amplitude and the decay constants. A complexified two-flavour target recovers the chiral scattering slope with additional scalar directions.

## Which normalization does the mass test use?

A coherent isospin projection gives a squared axial residue ratio of $3/4$. The corresponding root weights $3:2:2$ fix the trace, while independent charged sectors cannot reproduce the full response with positive residues on an open set. [One-loop test and independent observable](two-source.md) · [PDF](two-source.pdf)

## Positive masses in three periodic boxes

At sea-mass ratios $1:4:9$ the five squared energies give a limiting volume-difference ratio of $2.86579469$. Repeating the test at three scales cancels the order-six contribution to both differences. [Analysis and ensemble design](positive-volumes.md) · [PDF](positive-volumes.pdf) · [Independent pole calculation](positive_volumes.py) · [Covariance and tolerances](volume_precision.py)

## Temporal axial currents and neutral mixing

For distinct positive masses with both neutral poles stable, the leading off-diagonal row product of their decay matrix has a definite sign. It probes a combination of tadpole functions invisible to the five masses. At a specified time the two pole weights coincide. On the $1:4:9$ ray the scaled two-box contrast tends to $0.1860242721$. [Derivation](axial-volumes.md) · [PDF](axial-volumes.pdf) · [Three-Goldstone correction and precision test](axial_volumes.py)

## The anomalous three-current amplitude

With electromagnetism external, two diagonal probes and the neutral poles measure the chiral anomaly level through anomalous order six. The separate signed terms approach $9/2$ and $-3/2$. This prediction uses infinite volume first. [Two-pole and spacelike tests](anomalous-residues.md) · [PDF](anomalous-residues.pdf) · [Four-dimensional supercurrent test](../../papers/charged-supercurrents/paper.md)

## Neutral poles at the Dashen boundary

An [independent check of the two-loop logarithms](dashen_single.md#7-a-check-from-the-published-order-six-counterterms) obtains $845/9$ from the published order-six double poles and the iterated tree masses. A separate four-wave calculation gives $44.138259853017$ for the single-log difference. [Exact coefficient calculation](pole-running.rb) · [PDF](dashen_single.pdf)

[A positive double logarithm across the three-flavour Dashen boundary](dashen_family.md) gives a positive-mass test in three-flavour chiral perturbation theory without electromagnetism. In the original squared-mass units, tune the charged poles to $11-4\sqrt3$ and $11+4\sqrt3$ and the light diagonal pole to 4. The leading heavy poles are 20 and 24, below the three-particle threshold of 36. The one-loop calibration changes with this common shift while the projected double-log coefficient remains $845/9$. [PDF](dashen_family.pdf)

[A single logarithm from stable three-flavour masses](dashen_single.md) compares common squared-mass shifts 3 and 4 in the same units. The double logarithm cancels in the difference, leaving the order-six single-log prediction $b_{1,3}-b_{1,4}=44.13826\ldots$. An independent expansion in a second field coordinate checks the result. The individual single-log coefficients and higher-order corrections remain undetermined. [PDF](dashen_single.pdf)

With one negative quark mass, tune the light neutral pole to zero at fixed charged pion and kaon masses. The other two squared masses receive local corrections along just one direction. The orthogonal combination has a calculable one-loop shift. [Derivation](dashen_boundary.md) · [PDF](dashen_boundary.pdf) · [Symbolic check](dashen_boundary.py)

**The retuned Dashen double logarithm** has coefficient $845/9$ in units $(XY)^{3/2}/(16\pi^2 F_0^2)^2$. Four scales test it without an independent decay constant. [Derivation](dashen_double_log.md) · [PDF](dashen_double_log.pdf) · [Exact calculation](dashen_double_log.py) · [Numerical retuning](dashen_displacement.py)

[How precisely can a mass scan resolve the double logarithm?](dashen_design.md) · [PDF](dashen_design.pdf) · [Design](dashen_design.py) · [Rational certificate](dashen_bound.py)

[Can positive neutral masses test the Dashen double logarithm?](dashen_regulator.md) Retuning at a positive light neutral squared pole $\rho s\sqrt{XY}$ with charged squared poles $sX,sY$ removes the $\rho\log\rho$ term from the one-loop calibration. Scans at $\rho$ and $2\rho$ test one common decay constant and leave a formal $O(\rho^2)$ regulator error in the calibrated double logarithm. The analysis gives joint tests for bounded or correlated errors. [PDF](dashen_regulator.pdf)

## An angle-independent two-photon matching test

Using lattice decay-constant ratios determined without two-photon widths gives $2.59359$ for the squared amplitude norm. The PDG 2026 fit gives $2.57235$. Their difference is below 0.49 linearized standard errors for every joint covariance with the stated marginal errors. The one-angle and leading anomaly assumptions still matter. [Derivation, inputs and covariance bounds](photon-norm.md) · [PDF](photon-norm.pdf) · [Calculation](photon-norm.js)
