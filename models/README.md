# Pions and quarks by gauge group and dimension

**What is to be matched?** A pion model can be a specified bosonic action, a reconstruction from microscopic pion measurements, or a low-energy expansion. These have different tests. Throughout this directory $d+1$ means $d$ spatial dimensions and one time dimension. Net quark number, gauged electric charge, and relative flavour number are separate labels whenever the theory permits them.

| Claim | Decisive test | Role of a gap |
|---|---|---|
| An autonomous boson theory describes a band | Give its Hamiltonian and field dictionary. Identify the spectral subspaces in both directions, including degeneracies and products with the specified projections. | A positive threshold for states outside the image supplies a window. The excitations inside can be gapless. |
| All pion measurements reconstruct a sector | Match the inner products of arbitrary products at different times and prove their span is dense in the claimed sector. | The isometry and density test need no positive vacuum gap. A common decay rate on that span can then test the sector gap. |
| A local pion action predicts amplitudes to a stated accuracy | Match coefficients and light cuts in the same normalization, fix a remainder and test a different observable. | A separated omitted threshold can justify expansion of that contribution. Light poles or continua must be included explicitly. |
| The whole physical theory has a gap | Control the spectrum on the complement of the full ground space, including any omitted charges. | A single channel can give an upper bound. [Neutral pair tests](../papers/pion-algebra/paper.md#10-detecting-a-gap-even-when-a-single-state-is-invisible) transfer a lower bound under additional hypotheses. |

Matching two-point functions alone can even miss a connected four-point function. [Explicit continuum counterexample](../papers/field-matching-counterexample/paper.pdf) · [Quantitative coverage and error test](../spectral-matching.md)

## Following the ultraviolet postulate

The [standalone spin action](../lattice/pion-spin/) has only pion variables. Its [gap theorem](../lattice/pion-spin/gap.md) covers cylinders and the reconstructed spin-field space of limits with the stated moment bounds. A [different positive bond kernel](../papers/pion-range/) lets us prove continuum existence, Gaussianity in a specified range and a weakly interacting two-dimensional construction. For the [microscopic field comparison](../papers/pion-uv/paper.md), the pion theory is inherited from existing renormalized fields. In the reverse direction, the [Dirac cycle theorem](../papers/pion-loops/paper.md) requires a particular form of all moments.

The [matched nearest-neighbour study](../lattice/pion-spin/paper.md) holds a two-point mass and stiffness fixed. Its first five sections distinguish a nonzero connected pion interaction from a positive vacuum gap. Section 6 gives the spectral ordering obstruction in $D\ge4$. The same section gives an alternating four-point test that excludes a direct identification with free Dirac short-distance moments at every fixed finite colour multiplicity by choosing the geometry before shrinking it.

| Spacetime | What can be defined without quarks? | What an additional identification needs |
|---|---|---|
| $0+1$ | A [matched compact rotor](../lattice/pion-spin/paper.md#7-a-non-gaussian-continuum-trajectory-in-one-dimension) is non-Gaussian and gapped. | A choice of levels, operators and charges. |
| $1+1$ | Compact scalar currents and vertices, including gapless examples. [Shrinking physical bond range](../papers/pion-range/paper.md#6-infinite-volume-at-small-coupling) gives an interacting spin limit with a gap at weak coupling. | The radius, winding sectors, electric branch and vertex dictionary in the Abelian examples. |
| $2+1$ | At $b=B/a$ the [spin constraint](../papers/pion-range/paper.md#4-a-mass-from-the-spin-constraint-including-in-four-dimensions) gives a Gaussian field and gap $0.50272359\ldots/B$ at zero bare quadratic mass. | The spinor doubling, parity, matter content and target space must be specified. |
| $3+1$ | The same trajectory gives a Gaussian field and gap $0.39361579\ldots/B$. [Every matched branch in a wider window](../papers/pion-range/paper.md#appendix-a-how-much-can-the-bonds-be-shortened) becomes Gaussian. The nearest-neighbour interacting limit remains open. | The [signed separated-point test](../papers/pion-uv/paper.md#a-signed-test-of-a-particular-pionic-action) rules out a direct coordinate identification with the six-flavour ultraviolet fields. |
| $D>4$ | Free fields and composite fields still give examples. | Both the conventional Yang–Mills and two-derivative nonlinear pion actions require an additional ultraviolet prescription for generic interactions. |

[Spin, fixed-distance and binding comparisons for the fourth dimension](../papers/four-dimensions/paper.md) · [PDF](../papers/four-dimensions/paper.pdf)

In the two-dimensional compact-spin construction, a [scalar reconstruction from pion histories](../papers/longitudinal-pion/paper.md) shows where equivalence depends on the source and interaction. At nonzero source and weak positive coupling the pion history space is the full interacting vacuum space. Both a vanishing source and the Gaussian endpoint lose states, even though the gap can stay positive.

## Continuum in one spatial dimension

| Theory | Bosonic description | Scope and first missing state |
|---|---|---|
| [One-flavour $U(1)$](u1_nf1_2d_schwinger/) | One massive scalar, $m^2=e^2/\pi$ | Exact at zero Dirac mass in the specified neutral sector. This particle is an anomalous singlet. |
| [Two equal charges](u1_nf2_2d_schwinger/) | A compact massless flavour field plus a singlet of mass $M=\sqrt{2/\pi}\,e$ | Exact two-field description. A pion alone covers the full band below the first singlet. All three pion densities together still miss odd singlet occupation. |
| [Two independently gauged currents](u1xu1_nf2_2d_schwinger/) | A relative scalar of mass $\mu$ and a singlet of mass $M$ | At $M,\mu>0$ the full gap is $\min(M,\mu)$, the gap seen by all neutral pion products is $\min(2M,\mu)$ and the single-density threshold is $\mu$. |
| [One-flavour $SU(3)$ open chain](su3_nf1_2d_staggered/) | At zero mass an exact charge oscillator and winding sectors factor from interacting colour. | The oscillator gives a complete finite window where the colour complement is bounded. Massless charge, one-flavour mesons and true flavour pions are distinct comparisons. The positive-mass bulk limit remains open. |

The Abelian calculations use reflecting boundary conditions and a fixed electric branch. The ungauged relative charge requires the winding sectors for a full triplet comparison. [Field dictionary and interval proof](../papers/schwinger-pions/paper.md) · [PDF](../papers/schwinger-pions/paper.pdf) · [Mode sums and independent four-point calculation](../papers/schwinger-pions/checks.py)

![A single density can miss the lowest excitation. The pair correlation distinguishes an exponentially suppressed contribution from a power tail.](../papers/schwinger-pions/thresholds.png)

## Wilson fermions at fixed spatial spacing

Take equal electric charges for $U(1)$ or fundamental matter for $SU(c)$. Use the spatial Wilson Hamiltonian, with the on-site matrix and nonzero hopping and Wilson coefficients of [Section 2](../papers/pion-algebra/paper.md#2-a-spatial-wilson-regulator). The pion theory in this table is the space reconstructed from **all products of the indicated local pseudoscalars at arbitrary times**. The target is the gauge-invariant sector at half filling, including baryon–antibaryon pairs. The finite-box results use no truncation of electric flux.

| Source content | $1+1$ | $2+1$ | $3+1$ |
|---|---|---|---|
| Equal doublet, triplet only | A sign sector is missing | [Only one sign sector](u1_nf2_3d_wilson/) for a vacuum of definite sign | Complete |
| Split doublet, triplet only | Complete | Complete | Complete |
| Equal doublet with additional singlet | Complete | Complete | Complete |
| At least three flavours, all nonsinglets | Complete | Complete | Complete |

For two and three spatial dimensions the proofs also address the neutral infinite lattice under local normality and occupation conditions. Exact identification of the sign sector in a finite square lattice needs two independent cycles for non-Abelian colour and one for $U(1)$. The proof uses time derivatives and on-site products. The fate of these operations under continuum renormalization is an open question.

[Proof and gap comparison](../papers/pion-algebra/paper.md) · [PDF](../papers/pion-algebra/paper.pdf) · [Spin and flavour ranks](../papers/pion-algebra/check_algebra.py) · [Square bounds](../papers/pion-algebra/check_square.py)

## Conserved quark and antiquark numbers at fixed spacing

In the [electric Hamiltonian](../papers/two-pion-energy/paper.md) the highest-isospin pair is made from one orbital per colour and flavour. This gives a separate, exactly identified bosonic band at weak hopping. The entries below concern the lowest energy at $I_3=2$ relative to twice the $I_3=1$ minimum, with zero net quark number. Every row has a positive vacuum gap.

| Gauge group | Required configurations | $1+1$ | $2+1$ | $3+1$ |
|---|---|---|---|---|
| $U(1)$ | Two pions at distinct sites | Repulsion | Repulsion | Repulsion |
| $U(c)$, $c\ge2$ or $SU(c)$, $c\ge3$ | Two pions including coincidence | Repulsion | Repulsion | Repulsion |
| $SU(2)$ | Add a diquark and an antidiquark | Bound pair | Bound pair | Attraction with no bulk binding below the global threshold |

Repulsion here means a strictly positive finite-volume shift. For the cubic two-colour case the shift is negative and vanishes as inverse volume. On a single open bond the interaction changes sign as the extra central electric energy crosses a calculable value. [Proof and tables](../papers/two-pion-energy/paper.md) · [PDF](../papers/two-pion-energy/paper.pdf) · [Exact bond crossing](../papers/two-pion-energy/charge_crossing.py) · [Colour contractions](../papers/two-pion-energy/colour_bond.py) · [Relative spectra](../papers/two-pion-energy/relative.py) · [All-flux ring bounds](../papers/two-pion-energy/ring.py)

## Four-dimensional Dirac theories and continuum targets

The following entries specify **different microscopic theories**. The fixed-spacing proofs above do not establish equivalence to a continuum chiral Lagrangian in any of these rows. The number of flavours counts dynamical Dirac fundamentals. [Lagrangians, normalizations and matching tests](../papers/gauge-to-hadrons/teaching/paper.md) · [PDF](../papers/gauge-to-hadrons/teaching/paper-a4.pdf)

| Model | What a pionic theory would have to reproduce | Gap or missing sector |
|---|---|---|
| [One-electron QED](u1_nf1_4d_positronium/) | Parapositronium pole and two-photon width | Coulomb photons are gapless. The singlet is unstable. |
| [Two equal-charge Abelian flavours](u1_nf2_4d_coulomb/) | A flavour-changing meson and the separate singlet | Photons have zero relative flavour. The global gap vanishes even with a massive flavour threshold. |
| [One flavour, two colours](su2_nf1_4d_wilson/) | Pseudoscalar singlet, glue and a spin-one diquark | The usual condensate breaks no continuous flavour generators. A Goldstone pion is not required. |
| [Two flavours, two colours](su2_nf2_4d_wilson/) | In the broken phase the pion triplet and a scalar diquark pair form a fiveplet. | [Two pion measurements reconstruct the neutral diquark pair](su2_nf2_4d_wilson/fiveplet.md). The single diquark is charged. The pion and diquark pair thresholds coincide in the symmetric theory. |
| [One charged colour doublet](su2xu1_nf1_4d_charged/) | Local neutral mesons and dressed charged matter | The diquark needs electric flux. A Coulomb photon sets the global gap to zero. |
| [Two charged colour doublets](su2xu1_nf2_4d_charged/) | Compare the meson charge difference and diquark charge sum. | Equal and opposite charge assignments select different neutral fields. The Coulomb continuum remains. |
| [One flavour at general colour rank](sun_nf1_4d_fundamental/) | Singlet pole, anomaly and baryon labels | The axial anomaly survives zero quark mass. The singlet threshold needs a measurement. |
| [One flavour at large colour rank](sun_nf1_4d_large_nc/) | The current spectrum and short-distance logarithm | A finite list of narrow poles fails the ultraviolet test. The chiral and colour limits matter. |
| [Pure $SU(3)$](su3_nf0_4d_yang_mills/) | Glue comparison only | No dynamical quarks or physical pions. Its gap is a separate problem. |
| [Two-flavour $SU(3)$](su3_nf2_4d_isospin/) | Isospin pions, multipion amplitudes, singlet and baryon thresholds | Positive mass and the chiral limit pose different questions. Full continuum coverage is open. |
| [Three-flavour $SU(3)$](su3_nf3_4d_chiral/) | Octet masses, axial residues and anomalous amplitudes | Conditional chiral predictions can be tested independently. The proposed pure-QCD ensemble measurement remains open. |
| [Six-flavour $SU(3)$](su3_nf6_4d_wilson/) | The specific released fields, masses and current identities | Ward suppression permits arbitrarily soft positive weight. A common spectral lower bound is open. |
| [Two-flavour QCD plus QED](su3xu1_nf2_4d_qed/) | Pions, photon amplitudes and electric dressing | Soft photons preclude a positive global gap. A neutral source can couple to two photons. |

The [fourth-colour extension](../gauge-extensions.md) also requires a breaking field, the surviving group and lepton masses. Pure Maxwell duality in $2+1$ and the free two-form comparison in $3+1$ are [controls on field content](../papers/gauge-to-hadrons/teaching/paper.md). Neither supplies a quark–pion identification.
