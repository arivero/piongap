# From the released QCD theorem to a hadronic energy measurement

## A common witness

The endpoint is [`YM.Massive.interacting_six`](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Plata/Massive.lean). It proves the following order of quantifiers. For every positive tolerance, at all sufficiently large reference inverse couplings there exists **one** sequence with a calibration, fields, masses, Euclidean kernel and vacuum family that satisfy the conclusions together. The massive target has its own sequence of cutoffs and periods. A separate exact two-flavour isospin limit would need a new argument. [Target statement and physical exclusions](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Statement.lean)

A matching calculation can use the following objects immediately.

| Object | Formal input | Consequence for matching |
|---|---|---|
| Off-diagonal pseudoscalars | `Signals.PCAC.pairs`, `Signals.Pair.pseudo`, `Signals.Masses` | For all 30 ordered distinct pairs of six flavours, the calibrated field is nonzero. Its PCAC density differs by a positive constant fixed on that witness. |
| A baryon source | `Bases.Content.odd`, `UV.baryon` | A nonzero odd field with a colour epsilon and flavour character $u_0u_1u_2$. The three indices in the released baryon label specify spinor components. The label uses the three distinct flavours $0,1,2$. Identification with any particular physical nucleon requires more input. |
| A Hilbert-space preparation | `Fields.Euclidean.faithful`, `Vacua.Decomposes.euclidean`, `Vacua.Decomposes.success` | Every nonzero field has a strictly positive reflected two-point reading at **some** positive separation in each phase kernel. There is a Wightman reconstruction in the chosen phase, and also almost everywhere under the vacuum measure. |
| Glue and singlets | `Physics.Stress`, `Fields.Scaling`, and the underlying Wilson fields | The conserved stress tensor and gauge-invariant insertions supply independent tests of the complement. Their allowed mixing with flavour-neutral hadron words matters. Pure-gauge glueball masses do not carry over through addition of the fermion determinant. |

[Mass fields and baryon clause](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Physics.lean) · [Explicit three-flavour label](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Labels.lean#L186) · [Euclidean field axioms](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Euclidean.lean#L109) · [Vacuum decomposition](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Wightman.lean#L136)

## Which information survives mass-scheme matching?

At fixed $i\ne j$, put $c_{ij}=b_{ij}/(m_i+m_j)>0$ in the source convention. Its continuum field identity is $P^R_{ij}=c_{ij}P_{ij}$. For a reflected two-point reading at separation $t$, multilinearity in the slots and conjugate linearity of the reflection give
$$
  C^R_{ij}(t)=c_{ij}^2 C_{ij}(t),\qquad
  C^R_{ij}(t)C_{ij}(s)=C^R_{ij}(s)C_{ij}(t).
$$
Thus at a positive reference reading the **normalized time dependence** is identical. In a positive transfer representation the two spectral measures have the same support. This permits testing the energy seen by the source without an independent conventional current normalization. Comparing decay constants or absolute residues does require that normalization. In particular a PCAC coefficient alone does not determine even the threshold seen by its own pseudoscalar field. [Normalization assessment](https://github.com/yang-mills-group/QCD/blob/9b2971888b9d525431bdb398ae2cb3ac33bf28e5/docs/mass-current-normalization.md)

For a finite list of fixed words, replacing each meson insertion by its rescaled field multiplies word $i$ by a nonzero product $D_i$. All matrices $G(t)$ change by $D^\dagger G(t)D$. After removing null vectors, the generalized eigenvalues of $(G(\ell),G(0))$ and the eigenvalues of the squared matching residual in the orthonormalized trial space are invariant. Indeed any two orthonormalizations of the same column space differ by a unitary. Finite field renormalization cannot repair a missing state. These statements compare the particular pairwise rescalings in the release; arbitrary freedom to change its common lattice calibration is not assumed.

## A target for the actual sequence

Use padded, separated words built from the even pseudoscalars, the odd baryon sources, their reflected partners, flavour-singlet bilinears and glue. Fix a physical time step $\ell$. The sequence supplies the finite-lag kernels needed for their Gram matrices at admitted separated points and for their smeared limits. Exponential bounds on **normalized** physical finite-lag readings on a total family, or a quantitative lower frame bound on the invisible low-energy complement together with small intertwining error, would decide the spectral question. A finite set of strictly positive readings gives an initial list of admissible sources. It neither isolates one-particle poles nor controls that complement. As the spatial volume grows, a multiparticle band usually requires a growing list of trial states. [Spectral certificate and worked box](spectral-matching.md)

The pure Yang–Mills release has a different group theorem and a centered stress-trace field, with a specific short-distance non-freeness test. Its uniform estimates, reflection structure and vacuum-selection methods can be tested for transfer to the matter case; a change of fermion content changes both the functional integral and the physical spectrum. The November massive target explicitly permits tuning the Wilson bare mass through its critical subtraction, so the positive-bare-mass propagator bound is a controlled comparison rather than an inference from positive fitted masses. [Pure-gauge public target](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/main/README.md) · [Massive cutoff path](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Tower.lean) · [Charged-sector calculation](wilson-charged-sectors.md)

## Compiled downstream theorem

The [Lean client](lean/ReleaseChannels.lean) imports the submitted proof itself. Its theorem *released_probe_family* extracts positive readings for the renormalized pseudoscalars and one fixed odd baryon source in every phase kernel of the same witness, with the original cutoff sequence, scaling property, mass readings, PCAC identities and selected reconstruction. Its separate theorem *pcac_shape* proves the two-time cross-product identity above. Positivity is existential in the separation for each field and phase. A current or baryon mass pole, completeness of these sources, and uniform infrared decay are additional claims.

For a built copy of the archived proof with its pinned Lean 4.32.0 toolchain, set the two absolute paths below and run:
```sh
client=/absolute/path/to/piongap/lean/ReleaseChannels.lean
qcd_release=/absolute/path/to/OpenAI-QCD-20261104
git -C "$qcd_release" rev-parse HEAD
(cd "$qcd_release/proof" && lake build YM.Plata.Massive && lake env lean "$client")
```

The checked revision is 53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7. The axiom report for the downstream existence theorem contains propext, Classical.choice and Quot.sound. This is a downstream compilation against archived compiled dependencies. The release group's separate build and independent-kernel checks have their own [verification record](https://github.com/yang-mills-group/QCD/blob/9b2971888b9d525431bdb398ae2cb3ac33bf28e5/README.md).
