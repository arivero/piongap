---
title: "From Dirac gauge theories to mesons and baryons"
subtitle: "Ultraviolet completion, confinement and the physical mass gap"
date: "2 December 2026 · Section 8 revised 1 January 2027"
---

## Abstract

What would prove that a quantum theory written in hadronic variables exists at arbitrarily short distances? What would prove that its lightest physical excitation has positive mass? Electrodynamics, two-colour theory and QCD give different answers as one changes the particles, sources and energy window. We follow a bound lepton pair into its photon decay channel, a diquark into a Goldstone multiplet, and a pion from an axial-current pole into the nuclear tensor force. These examples distinguish asymptotic freedom, the force on external charges, and the spectrum created locally from the vacuum. We give sufficient tests for an autonomous ultraviolet construction and for equivalence to a gauge theory, as well as counterexamples to inferences from a finite spectrum or a finite energy window. The exactly bosonized Schwinger model supplies a case where one can calculate the spectrum and the screening potential in the same theory. For the four-dimensional massive-QCD construction we identify the Ward and grading information already available and the spectral and ultraviolet statements still open.

## 1. Goal and overview

Two quantum field theories enter a claim that hadrons describe a gauge theory at low energy. To specify the microscopic dynamics one fixes the gauge group, the representations, the renormalized couplings and masses in a stated scheme, and any vacuum angle. In asymptotically free QCD a reference strong scale can replace the gauge coupling. For the Goldstone fields the choice of symmetry-breaking pattern supplies the target manifold. For $N_f\ge2$ massless Dirac fundamentals of $SU(N_c)$ with $N_c\ge3$, the usual condensate gives $[SU(N_f)_L\times SU(N_f)_R]/SU(N_f)_V\simeq SU(N_f)$. Small masses explicitly break the chiral symmetry and can be included as spurions. The microscopic action contains quark and gluon fields, while the pion field $U$ of Section 11 takes values in $SU(N_f)$. *Matching* asks whether the two descriptions give the same connected correlators for corresponding sources within the stated window and accuracy (Section 2).

Section 3 specifies how each theory is defined and in what sense it exists. The case studies identify candidate multiplets, exact selection rules and the observables that test the proposed symmetry realization. Section 3.3 gives separate criteria for matching coefficients, identifying stable particles and locating resonances. Section 3.4 establishes the implication from low-mass spectral coverage to a gap and states the additional assumptions needed for scattering completeness. Section 13 addresses what an all-energy equivalence would require.

A label such as $SU(2)$ specifies a gauge group. It leaves the spacetime dimension, representation, number of Dirac species, charges, masses, vacuum and observable undetermined. Throughout the main text $D=3+1$, fundamental Dirac matter is vectorlike, the temperature and chemical potentials vanish, and the light-quark mass matrix is real and diagonal unless specified. We take $\theta=0$ where a CP-invariant vacuum is needed. Electromagnetism means an unbroken Coulomb photon. Bound-state masses are conditional on the phase and on the existence of the stated states; the symmetry of a proposed interpolating field can be checked before either has been established.

### Why a mass gap became a question

The modern question grew out of several observations. In 1935 Yukawa inferred a massive exchange quantum from the finite range of the nuclear force, giving the static kernel $e^{-mr}/(4\pi r)$. In 1954 Yang and Mills gauged isospin and explicitly raised the mass of the new field quanta as an unresolved issue. Both arguments predated the 1964 quark model. Once the gauge group became colour, the question changed. In 1973 asymptotic freedom explained why the strong coupling weakens at short distances. In 1974 Wilson formulated the area-law test for the energy of separated, static external colour sources. A physical state created by a gluonic colour singlet such as $\mathrm{tr}\,F_{\mu\nu}F^{\mu\nu}$ supplied a third observable, a scalar glueball channel. Lattice pure-$SU(3)$ spectroscopy finds its lightest observed level in $0^{++}$. Identifying that level with the global continuum gap also requires excluding all lighter physical states. In QCD with dynamical quarks the scalar gluonic source can also couple to quark bilinears and two pions. In 2000 the Millennium problem explicitly paired existence of four-dimensional **pure** Yang–Mills theory with a positive mass gap. [Yukawa (1935)](https://doi.org/10.11429/ppmsj1919.17.0_48) · [Yang and Mills (1954)](https://doi.org/10.1103/PhysRev.96.191) · [Gross and Wilczek (1973)](https://doi.org/10.1103/PhysRevLett.30.1343) · [Politzer (1973)](https://doi.org/10.1103/PhysRevLett.30.1346) · [Wilson (1974)](https://doi.org/10.1103/PhysRevD.10.2445) · [Pure-gauge spectrum](https://arxiv.org/abs/hep-lat/9901004) · [Millennium formulation](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf)

At short distance a quark current in QCD resolves quarks. With the convention $\mu\,dg_s/d\mu=-b_0 g_s^3/(16\pi^2)+\cdots$, $b_0>0$, integration at one loop gives
$$
 \frac{1}{g_s^2(Q)}=\frac{b_0}{8\pi^2}\log\frac{Q}{\Lambda},
 \qquad Q\gg\Lambda .
$$
Perturbative gluon propagators have a massless denominator. The running generates a dimensionful scale $\Lambda$ from a dimensionless coupling. Extrapolating the displayed formula down to $Q=\Lambda$ leaves its domain of validity. It cannot say whether a gauge-invariant local source creates a state of arbitrarily small energy, or how the mass of its lightest state compares with $\Lambda$. This was the physical puzzle behind the mass-gap question in pure Yang–Mills theory. [Jaffe and Witten, *Quantum Yang–Mills theory*](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf)

Two experiments distinguish the issues. Separate a pair of very heavy test charges by $R$ and infer $V(R)$ from a long rectangular Wilson loop after subtraction of source self-energies. An asymptotic area law gives $V(R)\sim\sigma R$ for unscreened probes. In a separate experiment, excite the vacuum with a local gauge-invariant operator $O$ and measure its connected Euclidean correlator in time. Its long-time decay tests the lower edge of the spectrum seen by $O$. The first experiment introduces external charges. The second takes place in the physical spectrum with no external charges. With dynamical fundamentals a long string can break into two static–light hadrons. The disappearance of its asymptotic slope settles neither the existence nor the value of the vacuum gap. [Wilson, confinement of quarks](https://doi.org/10.1103/PhysRevD.10.2445) · [Bali et al., observation of string breaking](https://arxiv.org/abs/hep-lat/0505012)

The cases below change one ingredient at a time. Positronium shows how a bound state coexists with photons of arbitrarily small energy. A second lepton supplies an exact charge which protects a channel. Two colours put a meson and a diquark in the same light multiplet. Three colours with light quarks then expose a second reason a confining theory can be gapless. If the usual chiral symmetry breaks at zero quark mass, a colour-singlet Goldstone pion can cost arbitrarily little energy even though isolated quarks are absent from the particle spectrum. In the opposite direction the Schwinger model has an exactly massive neutral spectrum and screens external charges (Section 14). These cases let us ask separately what binds, which states a source sees, and whether *every* nonvacuum excitation costs a positive minimum energy. We use $\hbar=c=1$ throughout.

The cases are listed below with their useful low-energy degrees of freedom, the target manifold of the Goldstone fields where there is one, and what determines the scope of the low-energy description.

- **$U(1)$, one massive electron (Section 4).** Photon far below the pair scale; electron and positron in NRQED, or a spin-singlet positronium resonance near its pole. No Goldstone manifold. Scope: two-photon annihilation and the ionization threshold.
- **$U(1)$, electron and muon (Section 5).** Photon, diagonal leptonium states and neutral off-diagonal muonium in specified windows. No Goldstone manifold. Scope: exact relative lepton number separates the off-diagonal states.
- **$SU(2)$, one colour doublet (Section 6).** Singlet pseudoscalar, glue and a vector multiplet if these levels are resolved. The Goldstone manifold is a point. Scope: pseudoreality, the anomalous axial current and identical-fermion statistics.
- **$SU(2)$, two light doublets (Section 7).** Three pions, a scalar diquark and its conjugate in the usual broken phase. Goldstone manifold $SU(4)/Sp(4)\simeq S^5$. Scope: the coset and a mass spurion.
- **$SU(2)\times U(1)$, two charged doublets (Section 8).** Photon and the light hadrons of specified electric charge. The effective field lives on the ungauged target $S^5$. Electric charge selects the exact Goldstone directions in the chiral limit. Scope: the pion charge is a difference of quark charges and the diquark charge a sum.
- **$SU(N_c)$, one flavour, $N_c\ge3$ (Section 9).** Singlet mesons and glue, or heavy quarkonium near threshold; an $N_c$-quark baryon in its sector. The Goldstone manifold is a point. Scope: centre charge and the axial anomaly.
- **$N_c\to\infty$ at fixed flavour number (Section 10).** Narrow meson and glue poles, and a light singlet in the joint chiral limit. Goldstone manifold $U(N_f)$ in that limit, a circle for one flavour. Scope: a fixed finite list of poles misses the short-distance current logarithm.
- **$SU(3)$, light quarks (Section 11).** Two-flavour pions or the three-flavour octet, and nucleons in baryon sectors. Goldstone manifold $SU(2)$ or $SU(3)$. Scope: axial-current normalization, masses, amplitudes and independent spectral coverage.
- **$SU(3)\times U(1)$, physical quark charges (Section 12).** Photons, pions and resolved baryons. The ungauged targets are $SU(2)$ or $SU(3)$. The effective action couples them to the photon and reproduces the electromagnetic axial anomaly. Scope: the gauged chiral action, anomaly matching and massless thresholds.

### Solved exercises

**1.1 • The scale generated by running.** In two perturbative theories with the same $b_0>0$ and reference scale $Q$, let $g_1(Q)<g_2(Q)$. Determine the ratio of their one-loop $\Lambda$ parameters. What extra number would be needed to predict a physical gap?

*Solution.* Integrating the beta function gives $\Lambda_i=Q\exp[-8\pi^2/(b_0g_i^2(Q))]$. Thus $\Lambda_1/\Lambda_2=\exp[-(8\pi^2/b_0)(g_1^{-2}-g_2^{-2})]<1$. In pure Yang–Mills theory one would still need a nonperturbative, strictly positive value or lower bound for $\Delta/\Lambda$ in the stated scheme. Running fixes the conversion of scales; it allows the ratio to be zero.

**1.2 • Momentum near zero.** A stable colour singlet of mass $M$ and a free photon each carry spatial momentum $|\mathbf p|=2\pi/L$. What tends to zero as $L\to\infty$ in each case? Can a singlet mass gap be interpreted as a minimum gluon momentum?

*Solution.* Both spatial momenta tend to zero. The singlet energy is $M+2\pi^2/(ML^2)+O(L^{-4})$, while the photon energy is $2\pi/L$. A physical gap bounds energies above the vacuum, or invariant masses in a relativistic theory. An internal gluon momentum in a gauge-fixed calculation is an integration variable and can be arbitrarily small.

**1.3 • Which theories have a three-field vertex?** Compare a photon, a gluon and a pion in a charge-conjugation-invariant QED vacuum and in isospin-symmetric strong interactions at $\theta=0$. Which comparison gives information about the mass gap?

*Solution.* In ordinary QED, $A_\mu\mapsto-A_\mu$ under charge conjugation. The pure-photon effective action is even, so the vacuum three-photon vertex vanishes to all orders. In Yang–Mills theory the commutator in $F_{\mu\nu}$ produces three- and four-gluon interactions. For mesons, $\rho\pi\pi$ is an allowed three-meson interaction which gives the observed $\rho\to\pi\pi$ decay. Three pions alone have odd $G$ parity, so an isospin-invariant pure three-pion vertex is forbidden in this vacuum. None of these vertex counts proves a spectral bound. For instance, the Abelian Schwinger model in Section 14 has a nonzero mass gap without a bare three-photon vertex. The non-Abelian vertex also persists at a perturbative massless Banks–Zaks fixed point. [QED charge conjugation](https://web2.ph.utexas.edu/~vadim/Classes/2024f-qft/qedfr2.pdf) · [PDG meson listings](https://pdg.lbl.gov/2025/listings/contents_listings.html) · [Banks and Zaks](https://doi.org/10.1016/0550-3213(82)90035-9)

## 2. What is being matched?

Fix a physical Hilbert space, a conserved-charge sector, external sources and a scale. That an effective action reproduces low-momentum matrix elements is a different statement from the claim that it defines a quantum theory for arbitrarily large momenta. We apply both tests to the same examples.

Write $\mathrm{tr}\,T^a T^b=\delta^{ab}/2$, $D_\mu=\partial_\mu-i g_s G_\mu^a T^a-i e Q A_\mu$ and $\widetilde F^{\mu\nu}=\epsilon^{\mu\nu\rho\sigma}F_{\rho\sigma}/2$. Our common microscopic convention in Minkowski signature is
$$
\begin{aligned}
{\cal L}_{c,\gamma}={}&-\tfrac14G_{\mu\nu}^aG^{a\mu\nu}-\tfrac14F_{\mu\nu}F^{\mu\nu}\\
&+\bar q\,i\gamma^\mu D_\mu q-(\bar q_L M q_R+\mathrm{h.c.}).
\end{aligned}
\tag{1}
$$
Remove the corresponding kinetic and coupling terms when a gauge factor is absent. $N_c$ counts colours and $N_f$ counts independent Dirac species; the four spinor components of one Dirac field do not count as four flavours. A vectorlike mass matrix is allowed only between equal gauge representations, in particular $Q_L M=M Q_R$. For the vector charges in this review this reads $[Q,M]=0$. We diagonalize positive masses within those blocks. Massless flavours change both the thresholds and the exact symmetries.

**Matching prescription.** Couple microscopic operators $J_i$ to classical sources $s_i$. At momenta in the chosen window, demand equality of connected generating functionals $W_{\rm micro}[s]$ and $W_{\rm low}[s]$ through the specified order in derivatives, masses and couplings, using compatible source normalizations and contact terms. Source derivatives give connected correlators. When appropriate asymptotic states exist, pole extraction and on-shell reduction give residues and scattering amplitudes. The threshold limit gives a scattering length. Around a massive bound state, the small variable can be energy *relative to its rest mass*; call that a near-threshold effective theory. Around zero energy the correct fields are those that can propagate with small energy in the selected sector. Appelquist–Carazzone decoupling applies with its heavy-mass and renormalization assumptions. Massless particles that couple to the measured observable must be retained or represented by a nonlocal kernel. Both functionals are defined before any matching, $W_{\rm micro}$ by the gauge theory and $W_{\rm low}$ by the hadronic theory; Section 3 describes in what sense each exists. [Decoupling of massive fields](https://doi.org/10.1103/PhysRevD.11.2856) · [Gasser and Leutwyler, external sources and chiral matching](https://doi.org/10.1016/0003-4916(84)90242-2)

**Symmetries and names.** Three properties of an operator are logically independent: locality, invariance under a gauge redundancy, and transformation under a global symmetry. A local colour transformation rotates $q(x)$ at one spacetime point, so it cancels inside $\bar q_i(x)i\gamma_5 q_j(x)$ with contracted colour indices; a bilinear with separated endpoints needs a colour Wilson line. A global flavour rotation acts on the indices $i,j$ and can change which meson is created. If the flavour charges are coupled to dynamical electromagnetism, a charged meson is matter under that local $U(1)$. A pion is a spin-zero field. It lacks the inhomogeneous derivative term in the transformation law of a gauge connection, and its exchange between two bodies does not make it one. Section 11 returns to the force it produces.

A useful notation for keeping the two types of symmetry apart is to introduce *external* flavour connections $l_\mu,r_\mu$ and write $D_\mu U=\partial_\mu U-i l_\mu U+iUr_\mu$. Transforming $U,l,r$ together under space-dependent flavour rotations expresses local Ward identities of the generating functional. Setting $l=r=eQA$ and integrating over $A$ gauges a physical subgroup. There is also a “hidden local symmetry” parametrization $U=\xi_L^\dagger\xi_R$: replacing both factors by $h(x)\xi_{L,R}$ leaves $U$ invariant. A vector meson can be represented as a connection for this redundancy in an extended effective action. The pion remains the invariant combination or a coordinate on its coset. The invariance of this parametrization places no independent gauge photon in a pion force. [Bando et al., hidden local symmetry and vector mesons](https://doi.org/10.1103/PhysRevLett.54.1215)

### Solved exercises

**2.1 • A local coefficient from a Euclidean source.** A heavy scalar of mass $M$ contributes $K(p_E)=g^2/(M^2+p_E^2)$ to a source two-point kernel. Match it through two derivatives. What changes if an independent massless field is added to the theory?

*Solution.* The expansion is $g^2/M^2-(g^2/M^4)p_E^2+O(g^2p_E^4/M^6)$ for $|p_E^2|<M^2$. If the new field is decoupled from the source, this kernel and its two coefficients are unchanged although the global gap is zero. If the source also couples to the massless field with strength $h$, match its $h^2/p_E^2$ term explicitly before reading off the same heavy contribution.

**2.2 • A charged interpolator.** Apply independent colour rotations at $x,y$ to $\bar q_i(x)i\gamma_5 q_j(y)$. Insert the missing factor to make it a colour singlet. For coincident points determine the electromagnetic charge.

*Solution.* The parallel transporter from $y$ to $x$ transforms as $W(x,y)\mapsto g(x)W(x,y)g(y)^\dagger$. Inserting it between the colour indices cancels both endpoint rotations. At $x=y$ the transporter is the identity for the trivial path. The local density then has electric charge $q_j-q_i$ in units of $e$. A nonzero value requires an electric dressing or a charged-sector prescription if electromagnetism is dynamical.

## 3. Two theories, defined separately

Matching compares two objects. This section records how each is defined, what is known about its existence in four dimensions, and where spectral information about the gauge theory enters a comparison.

### 3.1 The gauge theory

The microscopic theory is defined by a Euclidean lattice regularization, followed by a continuum limit and a reconstruction of the Hilbert space. For the standard Wilson plaquette and Wilson fermion actions in the reflection-positive transfer-matrix regime, one obtains a Hilbert space and can impose Gauss's law to select physical states. The analytic content lies in removing the cutoff. In the non-Abelian theories of this review the one-loop coefficient $b_0$ of Section 13 is positive, so the weak-coupling continuum trajectory approaches zero bare colour coupling at fixed physical scale. Perturbation theory specifies the ultraviolet running along such a trajectory. Existence of the continuum measure and reconstructed fields requires additional estimates. [Osterwalder and Seiler, lattice gauge theories and reflection positivity](https://doi.org/10.1016/0003-4916(78)90039-8)

The lattice gives a concrete reason why the infrared question persists. At sufficiently strong bare coupling a convergent expansion for the Wilson pure-gauge action exhibits an area law. The continuum trajectory of an asymptotically free theory, however, approaches weak bare coupling. If the lightest physical mass tends to a finite $M>0$ along that trajectory, then $aM\to0$ and its correlation length in lattice spacings diverges. A fixed-lattice-spacing exponential estimate with no control of its $a$ dependence cannot prove a positive physical continuum gap. At fixed physical time $\ell$ there are about $\ell/a$ transfer steps. A uniform contraction over that physical interval is the kind of estimate needed in Section 3.4. At short distance perturbation theory controls the running, while this proposed estimate concerns the colour-singlet spectrum at long time. Near the upper edge of asymptotic freedom there are even massless gauge theories with a perturbatively accessible infrared fixed point, as in the Banks–Zaks expansion. [Wilson, lattice confinement](https://doi.org/10.1103/PhysRevD.10.2445) · [Banks and Zaks, infrared fixed point](https://doi.org/10.1016/0550-3213(82)90035-9)

Constructions announced in 2026 supply this side for several of the theories. The Yang–Mills group lists Lean submissions, each with an assessment, for pure Yang–Mills theory; for one Wilson sequence of massive QCD with six positive, distinct fitted quark masses; and for chiral $SU(5)$ with three generations. The massive-QCD theorem supplies a scaling hierarchy of gauge-invariant fields, calibrated off-diagonal axial and vector divergence identities, meson and odd baryon fields, and a Wightman reconstruction in a selected vacuum. The October pure Yang–Mills assessment has named human authors and group approval. The later summaries, including those for massive QCD and chiral $SU(5)$, were generated by an AI system under human supervision, and the group's index of 25 November 2026 describes their human review as limited. The chiral theory lies outside the vectorlike class reviewed here. Its assessment lists gauge invariance of the chiral measure and the exclusion of mirror degrees of freedom among the outstanding physical checks. The massive-QCD assessment leaves open the identification with conventionally normalized flavour currents, their continuum contact terms and conversion of the fitted masses to a standard scheme. A positive lower bound on the nonvacuum spectrum remains open. [Submissions and assessments](https://github.com/yang-mills-group/submissions) · [Massive-QCD endpoint](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Plata/Massive.lean) · [Chiral $SU(5)$ submission](https://github.com/yang-mills-group/OpenAI-chiral-20261115) · [Mass and current normalization audit](https://github.com/yang-mills-group/QCD/blob/main/docs/mass-current-normalization.md)

For four-dimensional QED no construction with the cutoff removed is known, and the positive one-loop beta function gives no perturbative route to one (Section 13). The QED examples of Sections 4 and 5 use renormalized perturbation theory for hard matching. Near a lepton–antilepton threshold, Coulomb ladders scale as $(\alpha/v)^n$ at relative velocity $v=O(\alpha)$ and must be resummed. The resulting bound-state observables then have an expansion in $\alpha$.

### 3.2 The pion theory

The hadronic side starts from the global symmetry group $G_f$ of the massless gauge theory and the subgroup $H_f$ left unbroken by the vacuum. The low-energy field takes values in $G_f/H_f$, and the construction of Coleman, Wess and Zumino gives the most general Lagrangian on that target compatible with $G_f$, which acts nonlinearly. For Dirac fundamentals with the usual bilinear condensate, the continuous non-Abelian symmetry gives the following two cases. Spectator symmetries and discrete quotients are suppressed in these cosets.

- For $N_c\ge3$ the representation is complex: $G_f=SU(N_f)_L\times SU(N_f)_R$ and $H_f=SU(N_f)_V$. The map $(L,R)\mapsto LR^\dagger$ identifies $G_f/H_f$ with the group manifold $SU(N_f)$, on which $G_f$ acts by $U\mapsto LUR^\dagger$.
- For $N_c=2$ the representation is pseudoreal: the $2N_f$ left-handed Weyl doublets carry $G_f=SU(2N_f)$, broken to $H_f=Sp(2N_f)$. For $N_f=2$ the target is $SU(4)/Sp(4)\simeq S^5$ (Section 7); for $N_f=1$ it is a point.

For a real representation such as the adjoint, the conventional bilinear condensate instead has stabilizer $SO(2N_f)$ in $SU(2N_f)$. The singlet axial current has a colour anomaly at finite $N_c$. In the chirally broken complex-representation theory its anomalous contribution to the singlet squared mass is suppressed at large $N_c$, which motivates $U(N_f)$ in the joint expansion of Section 10. For the usual complex-representation target with $N_f\ge3$, $\pi_5(SU(N_f))=\mathbb Z$. The conventional Wess–Zumino–Witten term has a quantized coefficient, and flavour-anomaly matching fixes its level to $N_c$. The target itself depends on which symmetry the vacuum breaks. The $SU(2)$ target has no continuous ungauged five-form of this type. With two flavours the electromagnetic current has a flavour-singlet component for physical charges, and the anomalous action with external fields gives the $\pi^0\gamma\gamma$ coupling in Section 12. [Coleman, Wess and Zumino, phenomenological Lagrangians](https://doi.org/10.1103/PhysRev.177.2239) · [Witten, global aspects of current algebra](https://doi.org/10.1016/0550-3213(83)90063-9) · [Kaiser, anomalies and the two-flavour Wess–Zumino–Witten term](https://doi.org/10.1103/PhysRevD.63.076010)

In what sense does the resulting quantum theory exist? Three statements can be separated.

1. **At fixed lattice spacing.** Put $U(x)\in SU(N_f)$ on the sites of a finite periodic lattice, weight configurations by $e^{-S_\beta}$ against Haar measure, and take
$$
 S_\beta[U]=-\beta\sum_{x}\sum_{\mu=1}^{4}
 \mathrm{Re\,tr}\big[U(x)\,U(x+\hat\mu)^\dagger\big]
$$
with $\beta>0$. A site term $-h\sum_x\mathrm{Re\,tr}\,U(x)$ with $h>0$ plays the role of the quark mass. The target is compact, so the weight defines a probability measure at every $\beta$, $h$ and finite volume. The nearest-neighbour coupling is reflection positive for reflections in planes between lattice sites, which gives a positive transfer matrix, and compactness gives infinite-volume limits along subsequences. This constructs the displayed spin action at a cutoff. Its positive nearest-neighbour weight by itself supplies neither QCD's anomalous functional in external fields nor its matched low-energy constants. [Fröhlich, Simon and Spencer, reflection positivity for spin models](https://doi.org/10.1007/BF01608557)
2. **In the continuum without interactions.** A free massive field in a representation of $H_f$ satisfies the Osterwalder–Schrader and Wightman axioms. Choosing the tangent representation and masses gives a free reference multiplet with the proposed pion quantum numbers. The nonlinear symmetry realization and pion interactions require further input.
3. **As an effective field theory.** With external sources and the counting $m_q=O(p^2)$, $e=O(p)$, the generating functional $W_{\rm low}[s]$ is defined order by order in $p$. At each order finitely many local counterterms absorb the loop divergences, and the renormalized coefficients are finite parameters. This defines amplitudes as truncated expansions, without a statement about their sum. [Weinberg, phenomenological Lagrangians](https://doi.org/10.1016/0378-4371(79)90223-1) · [Gasser and Leutwyler](https://doi.org/10.1016/0003-4916(84)90242-2)

For nearest-neighbour one-component Ising-type models and the associated scalar $\lambda\phi^4$ models, Aizenman and Duminil-Copin prove Gaussian scaling limits at or near criticality in four dimensions. For weakly coupled $n$-component $|\phi|^4$, Bauerschmidt, Brydges and Slade prove a Gaussian scaling result in their torus limit and obtain logarithmic critical corrections. The fixed-length model with two-flavour target $SU(2)\simeq S^3$ is the $O(4)$ spin model. Taking the quartic coupling to infinity lies outside the weak-coupling theorem. Lattice analyses support Gaussian critical behaviour for the usual action and estimate a cutoff bound at fixed renormalized coupling. They leave open what other field content, actions or ultraviolet dynamics could produce a given chiral expansion. Matching to QCD specifies one microscopic origin for the coefficients. [Aizenman and Duminil-Copin, marginal triviality in four dimensions](https://doi.org/10.4007/annals.2021.194.1.3) · [Bauerschmidt, Brydges and Slade, $n$-component $|\phi|^4$](https://doi.org/10.1007/s10955-014-1060-5) · [Lüscher and Weisz, $n$-component triviality bounds](https://doi.org/10.1016/0550-3213(89)90637-8)

### 3.3 Where spectral input enters

Matching to order $k$ means equality of specified source derivatives through that order in the chosen power counting and subtraction scheme. The remainder is of higher chiral order and may contain logarithms. A uniform error estimate over momenta or a convergent expansion requires an additional argument.

*Symmetry data.* Gauge-invariant tensor contractions, fermion grading and conserved global charges constrain admissible sources independently of the positions of spectral lines. Global anomalies have to be reproduced by the infrared theory. In the conventional broken phase this fixes the anomalous term and the leading $\pi^0\gamma\gamma$ amplitude once the axial residue and charge normalization are specified. The vector-symmetry result of Vafa and Witten uses the hypotheses of a vectorlike theory at $\theta=0$ with positive masses and measure. In the degenerate-flavour case, $\gamma_5$-Hermiticity and positivity also bound the connected off-diagonal bilinear correlators by the corresponding pseudoscalar correlator, up to operator normalizations. Extending that inequality to unequal propagators or disconnected singlet contractions needs a separate argument. The six-flavour construction supplies specific divergence identities in its calibration scheme (Section 3.1). [’t Hooft, anomaly matching](https://doi.org/10.1007/978-1-4684-7571-5_9) · [Vafa and Witten, vector symmetries](https://doi.org/10.1016/0550-3213(84)90230-X) · [Weingarten, QCD inequalities](https://doi.org/10.1103/PhysRevLett.51.1830)

*The low-energy expansion.* Renormalized low-energy constants are coefficients of local operators in a chosen basis and scheme. They can be matched by comparing Euclidean Green functions after treating the common light modes on both sides. For a two-point function with a suitably subtracted dispersion relation, a spectral threshold $s\ge\mu^2>0$ in the part being expanded ensures analyticity for $|p_E^2|<\mu^2$. Ultraviolet subtractions supply contact polynomials. A finite number of inverse spectral moments can exist even when support reaches zero, so finiteness of some Taylor coefficients is weaker than analyticity in a disk. Light-particle cuts must be reproduced to the requested accuracy. Equation (12) gives an explicit example with $\mu^2=4m_e^2$ at one loop, even though photons make the full QED spectrum gapless. Separately, a global gap in a pure vacuum sector yields exponential clustering of connected correlations of appropriately localized observables. [Fredenhagen, cluster theorem](https://doi.org/10.1007/BF01213409) · [Gasser et al., matching chiral Green functions and low-energy constants](https://arxiv.org/abs/0903.0801)

*Particles and scattering.* An atom in the spectral measure of an interpolator identifies a sharp mass and its overlap. Isolation of a massive shell in the relevant charge sector is a standard sufficient hypothesis for constructing scattering states in a massive local theory. In isospin-symmetric two-flavour QCD without photons, the expected lowest continuum in the full $I_3=+1$, $B=0$ sector starts at $2m_\pi$ if pions are the lightest hadrons. The local $J^P=0^-$ pion density has more restrictive quantum numbers. Two spinless pions with total $J=0$ have even parity, so its first allowed purely pionic cut is at $3m_\pi$. A resonance such as parapositronium is described by a pole of an analytically continued amplitude. Even a stable neutral particle can have a sharp spectral mass at a soft-photon threshold without isolation. In Coulomb QED charged states have the additional infrared obstruction of Gauss's law. Section 12 discusses inclusive observables. [Haag, asymptotic conditions and composite particles](https://doi.org/10.1103/PhysRev.112.669) · [Dybalski, massive-particle scattering in the presence of massless particles](https://arxiv.org/abs/hep-th/0412226) · [Bär and Golterman, three-pion contributions to the pseudoscalar correlator](https://doi.org/10.1103/PhysRevD.87.014505)

Section 13 sorts the results of the case sections into these three kinds. Its five-flavour example asks whether a slepton field constructed in one theory can be identified with a meson operator constructed in another. The distinction between constructing a field and identifying its particle content matters on both sides.

### 3.4 The hadronic theory and the mass gap

Suppose a continuum gauge theory has already been reconstructed. A few stable hadrons, their scattering states, and a complete description of all states below a fixed invariant mass are successively stronger spectral claims. One can state the implication for the global gap without assuming a hadronic Lagrangian. An autonomous local theory at arbitrarily short distances is a separate existence question. In fact, a covariant, adjoint-closed family of local meson and baryon interpolators in a continuum Wightman theory already has correlators at all scales. On its vacuum-cyclic subspace these inherit locality, positivity and the spectrum condition. Such a restriction needs no mass gap. Identifying sharp particles in those correlators, or proving equivalence to a separately defined hadron theory, requires additional information.

**Setting.** Let $\mathcal H$ carry a positive-energy Poincaré representation in a chosen vacuum $\Omega$. Write $P^\mu$ for the generators of its translations and $M=(P_\mu P^\mu)^{1/2}$ for invariant mass. For pure colour with Dirac fundamentals we include the gauge-invariant field algebra with its globally charged meson and baryon fields and the charge sectors they generate. Write $Q_f$ for the conserved **net flavour number** of species $f$, so $B=\sum_f Q_f/N_c$. The joint sectors of the available internal charges and the fermion grading reduce $M$. Write $M_c$ for its restriction. A global bound below always refers to the entire stated physical Hilbert space orthogonal to the chosen vacuum vector. A further zero-energy vector in that space would violate (G). The mass cut $E_*$ is a strictly positive invariant-mass scale.

- **(G) Gap.** The physical gap $\Delta_{\rm phys}=\inf\operatorname{spec}(M|_{\Omega^\perp})$ is strictly positive.
- **(S) Isolated shells.** Each member $h$ of a finite, nonempty species list has mass $m_h>0$ and a one-particle subspace on the corresponding mass shell in its charge sector. The mass is an isolated eigenvalue of $M_{c_h}$. Smeared local interpolators of the appropriate grading have projections spanning the chosen one-particle representation, including its polarizations and multiplicities. Degenerate species are counted once each in the one-particle direct sum.
- **(C) Kinematic coverage below $E_*$.** The low-mass spectral subspace satisfies
$$
 \mathbf 1_{[0,E_*)}(M)\,\mathcal H\ \subset\ \mathbb C\,\Omega\oplus\mathcal K ,
$$
where $\mathcal K\perp\Omega$ is a closed translation-invariant subspace whose energy–momentum spectrum is contained in the closure of the nonempty sums $\Sigma=\{p_1+\cdots+p_n\mid n\ge1,\ p_i^2=m_{h_i}^2,\ p_i^0>0\}$. This hypothesis concerns spectral support. Several orthogonal physical states can have the same total four-momentum.

When the incoming and outgoing wave operators exist, write $P_*=\mathbf 1_{[0,E_*)}(M)$. **Scattering completeness below $E_*$** means $P_*\mathcal H=P_*\operatorname{Ran} W^{\rm in}=P_*\operatorname{Ran} W^{\rm out}$, with the Fock vacuum included in both ranges. This implies (C) by taking the nonvacuum part of either range. The ranges can differ above the window.

**Statement 1. Isolated shells give scattering states.** Under the usual massive Haag–Ruelle hypotheses, including locality (graded locality for baryon fields), (G) and (S), there are isometries $W^{\rm in/out}:\mathcal F\to\mathcal H$. Here $\mathcal F$ is the Fock space over the chosen one-particle subspaces, with the appropriate statistics. The isometries intertwine the free and interacting Poincaré representations. The overlap $S=(W^{\rm out})^*W^{\rm in}$ is a contraction. It is unitary on $\mathcal F$ precisely when the two ranges coincide. Indeed $S^*S=(W^{\rm in})^*\Pi^{\rm out}W^{\rm in}$ tests inclusion of the incoming range in the outgoing range, and $SS^*$ tests the reverse inclusion. The same test applies on a common invariant-mass window. Range equality gives unitarity there even if other states orthogonal to both ranges exist. The LSZ reduction formulas use interpolators with nonzero normalized one-particle overlap and recover the corresponding amplitudes from time-ordered correlators. [Haag, composite particles](https://doi.org/10.1103/PhysRev.112.669) · [Hepp, LSZ from Wightman theory](https://doi.org/10.1007/BF01646494) · [Buchholz and Dybalski, scattering theory and completeness](https://arxiv.org/abs/math-ph/0509047)

This construction identifies observables to which a massive hadron theory can be matched, including masses, spins, current residues, form factors and scattering amplitudes. The residues $\langle\Omega|A_\mu(0)|\pi,p\rangle$ and $\langle\Omega|P(0)|\pi,p\rangle$ define $F_\pi$ and $G_\pi$ for appropriately normalized sources. Writing (7) for a subset of the low-energy amplitudes additionally uses the chiral symmetry realization and a momentum expansion. Haag–Ruelle provides states and matrix elements inside the microscopic theory. It supplies no all-energy action for separate meson and baryon variables.

**Statement 2. Kinematic coverage gives a gap.** If (C) holds and $m_{\min}=\min_h m_h>0$, then $\Delta_{\rm phys}\ge\min(m_{\min},E_*)$. This uses neither isolated shells nor scattering theory. If the lightest listed mass is actually present and $E_*>m_{\min}$, the bound is an equality.

*Proof.* Let $p=p_1+\cdots+p_n\in\Sigma$. For future-pointing timelike vectors the reverse triangle inequality gives
$$
 \sqrt{p^2}\ \ge\ \sum_{i=1}^n\sqrt{p_i^2}
 \ =\ \sum_{i=1}^n m_{h_i}\ \ge\ m_{\min}.
$$
By continuity the inequality holds on $\overline\Sigma$, hence $\mathcal K\subset\mathbf 1_{[m_{\min},\infty)}(M)\mathcal H$. Condition (C) now gives
$$
\mathbf 1_{[0,\,\min(m_{\min},E_*))}(M)\,\mathcal H\ \subset\ \mathbb C\,\Omega .
$$
This proves the bound. If $E_*\le m_{\min}$, (C) already asserts that the vacuum is the only state below $E_*$. In an application to QCD the dynamical step is to establish coverage on the full low-mass subspace. $\square$

Correlators of a chosen family of fields determine its vacuum-cyclic subspace. Tensoring the theory with an independent free field of arbitrarily small mass leaves all correlators of the original fields tensored with the identity unchanged. The larger local field algebra is still cyclic on the product vacuum. Reeh–Schlieder concerns the full local algebra and does not establish cyclicity of a specified hadronic family. An inference about the full gap therefore requires independent control of states invisible to the matched sources. Section 15 gives one finite-volume test in a spatial-momentum sector. Uniform estimates and a controlled limit are needed to pass from that test to a continuum statement. The project expresses the target as $e^{-\ell H}\le qI$ on the complement of the ground space at fixed physical $\ell>0$, with $0<q<1$. Spectral calculus gives an energy bound $-\log(q)/\ell$ above that ground space. For (G) in the chosen vacuum representation, its zero-energy space must also be exactly $\mathbb C\Omega$. [Reeh and Schlieder](https://doi.org/10.1007/BF02787889) · [Project matching test](https://github.com/arivero/piongap/blob/main/README.md#the-matching-test)

**Statement 3. Two converse implications fail.** (G) does not imply (S), and (G) together with (S) does not imply (C) for a specified species list.

- A generalized free field whose Källén–Lehmann measure is continuous with support $[\Delta^2,\infty)$ satisfies the Wightman axioms and (G). Its mass operator has no eigenvalue other than $0$, so it has no one-particle state of sharp positive mass.
- The tensor product of a free field of mass $m$ with such a generalized free field supported in $[\mu^2,\infty)$, where $m<\mu<\min(2m,E_*)$, satisfies (G) with $\Delta_{\rm phys}=m$ and (S) for one species. For this species $\Sigma$ contains the shell $p^2=m^2$ and the region $p^2\ge4m^2$, and nothing in between. The vectors $\Omega_1\otimes\psi$, with $\psi$ a state of the generalized free factor of invariant mass in $(\mu,\min(2m,E_*))$, are therefore not covered, and (C) fails; they are also orthogonal to every scattering state of the particle.

Even (S) and (C) together need not imply scattering completeness. Take two independent free fields of masses $m$ and $m_X$ with $2m<m_X<E_*$, listing only the $m$ particle. Every future timelike vector of invariant mass at least $2m$ is a sum of two on-shell $m$ momenta. Hence (C) holds with $\mathcal K=\Omega^\perp$, including on the $X$ shell. The one-$X$ states are orthogonal to all scattering states made from the listed species. Conversely, placing the spectator above $E_*$ leaves even full scattering completeness for the light field below $E_*$ intact while changing the ultraviolet theory. This locates the missing information in both proposed inferences.

![Two theories can have the same set of allowed total four-momenta and different states. A second free particle of mass $2.6m$ lies inside the continuum of the listed $m$ particles. Its shell is orthogonal to their scattering states. The horizontal bands show kinematic support, not spectral density.](figures/spectral-coverage.png)

In two dimensions Glimm, Jaffe and Spencer established the particle structure of weakly coupled $P(\phi)_2$ models, with an isolated vacuum and one-particle mass. Spencer and Zirilli obtained restricted scattering results in the two-particle region. [Greenberg, generalized free fields](https://doi.org/10.1016/0003-4916(61)90032-X) · [Glimm, Jaffe and Spencer, particle structure of $P(\phi)_2$](https://doi.org/10.2307/1970959) · [Spencer and Zirilli, scattering and bound states](https://doi.org/10.1007/BF01608631)

**Statement 4. A light pion gives an upper bound on the gap.** There is also a weaker spectral statement that uses only the calibrated fields. For distinct flavours put $b=m_i+m_j>0$ and take $P=P^R_{ij}$ in the release's identity $\partial_\mu A^\mu=bP$. Positivity of the vacuum Wightman two-point matrix and Lorentz covariance imply that the mass-squared measure of $\langle\Omega|P^\dagger(x)P(0)|\Omega\rangle$ satisfies, for every finite $s_0>0$,
$$
 \rho_P(\{0\})=0,\qquad
\int_{(0,s_0]}\frac{d\rho_P(s)}{s^2}<\infty .
$$
To see the inverse power of $s$, the mixed vector–scalar measure at nonzero momentum is proportional to $p^\mu$. Contracting with momentum gives zero on the nonzero null cone and also at the origin. By the Ward identity the result, up to a Fourier phase, equals $b$ times the scalar measure. For $s=p^2>0$, positivity of the $A^0,P$ matrix gives $dW_{A^0A^0}\ge b^2(p^0)^2dW_{PP}/s^2$. Integrating over a compact spatial-momentum annulus away from $\mathbf p=0$ gives the displayed integral. At zero spatial momentum $C_P(t)=\int e^{-t\sqrt{s}}\,d\rho_P(s)/(2\sqrt{s})=o(t^{-3})$. With $d\lambda=s^{-2}d\rho_P$ the small-$s$ integrand of $t^3C_P(t)$ is $\tfrac12(t\sqrt{s})^3e^{-t\sqrt{s}}d\lambda$, so dominated convergence applies. A local generalized free field with $A^\mu=\partial^\mu\Phi$ and $P=\Box\Phi/b$ can satisfy the same conditions with support down to zero. The statement rules out a massless pole coupled to this density.

If $P$ interpolates a sharp pion, the same identity gives $bG_\pi=F_\pi m_\pi^2$ with consistent current and density normalizations. In the conventional chirally broken two-flavour theory with $e=0$, let $\Sigma_0=-\tfrac12\langle\bar u u+\bar d d\rangle_{m=0}>0$ be the condensate **per flavour** in the quark-mass scheme, and set $B=\Sigma_0/F^2$. The leading-order mass parameter obeys
$$
M_0^2=B(m_u+m_d),\qquad F^2 M_0^2=(m_u+m_d)\Sigma_0 .
$$
For $m_u=m_d$, the one-loop formula is $m_\pi^2=M_0^2+[M_0^4/(32\pi^2F^2)]\log(M_0^2/\Lambda_3^2)+O(p^6)$, where the remainder denotes chiral order and $\Lambda_3$ includes the analytic counterterm. Thus a sharp pion gives $\Delta_{\rm phys}\le m_\pi$, whether or not a lighter state exists in another channel. Any proven spectral lower bound must therefore be at most $m_\pi$ along this family. It may vanish faster. [Project Ward-identity note](https://github.com/arivero/piongap/blob/main/ward-spectral-weight.md) · [Gell-Mann, Oakes and Renner](https://doi.org/10.1103/PhysRev.175.2195) · [FLAG, two-flavour pion masses and decay constants](https://doi.org/10.1140/epjc/s10052-019-7354-7)

A version of the argument needs no particle pole. Suppose that along a family $m\to0$, a connected vacuum **Wightman** two-point function converges in tempered distributions and its limit has spectral support at arbitrarily small invariant mass. There can be no positive lower bound uniform along that family.

*Proof.* If $\Delta_{\rm phys}(m)\ge\Delta_0>0$ along a subsequence, all its Fourier transforms are supported in the same closed set $\{p:p^0\ge0,\ p^2\ge\Delta_0^2\}$. Testing against functions supported in the complement gives zero also in the distributional limit. This contradicts the assumed support. $\square$

Anomaly matching constrains the response of the infrared theory to background fields. With an anomalous flavour symmetry, a unique trivially gapped symmetry-preserving vacuum cannot reproduce that response on its own. Identifying that response with a Goldstone pole requires the broken phase, and matching it with massless baryons requires assumptions about confinement and the infrared particle content. Gapless continuum dynamics can also carry anomaly information. In the conventional multi-flavour broken phase, the pion bound above applies to a family of theories with the requisite light-mass limit. The released massive-QCD theorem treats fitted positive masses and does not construct such a chiral family. Pure Yang–Mills theory and finite-$N_c$ one-flavour QCD have no nonanomalous nonsinglet axial symmetry that would impose the same bound. [’t Hooft, anomaly matching](https://doi.org/10.1007/978-1-4684-7571-5_9) · [Frishman et al., the anomaly and the bound-state spectrum](https://doi.org/10.1016/0550-3213(81)90268-6) · [Coleman and Grossman, anomaly condition from analyticity and unitarity](https://doi.org/10.1016/0550-3213(82)90028-1)

**Sectors and positivity.** The full gap is the infimum of the nonvacuum spectral edges over all sectors. In phenomenological light-quark QCD the charged pion and the nucleon are the expected lightest states in their respective charge sectors. Establishing their ordering is a spectral question. Mesonic sources with $B=0$ have zero overlap with $B=1$ states. Under its degeneracy and positivity hypotheses, the Weingarten argument bounds nonsinglet meson correlators in terms of the pion correlator and hence orders the corresponding spectral edges when the asymptotic rates exist. The original baryon bound uses six or more degenerate flavours for $N_c=3$. For two degenerate flavours Cohen obtains $M_N\ge N_c m_X/(2I_X)$ for some isospin-carrying state $X$. Identifying the minimizing state with the pion takes further input. Disconnected singlet contractions and pure-glue observables fall outside that bilinear comparison. A proof for the whole Hilbert space must cover all accessible sectors. [Weingarten, QCD inequalities](https://doi.org/10.1103/PhysRevLett.51.1830) · [Cohen, nucleon mass bound](https://arxiv.org/abs/hep-ph/0304024)

**Finite volume.** A periodic spatial box breaks boost covariance. At fixed spatial momentum, typically zero, one studies transfer-Hamiltonian energies above the vacuum. A finite-volume regulator with discrete low spectrum gives an energy projector and an overlap test for a chosen set of interpolators. Individual scattering levels coalesce into continua as $L\to\infty$. In a massive theory the finite-volume mass shift of a stable particle is exponentially small at large $L$, under Lüscher's hypotheses. Applying that formula already presupposes spectral information. A constructive gap argument requires independent bounds uniform in the relevant cutoff and volume limits. [Lüscher, volume dependence of stable-particle masses](https://doi.org/10.1007/BF01211589)

**Two dimensions.** In the massless one-flavour Schwinger model the physical local sector in a chosen $\theta$ vacuum is equivalent to a free scalar of mass $e/\sqrt\pi$. Its Fock space is complete at every invariant mass and its gap is independent of $\theta$. Turning on a fermion mass gives a normal-ordered cosine in addition to the gauge-induced quadratic potential. The bosonization identity persists, but the interacting spectrum depends on the parameters. At $\theta=\pi$ there is evidence for an Ising critical point at finite fermion mass. In two-dimensional large-$N_c$ QCD, the ’t Hooft equation determines the **squared** masses of planar mesons. For positive light masses the lowest meson mass is the square root of its lowest eigenvalue, and for equal quark masses this squared mass vanishes linearly as $m_q\to0$. The planar meson calculation has a different scope from completeness of all sectors at finite colour rank. [Lowenstein and Swieca](https://doi.org/10.1016/0003-4916(71)90246-6) · [Coleman, massive Schwinger model](https://doi.org/10.1016/0003-4916(76)90280-3) · [’t Hooft, two-dimensional mesons](https://doi.org/10.1016/0550-3213(74)90088-1) · [Byrnes et al., critical behaviour in the massive Schwinger model](https://doi.org/10.1103/PhysRevD.66.013002)

**What a proof needs.** For a proposed description of massive QCD by pions and nucleons, the tasks depend on the observable.

1. Specify the continuum gauge theory, its charges and the source normalization. The release gives one six-flavour construction in its own calibration scheme.
2. To identify stable pions and nucleons and construct their ordinary massive scattering states, establish the required one-particle subspaces, overlaps and scattering hypotheses in their charge sectors.
3. To claim completeness below $E_*$, prove that all states there lie in both scattering ranges, including every relevant singlet, glue and baryon sector. With only strictly positive particle masses and a finite list this already implies (G) by Statement 2.
4. To match (7) to fixed chiral order, establish the symmetry realization, the separation of scales appropriate to the chosen observables, and the matching of their light singularities and local terms. The expansion involves momenta and $m_\pi$ relative to the relevant heavy scales and $4\pi F$. A proof of asymptotic completeness in every sector is a stronger goal.

For a family of chirally broken theories the pion mass can tend to zero while non-Goldstone scales stay finite. This permits a low-energy expansion even as the global gap closes. A derivation of the complete low-mass spectrum in one continuum gauge theory, if achieved, would still leave open whether independent hadronic fields give a local description of that theory at all energies.

### Solved exercises

**3.1 • Testing the Ward bound against a soft continuum.** Suppose $d\rho_P(s)=c\,s^\nu ds$ near $s=0$, with $c>0$ and tempered high-energy behaviour. For which $\nu$ is the inverse moment in Statement 4 finite? Obtain the leading large-$t$ power.

*Solution.* The integral at zero behaves as $\int_0 s^{\nu-2}ds$, finite exactly when $\nu>1$. Changing variables to $E=\sqrt{s}$ in $C_P(t)$ gives the leading term $c\,\Gamma(2\nu+1)t^{-(2\nu+1)}$. Every $\nu>1$ satisfies $o(t^{-3})$ while the support still reaches every neighbourhood of zero. The Ward bound alone allows a gapless continuum.

**3.2 • Unitarity inside an incomplete channel.** Take two independent free fields of masses $m$ and $2.6m$ in the same internal charge sector. List only the first species and choose $E_*=3m$. Determine the projected scattering operator, the kinematic coverage test (C), and scattering completeness.

*Solution.* Incoming and outgoing wave operators for the first species have the same range, its ordinary Fock space tensored with the second vacuum. Hence their overlap is the identity. The $2.6m$ shell also lies in the set of total momenta of two particles of mass $m$, so (C) holds. A packet containing one particle of mass $2.6m$ is orthogonal to the listed Fock space. Completeness below $3m$ fails despite exact elastic unitarity.

## 4. One electron in electrodynamics

A massive electron supplies a tractable comparison between a photon effective action at small external energy and a neutral bound-state resonance at timelike energy near twice the electron mass. Their expansions use different degrees of freedom. In the massless theory the electron threshold reaches zero.

**Microscopic theory and scales.** Set $g_s=0$ in (1), take one electron $\psi$ of electric charge $-e$, and write ${\cal L}=-F^2/4+\bar\psi(i\!\not D-m_e)\psi$. At weak coupling $\alpha=e^2/(4\pi)$ the electron–positron threshold is $2m_e$. In the spin-singlet ground state of positronium the reduced mass is $m_e/2$, the Bohr radius is $2/(m_e\alpha)$, and the leading binding energy is $m_e\alpha^2/4$. The local density $P_e=\bar\psi i\gamma_5\psi$ has the neutral $0^{-+}$ quantum numbers of parapositronium. We call this channel the pion analogue. It arises from Coulomb binding; no nonsinglet chiral symmetry stands behind it, and there is no Goldstone manifold.

**Low energy around zero.** For external photon momenta $|p|\ll m_e$, integrating out the charged fermion gives the photon action. In Heaviside–Lorentz units its leading one-loop four-photon terms are
$$
\begin{aligned}
{\cal L}_\gamma={}&-\tfrac14 F^2+\frac{\alpha^2}{90m_e^4}\Big[(F_{\mu\nu}F^{\mu\nu})^2\\
&+\tfrac74(F_{\mu\nu}\widetilde F^{\mu\nu})^2\Big]+\cdots .
\end{aligned}
\tag{2}
$$
The on-shell light-by-light amplitude matches these coefficients. The ellipsis includes higher derivatives, higher powers of the field and radiative corrections. Soft photons give zero global gap in infinite volume. If the electron is massless, the charged field also remains light at weak coupling, and both the expansion in $p/m_e$ and the nonrelativistic Bohr hierarchy lose their defining scale. Massless one-flavour QED in four dimensions has no exact Schwinger-model mass formula. [Schwinger, one-loop vacuum polarization in a background field](https://doi.org/10.1103/PhysRev.82.664)

**Low energy around the neutral pole.** NRQED keeps nonrelativistic electron and positron fields, Coulomb exchange, transverse photons and short-distance annihilation operators. It yields the $S$-wave density at the origin $|\psi_{1s}(0)|^2=m_e^3\alpha^3/(8\pi)$. The spin-singlet threshold annihilation coefficient is $(\sigma v_{\rm rel})_{2\gamma}=4\pi\alpha^2/m_e^2$ at tree level. Their product gives $\Gamma_{\rm para}=m_e\alpha^5/2$ at leading order. The same matrix element also has a *pole description* with a canonically normalized pseudoscalar $P$:
$$
\begin{aligned}
{\cal L}_{P,\gamma}={}&\tfrac12(\partial P)^2-\tfrac12 M_P^2 P^2-\tfrac14 F^2\\
&-\tfrac{g_{P\gamma\gamma}}4\,P F_{\mu\nu}\widetilde F^{\mu\nu}+\cdots,\\
\frac{|g_{P\gamma\gamma}|^2 M_P^3}{64\pi}={}&\frac{m_e\alpha^5}{2}\,[1+O(\alpha)] .
\end{aligned}
\tag{3}
$$
To this accuracy the pole energy on continuation through the decay cut is $M_P-i\Gamma_P/2$, with $M_P=2m_e-m_e\alpha^2/4+\cdots$. The field $P$ is useful over residual energies small compared with the distance to neighbouring resolved levels. A real stationary mass eigenvalue for an exactly stable $P$ would miss the decay. The dimension-five vertex in (3) parametrizes the on-shell two-photon form factor near the pole. Each decay photon has energy about $M_P/2$. The small expansion variable is the displacement from the pole, so this vertex and the four-soft-photon expansion in (2) refer to different kinematics.

The two daughters are **photons**, and no other two-body channel is open. A particle of mass $M>0$ cannot decay on shell into two copies of itself, whose invariant mass is at least $2M$. In a parity-conserving theory a spin-zero pseudoscalar also cannot decay into two spin-zero pseudoscalars: angular momentum forces an $S$ wave, which has positive parity. At small $\alpha$ the width carries the power $\alpha^5$, so a single-field description holds for a long but finite time. Once photons are discarded, a width can still be encoded by a complex self-energy, at the price of an open description for $P$. The full time evolution also contains the two-photon continuum. [Adkins et al., matching and the two-photon decay of parapositronium](https://arxiv.org/abs/hep-ph/0305251)

The two effective descriptions organize the threshold amplitude in different ways. In NRQED the kinetic terms are
$$
 \sum_{a=e^-,e^+}\psi_a^\dagger\Big(iD_t+\frac{\mathbf D_a^2}{2m_e}\Big)\psi_a-\tfrac14F^2,
$$
with opposite charges in $D_a$. If hard annihilation photons are integrated out of this threshold theory, a local spin-singlet four-fermion operator $(\psi_+\psi_-)^\dagger_{S=0}(\psi_+\psi_-)_{S=0}/m_e^2$ has a complex matching coefficient. Its imaginary part gives the same inclusive width as (3). Keeping the decay photons in (3) instead describes the outgoing state explicitly. The annihilation effect must be matched once. The unknown short-distance coefficient in the threshold theory and the mass and coupling of the pole theory come from the same Dirac QED amplitude.

### Solved exercises

**4.1 • The lifetime compared with the binding time.** Use the leading parapositronium binding energy and two-photon width to estimate the number of binding times $1/E_B$ in one lifetime.

*Solution.* With $E_B=m_e\alpha^2/4$ and $\Gamma=m_e\alpha^5/2$, the ratio is $(1/\Gamma)/(1/E_B)=1/(2\alpha^3)$. For $\alpha\simeq1/137$ this is about $1.3\times10^6$. A narrow resonance can therefore exhibit a well-defined binding scale while its exact time evolution still includes decay photons.

**4.2 • What does the photon effective action measure?** Find the low-frequency scaling of the four-photon amplitude and the elastic cross section from (2) at a generic fixed angle. Identify the scale that limits the expansion.

*Solution.* Each on-shell field strength supplies one external momentum. Thus $\mathcal M\sim\alpha^2\omega^4/m_e^4$, and two-body flux and phase space give $\sigma\sim|\mathcal M|^2/\omega^2\sim\alpha^4\omega^6/m_e^8$. The omitted charged scale controls the expansion for $\omega\ll m_e$. The physical Coulomb photon remains massless throughout.

## 5. An electron and a muon

Two equal electric charges permit neutral diagonal and off-diagonal bilinears. The off-diagonal ones carry relative lepton number. In electrodynamics with weak interactions switched off that number is conserved even when the lepton masses differ.

Use ${\cal L}=-F^2/4+\sum_{f=e,\mu}\bar\ell_f(i\!\not D-m_f)\ell_f$, $Q=-{\bf 1}_2$. For both masses nonzero and $|p|\ll\min(m_e,m_\mu)$ the leading coefficient in (2) acquires the sum $m_e^{-4}+m_\mu^{-4}$ in place of $m_e^{-4}$ at one loop. In the actual hierarchy $m_e\ll |p|\ll m_\mu$, the electron belongs in the effective Lagrangian and the heavy-muon loop can still be expanded. If either mass is taken to zero, its charged field cannot be integrated out around zero momentum. With two massless flavours of equal charge the nonsinglet axial currents have no electromagnetic anomaly, since $\mathrm{tr}(\tau^aQ^2)=0$ for $Q\propto{\bf 1}$. In weakly coupled QED in the Coulomb phase, perturbation theory gives no chiral condensate that would turn this symmetry into a triplet of Goldstone bosons.

**Near the bound-state thresholds.** The sources $P_{ij}=\bar\ell_j i\gamma_5\ell_i$ are electrically neutral. $P_{ee}$ and $P_{\mu\mu}$ carry zero net lepton number of each species, and both can annihilate into common channels. $P_{e\mu}$ and $P_{\mu e}$ carry opposite nonzero relative numbers. States of photons alone have zero relative number, so they do not occur in either off-diagonal sector. The lowest muonium state, with weak decays switched off and at zero temperature, is therefore stable against electromagnetic annihilation in vacuum. Its Coulomb binding begins at $\mu_r\alpha^2/2$, $\mu_r=m_e m_\mu/(m_e+m_\mu)$. Excited levels may radiate to lower states. Even the neutral ground state shares its spectral threshold with states containing that atom and arbitrarily soft photons, so stability against decay does not give isolation by an interval. True muonium ($\mu^+\mu^-$) belongs to the diagonal sector; its allowed annihilation channels also depend on spin and charge conjugation.

For a narrow energy window around specified spin-zero poles use real fields $P_e,P_\mu$ and a complex muonium field $X$ carrying the relative charge. A convenient quadratic and radiative Lagrangian is
$$
\begin{aligned}
{\cal L}_{\rm res}={}&-\tfrac14 F^2+\tfrac12\,\partial P^T Z\,\partial P-\tfrac12P^T{\cal M}^2P\\
&+|\partial X|^2-M_X^2|X|^2-\tfrac14(g^T P)\,F\widetilde F+\cdots,
\end{aligned}
\tag{4}
$$
with $P=(P_e,P_\mu)^T$. Keep the poles resolved in the chosen window. The density-correlator matrix can fix pole positions and source residues once the source normalization is specified. The matrices $Z,\mathcal M^2$, the source couplings and the self-energy decomposition depend on the choice of fields. Two-photon amplitudes determine the physical radiative residues. The relative-charge sector determines $M_X$. For equal masses and charges define $P_\pm=(P_e\pm P_\mu)/\sqrt2$. Flavour exchange gives $\Pi_{+-}=0$ in a symmetric vacuum, yet $\Pi_{e\mu}=(\Pi_{++}-\Pi_{--})/2$ can be nonzero. Annihilation through common photon states already contributes to the flavour-basis cross correlator at equal masses. Unequal masses permit mixing between the exchange-even and exchange-odd combinations themselves. Conservation of relative lepton number separates both combinations from $X$.

With both elementary species of the same unit electric charge, a **local** neutral matter monomial has as many fermion as antifermion factors. It can carry relative flavour, but it has zero total net lepton number. There is no colour determinant producing a baryon of several same-sign fundamental charges in this model. Charged states with their electric dressing, photons, neutral atoms and multiparticle continua remain part of the full theory. A list of neutral pseudoscalars therefore addresses a selected spectrum.


Appendix A follows the two diagonal leptonium sources through their common two-photon channel and compares this with neutral-pseudoscalar mixing in QCD.

### Solved exercises

**5.1 • Which atom has the larger binding energy?** Compare the leading $1S$ binding energies of ordinary muonium and positronium. Can the more deeply bound of the two annihilate into pure photons?

*Solution.* Their reduced masses are $m_e m_\mu/(m_e+m_\mu)$ and $m_e/2$. The ratio of binding energies is $2m_\mu/(m_e+m_\mu)$, close to two for $m_\mu\gg m_e$. The mixed atom carries $(Q_e,Q_\mu)=(1,-1)$ in net lepton-number units. Pure photons carry $(0,0)$, so the annihilation amplitude vanishes in QED.

**5.2 • A nonzero cross correlator at exact flavour symmetry.** At one Euclidean momentum suppose the two diagonal combinations $P_\pm$ have subtracted correlators $\Pi_{++}=5u$ and $\Pi_{--}=3u$ in common units. Compute the matrix in the $P_e,P_\mu$ basis. Is exchange symmetry broken?

*Solution.* Symmetry gives $\Pi_{+-}=0$. Rotating back gives $\Pi_{ee}=\Pi_{\mu\mu}=4u$ and $\Pi_{e\mu}=\Pi_{\mu e}=u$. The matrix commutes with flavour exchange. An off-diagonal entry between species-labelled sources is compatible with exact symmetry because the two irreducible channels need not have identical dynamics.

## 6. Two colours with one Dirac flavour

A two-quark colour singlet exists by the antisymmetric colour tensor. For one species its local scalar operator vanishes. A vector diquark is allowed and can be studied beside singlet pseudoscalar and gluonic sources.

Take ${\cal L}=-G^2/4+\bar q(i\!\not D_c-m)q$, with $q$ an $SU(2)_c$ doublet. The invariant tensor $\epsilon_c=i\sigma_2$ identifies the conjugate representation with the fundamental. In Weyl notation combine $q_L$ and $\epsilon_c C\bar q_R^T$ into two left-handed doublets. The nonanomalous continuous flavour symmetry at $m=0$ is $SU(2)$ acting on this pair. A conventional bilinear condensate and a real Dirac mass preserve $Sp(2)=SU(2)$, so the coset has dimension zero. The flavour-singlet axial current is anomalous. There is consequently **no symmetry-required Goldstone pion**, even at $m=0$. A pseudoscalar singlet $\eta\sim\bar q i\gamma_5q$ can nevertheless be interpolated and measured. Purely gluonic scalar and pseudoscalar sources should also be tested.

Give a quark global baryon number $1/2$. A colour-antisymmetric $qq$ operator then carries $B=1$. The local scalar candidate $q^T(C\gamma_5)\epsilon_c q$ vanishes for identical flavours: spin and colour tensors are both antisymmetric, so their product is symmetric under interchange of the two combined indices, and anticommuting fields annihilate that contraction. $C\gamma_\mu$ has the opposite transpose symmetry, which permits a vector diquark. The vector diquark, its antiparticle and the neutral vector meson form a flavour triplet when the vacuum preserves the global $SU(2)$. The local operators $\bar q\gamma_\mu q$ and $q^TC\gamma_\mu\epsilon_c q$, with its conjugate, are up to normalization the three Noether currents of that $SU(2)$, so the triplet structure of their correlators follows from the Ward identities of an unbroken symmetry. For the Witten anomaly of the colour gauge group, one Dirac fundamental counts as an even number of Weyl doublets. Every hadron here is a colour singlet. The neutral member of the flavour triplet has $B=0$, while the diquark and antidiquark have $B=+1$ and $B=-1$. With the conventional intrinsic quark parity $q(t,\mathbf x)\mapsto\gamma^0q(t,-\mathbf x)$, the spatial vector meson has $J^P=1^-$ and the spatial diquark has $J^P=1^+$. Their common spin and flavour degeneracy are compatible with these parity assignments. [Francis, Hudspith, Lewis and Tulin, one-flavour operators and spectrum](https://arxiv.org/abs/1610.10068)

A possible **resonance EFT** in a window containing stable or narrow poles uses
$$
\begin{aligned}
{\cal L}_{\rm res}={}&\tfrac12(\partial\eta)^2-\tfrac12M_\eta^2\eta^2
-\tfrac14 R_{\mu\nu}^aR^{a\mu\nu}\\
&+\tfrac12 M_R^2 R_\mu^aR^{a\mu}+{\cal L}_{\rm int},
\end{aligned}
$$
with $R_{\mu\nu}^a=\partial_\mu R_\nu^a-\partial_\nu R_\mu^a$. $R_\mu^a$ is an interpolating massive vector triplet, and a complex combination gives the baryon. Fit the poles and residues in pseudoscalar, vector and diquark correlators, including disconnected singlet contractions. Spin, exact charges and parity constrain ${\cal L}_{\rm int}$; they do not fix its coefficients. In the heavy-quark limit the low source-free vacuum window can instead be governed by glue, with the quark determinant matched to Yang–Mills theory plus inverse-mass corrections. A baryon sector still needs a baryonic source. No meson-only result for all energies follows from pseudoreality.

### Solved exercises

**6.1 • Why the one-flavour scalar diquark vanishes.** Show that $q^T Kq$ depends only on the antisymmetric part of $K$. Use this to test the scalar and vector colour-singlet candidates.

*Solution.* Interchanging the Grassmann variables gives $q^TKq=-q^TK^Tq$, hence $q^T Kq=q^T(K-K^T)q/2$. The spin factor $C\gamma_5$ and the colour tensor $\epsilon_c$ are both antisymmetric. Their product in spin–colour space is symmetric. For $C\gamma_\mu$ the spin factor is symmetric, making the product antisymmetric and the vector contraction admissible.

**6.2 • What can a triplet degeneracy prove?** In an unbroken global $SU(2)$ vacuum, let $J_\mu^a$ be a triplet of currents. Determine the flavour structure of their two-point spectral measure. Does this force a stable vector baryon?

*Solution.* Invariance permits only $\delta^{ab}$ times a common Lorentz-tensor measure. If one component has a sharp pole, its symmetry partners have the same mass and a symmetry-related residue. A common continuum measure also obeys the identity. The group theory by itself supplies neither a pole nor its isolation.

## 7. Two colours with two light Dirac flavours

Pseudoreality and two flavours give a five-dimensional Goldstone manifold in the usual chirally broken phase. The pion and the scalar diquark then test the same pattern of symmetry breaking in different quark-number sectors.

Now $q=(u,d)$ in the same colour doublet and $M=\mathrm{diag}(m_u,m_d)$. At $m_u=m_d=0$ the two left-handed doublets and the conjugates of the right-handed doublets form a flavour four. Assuming the usual condensate in infinite volume, its stabilizer is $Sp(4)$ inside $SU(4)$. Here $Sp(4)$ denotes the compact symplectic group on a four-dimensional complex fundamental. The dimension difference $15-10=5$ counts the Goldstone directions. They consist of three pseudoscalar mesons of $B=0$ and the scalar $u^TC\gamma_5\epsilon_c d$ and its conjugate, with $B=\pm1$. The second flavour supplies the antisymmetry missing in Section 6. At equal small positive masses the five become a degenerate pseudo-Goldstone multiplet while the exact vectorlike symplectic symmetry remains. Finite-volume levels and the infinite-volume order parameter should be distinguished. [Kogut et al., symmetry analysis and effective Lagrangian](https://arxiv.org/abs/hep-ph/0001171) · [Lewis, Pica and Sannino, lattice spectra and diquark correlators](https://arxiv.org/abs/1109.3513)

To write the action take $J=\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)$ and $\Sigma=VJV^T$, $V\in SU(4)$. Thus $\Sigma$ is antisymmetric and unitary, with fixed Pfaffian, and transforms as $\Sigma\mapsto g\Sigma g^T$. For a real mass matrix define the mass spurion $\chi=2B_\Sigma\left(\begin{smallmatrix}0&M\\-M^T&0\end{smallmatrix}\right)$ in the same representation. One normalization of the leading Lagrangian is
$$
 {\cal L}_2=\frac{F_\Sigma^2}{8}\mathrm{tr}(\partial_\mu\Sigma\,\partial^\mu\Sigma^\dagger)
 +\frac{F_\Sigma^2}{4}\mathrm{Re\,tr}(\chi^\dagger\Sigma)+\cdots . \tag{5}
$$
Expanding at $J$ with $M=mI$ gives $m_{\rm PG}^2=2B_\Sigma m$ at leading order after canonical normalization. $F_\Sigma$ must be matched to the chosen normalization of a broken current. The vacuum derivative with respect to the mass fixes the condensate convention, and the slope of the common squared mass fixes $B_\Sigma$. Correlators in both $B=0$ and $B=1$ sectors test the predicted degeneracy. A trial space built entirely from baryon-number-zero quark–antiquark mesons would miss two members of this *same* light multiplet. For unequal positive masses and $e=0$, separate $SU(2)$ rotations act on each flavour and its charge conjugate. The five decompose as $(\mathbf2,\mathbf2)\oplus(\mathbf1,\mathbf1)$. The quartet contains the off-diagonal mesons and the diquark pair, so its degeneracy can persist even when its mass separates from the singlet. For both masses much heavier than the confinement scale, the chiral counting in (5) ceases to apply. The pion theory of Section 3.2 for this case is the sigma model on $S^5$, with $\mathrm{Re\,tr}[\Sigma(x)\Sigma(x+\hat\mu)^\dagger]$ as its lattice coupling. Since $H^5(S^5,\mathbb Z)=\mathbb Z$, this target also admits a quantized Wess–Zumino term that matches the microscopic $SU(4)$ flavour anomaly. Equation (5) displays only the leading parity-even terms. [Wess–Zumino–Witten terms in symplectic QCD](https://doi.org/10.1007/JHEP10(2024)099)

The project's two-flavour Wilson box measures a flavour-charged meson and a glue observable. Its use of the two-flavour determinant matters for sea dependence, but an effective-mass reading at one time on a finite box does not establish a chiral coset or prove spectral completeness. The zero-density correlator identity and a comparison using both source types are more direct tests of the proposed pion–diquark matching. [Finite Wilson calculation and replay data](https://github.com/arivero/piongap/blob/e605f87/wilson-determinant-box.md)

### Solved exercises

**7.1 • Counting the light directions.** Derive $\dim[SU(2N_f)/Sp(2N_f)]$ in the symplectic convention of the text. Evaluate it for one and two flavours.

*Solution.* Subtraction of $N_f(2N_f+1)$ from $4N_f^2-1$ gives $2N_f^2-N_f-1$. The results are zero and five. In the two-flavour case the three mesons account for only three directions. The diquark and its conjugate supply the remaining two real components.

**7.2 • A normalization check on (5).** Take degenerate masses and set $\Sigma=e^{itX/F_\Sigma}J$, $X=\mathrm{diag}(1,-1,1,-1)$. Determine the canonical kinetic term and the squared mass for $t$.

*Solution.* The generator satisfies $XJ=JX^T$ and $\mathrm{tr}X^2=4$. The kinetic part is $\tfrac12(\partial t)^2$. Since $\chi=2B_\Sigma mJ$, the potential term in the Lagrangian is $2F_\Sigma^2B_\Sigma m\cos(t/F_\Sigma)$. Its quadratic term is $-B_\Sigma mt^2$, hence $m_t^2=2B_\Sigma m$.

## 8. Adding electric charge to two colours

A photon distinguishes the meson built from a quark and an antiquark from a diquark built from two quarks. A colour singlet can carry electric charge, and a neutral local source can still couple to soft photons.

Use (1) with $N_c=2$, two Dirac doublets and $Q=\mathrm{diag}(q_u,q_d)$. Weakly gauge the vector charge so the vacuum remains in the colour-confined, electromagnetic Coulomb phase. On the enlarged left-handed flavour multiplet the generator is ${\cal Q}=\mathrm{diag}(q_u,q_d,-q_u,-q_d)$. It obeys ${\cal Q}J+J{\cal Q}^T=0$. Replace the derivative in (5) by
$$
 D_\mu\Sigma=\partial_\mu\Sigma-i e A_\mu({\cal Q}\Sigma+\Sigma{\cal Q}^T).
$$
Include the photon kinetic term $-F^2/4$. The leading electromagnetic potential can be written
$$
 \mathcal L_{e^2}=e^2 C_\Sigma\,\mathrm{tr}(\mathcal Q\Sigma\mathcal Q^T\Sigma^\dagger)
$$
in Minkowski signature. **In the vectorlike chiral theory $C_\Sigma<0$.** Within the $SU(4)\to Sp(4)$ phase of Section 7 weak electromagnetic gauging selects a charge-preserving condensate at order $e^2$. We assume zero chemical potential, zero strong vacuum angle, no other explicit breaking, and infinite volume before the common quark mass goes to zero.

### The sign from a current correlator

Take the ordinary meson submanifold $\Sigma=\left(\begin{smallmatrix}0&U\\-U^T&0\end{smallmatrix}\right)$, $U\in SU(2)$. Equation (5) restricts to $F_\Sigma^2\,\mathrm{tr}(\partial U\,\partial U^\dagger)/4$. The four-flavour trace above is $-2\,\mathrm{tr}(Q U Q U^\dagger)$. Thus the **potential energy**, minus the static Lagrangian, contains $+2e^2 C_\Sigma\,\mathrm{tr}(Q U Q U^\dagger)$.

Use $V_\mu^a=\bar q\gamma_\mu(\tau^a/2)q$ and $A_\mu^a=\bar q\gamma_\mu\gamma_5(\tau^a/2)q$ in the ungauged theory. For one nonsinglet index, define the Euclidean $VV-AA$ correlator as $(k^2\delta_{\mu\nu}-k_\mu k_\nu)\Pi_{V-A}(k^2)$ including the Ward contact term. Put $W(k^2)=-k^2\Pi_{V-A}(k^2)$. The [vectorlike current inequality of Witten](https://doi.org/10.1103/PhysRevLett.51.2351) gives $W\ge0$. Pseudoreality preserves the argument. With a common regulator mass $m>0$ the two-flavour weight is positive. For the anti-Hermitian massless Dirac operator $\mathcal D$ anticommuting with $\gamma_5$, the chirality-preserving blocks of the massive inverse are
$$
 B_\pm=P_\pm(\mathcal D+m)^{-1}P_\pm=m P_\pm(m^2-\mathcal D^2)^{-1}P_\pm\ge0 .
$$
Use off-diagonal flavour currents so there are no disconnected loops. Contract a left current and a right current at conjugate test profiles. The result is proportional to $-\mathrm{Tr}(B_+ X B_- X^\dagger)$ with the spin matrix and profile in $X$. This is minus a squared norm. Averaging preserves the inequality. The transverse massless limit with Ward-preserving subtractions gives the stated sign. See [Golterman and Shamir, Appendix A](https://arxiv.org/pdf/1401.0356#page=16) for the corresponding matching argument.

The axial Goldstone residue implies $W(0^+)=F_\Sigma^2>0$. In the chiral limit the usual dimension-six short-distance falloff of $\Pi_{V-A}$ makes $I=\int_0^\infty W(k^2)\,d k^2$ finite. Thus $I>0$, without a resonance model. See [Knecht and de Rafael, Eqs. (1)–(7)](https://arxiv.org/pdf/hep-ph/9712457#page=3) for the equivalent charged-current convention. At order $e^2$ a photon connects the two currents. Only the left-right cross term depends on $U$. In the reference vacuum their generators are $Q$ and $U^\dagger Q U$. The trace part is orientation independent. The cross correlator for one Cartesian generator is $(VV-AA)/4$. The two orderings cancel the expansion factor $1/2$, the flavour contraction gives twice the fundamental trace, and the transverse photon trace is three. Using $d^4k/(2\pi)^4=k^2 d k^2/(16\pi^2)$ after angular averaging gives
$$
 V_{\rm em}(U)=-\frac{3e^2 I}{32\pi^2}\,\mathrm{tr}(Q U Q U^\dagger)+\mathrm{const},
 \qquad C_\Sigma=-\frac{3 I}{64\pi^2}.
$$
The coefficient applies throughout the coset. At quadratic order in a traceless charge spurion the unbroken $Sp(4)$ splits the currents into an adjoint and a five, each irreducible. Their two squared norms sum to a constant, leaving one orientation coefficient. A nontrivial isovector $Q$ fixes it. Compare [Preskill, §§5.2 and 6(a)](https://preskill.caltech.edu/pubs/preskill-1981-subgroup.pdf#page=19) and the [pseudoreal sign in Golterman and Shamir, Eq. (3.74)](https://arxiv.org/pdf/1707.06033#page=26).

### The minimum and the mass shifts

Since $\Sigma$ is unitary,
$$
 V_{\rm em}(\Sigma)-V_{\rm em}(J)
 =-\frac{e^2 C_\Sigma}{2}\|\mathcal Q\Sigma+\Sigma\mathcal Q^T\|_{\rm F}^2\ge0 .
$$
Equality characterizes **all** aligned vacua. The matrix $J$ is one of them. For $\Sigma=\exp(itX/F_\Sigma)J$ with $\mathrm{tr}X^2=4$, the linear variation inside the norm is $it[\mathcal Q,X]J/F_\Sigma$. A real direction in a charged pair of charge magnitude $|Q_X|$ has $\|[\mathcal Q,X]\|_{\rm F}^2=4Q_X^2$. Comparing the quadratic potential to $m_X^2 t^2/2$ gives the leading local mass parameter
$$
 \boxed{m_X^2=-4e^2 C_\Sigma Q_X^2/F_\Sigma^2 .}
$$
Charged correlators with a massless photon require a specified infrared prescription. The curvature does not establish an isolated charged pole. The strong condensate and the value of $I$ remain physical inputs.

With $\pi_{ud}=\bar d i\gamma_5 u$ and $D_{ud}=u^T C\gamma_5\epsilon_c d$, the operator charges are given below. The neutrality column lists additional useful examples without claiming to exhaust the neutral operators.

| $(q_u,q_d)$ in units of $e$ | $Q(\pi_{ud})$ | $Q(D_{ud})$ | Examples of local, electrically neutral sources |
|----------------------|---------------|---------------|-------------------------------|
| $(1,1)$ | 0 | 2 | Off-diagonal meson |
| $(1,-1)$ | 2 | 0 | Scalar diquark |
| $(\tfrac23,-\tfrac13)$ | 1 | $\tfrac13$ | Diagonal neutral meson densities |

The charge unit in the last row can equivalently be $e/3$ with integer labels. The row with opposite charges gives a neutral diquark without a compensating spectator. It still carries global baryon number and cannot annihilate into photons alone. For equal electric charges the gauged matter charge is proportional to total quark number, so there is no additional independent global label of that form. A charged interpolator needs dressing or an electric boundary prescription. Neutrality of a bilinear alone gives neither a stable particle nor a positive lowest mass. In the chiral limit electromagnetism explicitly breaks those flavour rotations which fail to commute with the gauge action. Taking $m\to0$ at fixed $e$ therefore need not reproduce the five ungauged massless particles. At $e=0$ their ungauged relations are recovered.

For the neutral flavour difference the electromagnetic axial anomaly carries the factor $N_c(q_u^2-q_d^2)$. It vanishes for equal magnitudes of electric charge. Exact global quantum numbers can then protect particular channels from pure photons; this cancellation by itself gives no lower bound for all other states with those quantum numbers. The global infinite-volume gap of the whole Coulomb theory is zero throughout this comparison. With only one electrically charged colour doublet, the meson density remains neutral while the allowed vector diquark has charge $2q$. It is an instructive boundary case of the same test. [Project charge assignments and sectors](https://github.com/arivero/piongap/blob/e605f87/models/su2xu1_nf2_4d_charged/README.md)

There is a more specific prediction for the proposed *opposite-charge* theory at zero quark mass. In the basis above the electric generator has two eigenvalues $+q$ and two $-q$ for $q\ne0$. Its commutant inside $SU(4)$ is $S(U(2)_+\times U(2)_-)$. The vector $U(1)$ along the charge generator is gauged. The remaining two independent $SU(2)$ rotations act on the two charge eigenspaces. The condensate $J$ pairs these spaces nondegenerately, locking the rotations to one diagonal $SU(2)$, up to complex conjugation and discrete quotients. The traceless generators in each block have zero colour and two-photon axial anomaly trace. At the aligned minimum the three symmetry-protected neutral Goldstone directions are the diagonal isovector meson and the real and imaginary parts of the neutral diquark. The other two directions have charges $\pm 2q$ and acquire $m_X^2=-16e^2 C_\Sigma q^2/F_\Sigma^2$ to this order. For equal rather than opposite charges the same group count selects the *three ordinary pions* as neutral. The charge assignment thus decides which hadrons survive in the light symmetry multiplet. The finite Wilson-box measurements alone cannot establish the symmetry-breaking pattern.

### Solved exercises

**8.1 • Two uses of electric neutrality.** For $(q_u,q_d)=(q,q)$ and $(q,-q)$ with $q\ne0$, determine which of the off-diagonal pion and scalar diquark can be created by an electrically neutral local source. Can that source's state annihilate into photons?

*Solution.* The charges are $q_u-q_d$ and $q_u+q_d$. For equal charges the off-diagonal pion is neutral but carries relative flavour. For opposite charges the diquark is neutral but carries baryon number. With the flavour numbers conserved in these vectorlike models, both assignments forbid annihilation of the respective state into photons alone.

**8.2 • Why three neutral Goldstones can survive.** For opposite charges and zero masses use the continuous commutant of $\mathcal Q$ in $SU(4)$. Count broken global generators at the minimum of the leading gauge potential.

*Solution.* Each charge has multiplicity two, giving $S(U(2)\times U(2))$ of dimension seven. Remove the gauged $U(1)$ to get six global generators. The condensate leaves a diagonal $SU(2)$ of dimension three. The three broken neutral directions are the diagonal isovector pion and the two real components of the neutral diquark. The order-$e^2$ sign fixes alignment within the assumed spontaneously broken phase.

## 9. One flavour at general colour rank

For $N_c\ge3$ the fundamental representation is complex. Centre charge identifies the allowed singlet operators. The singlet pseudoscalar has no nonanomalous axial symmetry protecting its mass at finite colour rank.

Set $e=0$ in (1), $M=m$, and take one Dirac fundamental of $SU(N_c)$ with $N_c\ge3$. The vacuum-sector meson interpolator is $P=\bar q i\gamma_5 q$, with colour indices contracted. Normalize the global baryon number by $B(q)=1/N_c$. The baryon source is built with $\epsilon_{a_1\ldots a_{N_c}}q^{a_1}\cdots q^{a_{N_c}}$, with spin, flavour and derivatives chosen to satisfy Fermi statistics. At fixed flavour number the baryon is bosonic for even $N_c$ and fermionic for odd $N_c$. The choice of spin contraction can make a particular local expression vanish.

A centre transformation $zI$, $z^{N_c}=1$, multiplies a product containing $n_q$ quarks and $n_{\bar q}$ antiquarks by $z^{n_q-n_{\bar q}}$. Colour singlets require $n_q-n_{\bar q}=0\bmod N_c$; further tensor and statistics conditions may still be needed. Thus $q^{N_c-1}\bar q$ would have centre charge $N_c-2\bmod N_c$ and cannot be a singlet for $N_c>2$. A related construction is correct: the antisymmetrized cluster of $N_c-1$ quarks transforms as $\overline{\mathbf N}_c$. It can replace an antiquark **as a colour representation**, and combining it with a fundamental produces the $N_c$-quark baryon. A prescribed heavy fundamental source can be screened either by one light antiquark or by such a cluster; the two light clouds have different baryon numbers. An ordinary meson uses one quark and one antiquark for every colour rank. [Witten, baryons in the colour expansion](https://doi.org/10.1016/0550-3213(79)90232-3)

What can its low-energy Lagrangian be? At $m=0$ the would-be singlet axial symmetry has a colour anomaly. For $m>0$ the mass term also breaks it. At finite $N_c$ there is no theorem requiring a parametrically light one-flavour “pion,” and the Goldstone manifold of Section 3.2 is a point. If the light singlet levels actually isolated in a window are a scalar glueball $G$ and a pseudoscalar $\eta$, for example, an interpolating action in a CP-invariant vacuum begins with
$$
\begin{aligned}
{\cal L}_{\rm low}={}&\tfrac12(\partial G)^2+\tfrac12(\partial\eta)^2
-\tfrac12M_G^2G^2-\tfrac12M_\eta^2\eta^2\\
&-c_1G\eta^2-c_2G^3+\cdots .
\end{aligned}
$$
No parity-even quadratic $G\eta$ term is allowed at $\theta=0$. Glue with $0^{-+}$ quantum numbers can mix with $\eta$. Determine the poles and overlaps with a matrix built from $\bar q i\gamma_5q$, $G^a_{\mu\nu}\widetilde G^{a\mu\nu}$ and scalar sources in the corresponding channels. The displayed action assumes measured low levels and does not predict their ordering. For $m\gg\Lambda_c$, integrating out the quark instead gives pure Yang–Mills theory with matched coupling plus gauge invariants of dimension six and higher, suppressed by inverse powers of $m$. Heavy quarkonium belongs near $2m$ and a heavy baryon near $N_c m$. A baryon pole requires its own field or correlator if its sector is included.

An operational way to distinguish one and several flavours is to compare axial divergences. With one Dirac fundamental and $P=\bar q i\gamma_5 q$, a compatible normalization gives $\partial_\mu J_5^\mu=2mP+2{\cal Q}_{\rm top}$, with ${\cal Q}_{\rm top}=g_s^2G^a_{\mu\nu}\widetilde G^{a\mu\nu}/(32\pi^2)$. At $m=0$ the divergence still contains a gluonic operator. With two exactly massless flavours, a traceless flavour current cancels that colour-anomaly trace, and Goldstone saturation then requires the additional dynamical fact of spontaneous breaking. This is a concrete reason why a second light flavour changes the meson force Lagrangian qualitatively.

### Solved exercises

**9.1 • The centre test at four colours.** Test $q^3\bar q$, $q^4$ and $q^2\bar q^2$ for a possible colour singlet of $SU(4)$. Give the baryon number and statistics of the determinant baryon.

*Solution.* The net fundamental counts are $2,4,0$ respectively. The centre excludes the first. The second admits the four-index epsilon contraction, and the third admits products of quark–antiquark contractions. Spin and flavour may require further choices for a particular operator. The determinant has $B=4(1/4)=1$ and even fermion parity, so its particle, if present, is bosonic.

**9.2 • Decoupling a heavy flavour.** At momenta $p\ll m$ in the one-flavour theory with a heavy real quark mass, which parameter must be matched before estimating power corrections to pure Yang–Mills? Why does this argument not remove the quark from a baryon source?

*Solution.* The heavy loop renormalizes the gauge kinetic term, so one must first match the strong coupling, or equivalently the low-energy strong scale. In the CP-even pure-glue action the first independent local corrections have dimension six and carry $1/m^2$. The vacuum-sector expansion assumes fixed low external energy. The source $q^{N_c}$ carries $B=1$ and probes a rest energy of order $N_c m$, outside that expansion.

## 10. What survives at infinite colour?

Take the 't Hooft limit with $g_s^2N_c$ and $N_f$ fixed. In the usual confining planar expansion, the masses of ordinary mesons stay of order one and their widths vanish at leading order. A finite set of such states can describe a low-energy window. The short-distance current correlation tests what an all-energy description would need.

The interactions in (1) are now specialized to pure colour with $g_s^2N_c=\lambda$ fixed, $N_f$ fixed, $m_f$ held specified, and the limit taken at fixed external momenta. For canonically normalized mesons, connected $n$-meson vertices scale as $N_c^{1-n/2}$ in the planar expansion. Their masses are $O(1)$, $F_\pi=O(\sqrt{N_c})$ in the broken phase, and ordinary allowed two-meson widths are $O(1/N_c)$. Baryon masses are $O(N_c)$ in units of the strong scale. This removes them from a fixed **absolute** invariant-mass window. A fixed residual-energy window in the baryon sector can still resolve baryon excitations. Thus an $O(1)$ energy window can lose baryons while retaining many distinct mesons. This is a consequence of taking the limit at fixed energy, not an operator identity between a quark theory and a single free pion. [’t Hooft, planar expansion](https://doi.org/10.1016/0550-3213(74)90154-0) · [Witten, baryons](https://doi.org/10.1016/0550-3213(79)90232-3)

In the one-flavour joint chiral and large-colour regime write the phase of a condensate as $U=e^{i\phi}$, with $\phi$ dimensionless. The target manifold of Section 3.2 is then the circle parametrized by $\phi$. One consistent local-branch normalization at small $\phi,\theta$ is
$$
\begin{aligned}
{\cal L}_\phi={}&\frac{f^2}{2}(\partial\phi)^2+m{\cal S}\cos\phi\\
&-\frac{\chi_{\rm YM}}2(\theta-\phi)^2+\cdots .
\end{aligned}
\tag{6}
$$
Here $f^2$ and the positive condensate parameter ${\cal S}$ scale as $N_c$, while the pure-gauge topological susceptibility $\chi_{\rm YM}$ is $O(1)$. The quadratic physical mass near $\theta=0$ is $(m{\cal S}+\chi_{\rm YM})/f^2$ at this order. A multiple-branch potential is needed to discuss large changes of $\theta$. At mass zero and large finite $N_c$ this formula exhibits an anomalous $1/N_c$ contribution to the squared mass. At fixed nonzero mass the explicit mass term survives $N_c\to\infty$. For several light flavours the phase enters through $\arg\det U$; the normalization of the conventional singlet decay constant gives $m_0^2=2N_f\chi_{\rm YM}/F_0^2$ at leading order. The counting $p^2\sim m\sim1/N_c$ explains why the singlet can belong in this low-energy action. This is a controlled expansion about a phase, with coefficients to be matched. [Kaiser and Leutwyler, singlet sources and the large-colour chiral action](https://arxiv.org/abs/hep-ph/0007101)

An all-energy test already fails for **any fixed finite leading-pole model**. Let $J_\mu=\bar q\gamma_\mu t q$ be a vector current with nonzero flavour generator $t$. Factor $q_\mu q_\nu-q^2g_{\mu\nu}$ out of its two-point function and use Euclidean $Q^2=-q^2$. A finite sum $\sum_{n=1}^{k}f_n^2/(Q^2+M_n^2)$, up to subtraction polynomials, is rational. Its subtracted derivative $-Q^2\Pi'(Q^2)$ tends to zero after contact terms are removed. A massless asymptotically free quark loop gives $N_c\,\mathrm{tr}_f(t^2)/(12\pi^2)$ in this normalization, up to running corrections. Equivalently, the high-energy spectral density is nonzero and the polarization has a logarithm. A confining leading-planar representation by isolated poles consequently needs an infinite tower to reproduce that short-distance behaviour. This proves an obstruction for the finite pole ansatz. Interacting multiparticle continua at finite $N_c$ and other possible ultraviolet descriptions have different analytic structures.

### Solved exercises

**10.1 • Building a logarithm from poles.** Let $M_n^2=n\Lambda^2$ and $f_n^2=C\Lambda^2$ for $n=1,2,\ldots$, with $C>0$. Find the high-energy limit of the subtracted Adler derivative $D=-Q^2\Pi'(Q^2)$. What would any finite truncation give?

*Solution.* Set $x=Q^2/\Lambda^2$. Then $D=C\sum_{n\ge1}x/(x+n)^2=(C/x)\sum_{n\ge1}(1+n/x)^{-2}$. The Riemann sum tends to $C\int_0^\infty(1+y)^{-2}dy=C$. Thus the subtracted polarization has a logarithmic asymptote. At fixed finite pole count every term tends to zero. This explicit tower passes one ultraviolet test without determining the rest of the theory.

**10.2 • The two ways to keep a singlet light.** In (6) take $f^2=N_cf_*^2$, $\mathcal S=N_cS_*$ and $\chi_{\rm YM}=\chi_*$. Compare fixed $m>0$ with $m=\hat m/N_c$.

*Solution.* At fixed $m$ the squared mass is $mS_*/f_*^2+\chi_*/(N_cf_*^2)$ and tends to a nonzero value. In the joint scaling it is $(\hat m S_*+\chi_*)/(N_cf_*^2)$ at this order. The anomaly and explicit breaking then contribute at the same order. Vanishing planar widths concern stability and by themselves do not make a meson light.

## 11. Three colours and the hadronic force

One, two and three light species give different infrared actions even at the same colour rank. In two-flavour QCD a measured axial current creates the pion. Its interaction with nucleons gives the long-distance pion-exchange part of the nuclear force.

For $N_c=3$ take $q=(u,d)$ or $(u,d,s)$ with positive masses in (1), $e=0$. If only one of these flavours is light while the others decouple, Section 9 applies. For two massless quarks assume the usual infinite-volume breaking $SU(2)_L\times SU(2)_R\to SU(2)_V$; three massless quarks give the analogous octet. The axial singlet still couples to topological charge. When external momenta and $m_\pi$ are small compared with the kaon and eta scales, strange-quark dependence enters the two-flavour low-energy constants. Keeping it light instead introduces kaons and the octet eta as explicit fields. Very heavy flavours use the distinct heavy-quark expansion.

For $U=\exp(i\tau^a\pi^a/F)$ in the two-flavour normalization, $U\mapsto LUR^\dagger$, $\chi=2B M$, and the pion Lagrangian begins
$$
 {\cal L}_{\pi}^{(2)}=\frac{F^2}{4}\,\mathrm{tr}\big(\partial_\mu U\,\partial^\mu U^\dagger
 +\chi^\dagger U+U^\dagger\chi\big).
 \tag{7}
$$
The field $U$ takes values in the group $SU(2)$, and (7) is the leading term of the pion theory of Section 3.2. The matched axial source gives $\langle0|A^a_\mu|\pi^b(p)\rangle=i\delta^{ab}F_\pi p_\mu$ with $A^a_\mu=\bar q\gamma_\mu\gamma_5\tau^a q/2$ and $F_\pi$ in the approximately 92 MeV convention. The nonsinglet Ward identity fixes the divergence of that current. For a charged channel with consistently normalized density it implies $(m_u+m_d)\langle0|P_{ud}|\pi\rangle=F_\pi m_\pi^2$, up to the conventional charged Clebsch factor used on both sides. In the chiral expansion $m_\pi^2=B(m_u+m_d)+O(m_q^2\log m_q,m_q^2)$ and $F_\pi=F+O(m_q\log m_q,m_q)$. The Ward identity holds without spectral input; the pion state, $m_\pi$ and $F_\pi$ in it are particle data in the sense of Section 3.3. A bound on a positive mass parameter in a Ward identity alone is weaker than a pole or a bound on all states.

Expanding (7) to fourth order in the fields gives a measurable pion–pion interaction. For degenerate pions at leading order the invariant amplitude multiplying $\delta^{ab}\delta^{cd}$ in $\pi^a\pi^b\to\pi^c\pi^d$ is $(s-m_\pi^2)/F_\pi^2$; the other two isospin tensors have the crossed $t,u$ arguments. In the massless limit it vanishes at zero momentum. That low-energy zero and the residue of the axial-current pole test different coefficients or symmetries from the pole mass. The leading strong chiral action with a parity-invariant vacuum has no three-pion vertex. Interactions between pions do not require a separate gauge field made of pions. [Weinberg, pion scattering lengths](https://doi.org/10.1103/PhysRevLett.17.616) · [One-loop chiral matching](https://doi.org/10.1016/0003-4916(84)90242-2)

For a baryon-number-one or two source, keep the nucleon isodoublet $N$ in a nonrelativistic expansion. Its kinetic operator and leading derivative pion coupling contain
$$
\begin{aligned}
{\cal L}_{\pi N}={}&N^\dagger\Big(i\partial_t+\frac{\nabla^2}{2M_N}\Big)N\\
&+\frac{g_A}{2F_\pi}N^\dagger\sigma^i\tau^a N\,\partial_i\pi^a+\cdots .
\end{aligned}
$$
With the conventional static potential sign, one-pion exchange contributes
$$
 V_\pi(\mathbf k)=-
 \frac{g_A^2}{4F_\pi^2}\,
 (\boldsymbol\tau_1\cdot\boldsymbol\tau_2)
 \frac{(\boldsymbol\sigma_1\cdot\mathbf k)
       (\boldsymbol\sigma_2\cdot\mathbf k)}
      {\mathbf k^2+m_\pi^2}.
 \tag{8}
$$
Match $g_A$ to the nucleon axial matrix element, $F_\pi$ to the vacuum–pion current and $m_\pi$ to the pole. Local two-nucleon interactions and shorter-range channels contribute independent terms. The pion pole and the derivative couplings give the long-distance spin dependence and a Yukawa length $1/m_\pi$ at positive mass. Equation (8) is the leading static potential in this convention. The full potential depends on field and short-distance conventions, while on-shell nucleon scattering is observable. In the chiral limit the long-distance tensor term becomes a power law. The construction uses a colour-singlet pseudoscalar matter field with a global isospin index. [Weinberg, effective chiral Lagrangians for nucleons, pions and nuclear forces](https://doi.org/10.1016/0370-2693(90)90938-3)

A mesonic field theory can also describe baryons. At two or more light flavours a finite-energy chiral field approaching a fixed vacuum at spatial infinity defines a map $S^3\to SU(N_f)$, with integer winding since $\pi_3(SU(N_f))=\mathbb Z$. The Skyrme construction uses this sector for a baryon. A static texture of size $R$ has a two-derivative energy proportional to $R$ in three spatial dimensions and can collapse; a positive four-derivative Skyrme term scales as $1/R$ and can stabilize a size. Matching that size, mass, quantum numbers and fluctuation spectrum is another dynamical problem. At a size of order the effective cutoff length the derivative expansion alone cannot justify the soliton mass. For a single compact singlet phase $\pi_3(U(1))=0$. For two colours with two flavours $SU(4)/Sp(4)\simeq S^5$ also has $\pi_3=0$, but the complex scalar diquark carries baryon number directly. These examples show two different meanings of “baryons in a bosonic theory.” [Skyrme, a nonlinear field theory](https://doi.org/10.1098/rspa.1961.0018) · [Witten, global aspects of current algebra](https://doi.org/10.1016/0550-3213(83)90063-9)


The spin operators in (8) couple different orbital angular momenta at fixed total angular momentum. Appendix A derives the coordinate-space kernel and its action on the deuteron partial waves.

### Solved exercises

**11.1 • The threshold isospin amplitudes.** From $A(s,t,u)=(s-m_\pi^2)/F_\pi^2$, compute the leading two-pion $I=0,2$ scattering lengths. Use the dimensionless convention $a_0^I=T^I_{\rm thr}/(32\pi)$.

*Solution.* At threshold $(s,t,u)=(4m_\pi^2,0,0)$, the three crossed functions have values $(3,-1,-1)$ in units of $m_\pi^2/F_\pi^2$. The projections $T^0=3A(s)+A(t)+A(u)$ and $T^2=A(t)+A(u)$ give $a_0^0=7m_\pi^2/(32\pi F_\pi^2)$ and $a_0^2=-m_\pi^2/(16\pi F_\pi^2)$. Physical lengths in this convention have an extra factor $1/m_\pi$.

**11.2 • Removing the contact part of pion exchange.** Evaluate (8) in a spin singlet with isospin one. What is the sign of its coordinate-space tail for $r>0$?

*Solution.* Rotational invariance and $\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2=-3$ give $\langle\sigma_{1i}\sigma_{2j}\rangle=-\delta_{ij}$. The isospin factor is $+1$. With $C=g_A^2/(4F_\pi^2)$ the result is $C\mathbf k^2/(\mathbf k^2+m_\pi^2)=C-Cm_\pi^2/(\mathbf k^2+m_\pi^2)$. The constant is a contact interaction. The tail $-Cm_\pi^2 e^{-m_\pi r}/(4\pi r)$ is attractive. Binding also depends on shorter-range dynamics.

**11.3 • Would matching force a light and a heavy quark?** Hold a short-distance strong coupling fixed above all thresholds. Compare $SU(3)$ with six quark masses near zero and with all six of order $v_F=(\sqrt{2}G_F)^{-1/2}\simeq246$ GeV. Which low-energy theory could be matched in each case?

*Solution.* Six active fundamental Dirac flavours give $b_0=11-2(6)/3=7$ in both ultraviolet theories. If the usual chiral breaking occurs with six light flavours, exact zero mass gives $6^2-1=35$ Goldstone bosons. Small positive masses give pseudo-Goldstones with $m_{ij}^2=B(m_i+m_j)+\cdots$. In the all-heavy case, sufficiently low-energy gluonic observables match pure Yang–Mills theory with a threshold-matched scale and inverse-heavy-mass corrections. A light-pion chiral Lagrangian would then have no pseudo-Goldstone states to describe. The quark masses are independent renormalized parameters of QCD. Thresholds change its infrared strong scale even with a common ultraviolet coupling. Neither the beta function nor existence on one six-mass trajectory proves a physical hierarchy or gives uniform control of either limit. [PDG, quark masses](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-quark-masses.pdf) · [ALPHA, nonperturbative decoupling](https://arxiv.org/abs/2209.14204)

**11.4 • Which charm threshold is near helium?** Use nuclear rest masses and set $B_d=m_p+m_n-M_d$. Compare $M_\alpha=3727.3794$ MeV with $2m_{D^0}$ and $m_{D^0}+m_{D^{*0}}$ for $m_{D^0}=1864.84$ MeV and $m_{D^{*0}}=2006.85$ MeV. What happens if one compares the closer residual with the deuteron binding energy?

*Solution.* The neutral $D^0\bar D^0$ threshold exceeds the alpha mass by $2.301$ MeV, or $0.0617\%$. Using the nominal $D^0\bar D^{*0}$ mass sum raises the difference to $144.31$ MeV. The $D^{*0}$ decays, so this mass sum also has a different spectral interpretation. With $B_d\simeq2.2246$ MeV the first residual becomes $2m_{D^0}-M_\alpha-B_d\simeq0.076$ MeV, with a $0.10$ MeV uncertainty from twice the same $D^0$ mass measurement in the 2025 PDG table. A proposed equality would give $m_{D^0}=m_p+m_n-(B_\alpha-B_d)/2$, where $B_\alpha=2m_p+2m_n-M_\alpha$. The binding-energy correction was selected among several light-nuclear quantities. A neutral charm-pair threshold has baryon number zero, while an alpha nucleus has baryon number four. Nuclear breakup and excitation gaps are measured above a fixed nucleus in its rest frame. The pure strong vacuum gap is measured above the vacuum, and an unbroken photon allows arbitrarily soft excitations in the full theory. None of these empirical mass combinations establishes an equivalence or selects the charm mass by a continuum existence condition. [PDG meson masses](https://pdg.lbl.gov/2025/tables/rpp2025-sum-mesons.pdf) · [CODATA alpha mass](https://physics.nist.gov/cgi-bin/cuu/Value?malc2mev) · [CODATA deuteron mass](https://physics.nist.gov/cgi-bin/cuu/Value?mdc2mev)

## 12. Three colours plus electromagnetism

For physical up and down charges, the neutral isovector axial current has an electromagnetic anomaly. This fixes a pion–photon amplitude under low-energy matching and gives a sensitive test of any proposed pion-only theory.

For two light quarks take the full (1) with $Q=\mathrm{diag}(2/3,-1/3)$ and add further flavours explicitly when required. For the mesonic theory let
$$
\begin{aligned}
 D_\mu U={}&\partial_\mu U-ieA_\mu[Q,U],\\
 {\cal L}_{\pi,\gamma}={}&{\cal L}_\pi^{(2)}(\partial\to D)-\tfrac14F_{\mu\nu}F^{\mu\nu}\\
 &+e^2C\,\mathrm{tr}(Q U Q U^\dagger)+{\cal L}_{\rm anomalous}+\cdots .
\end{aligned}
\tag{9}
$$
The charge convention agrees with (1). In this normalization the tree-level charged–neutral squared-mass difference at degenerate light masses is $2e^2 C(q_u-q_d)^2/F^2$. The sign and size of $C$ are fixed by matching. Virtual photons also require further electromagnetic low-energy constants. Other charges, magnetic moments and attractive channels enter if dynamical leptons or nucleons are added. [Urech, virtual photons in chiral perturbation theory](https://arxiv.org/abs/hep-ph/9405341)

For the isovector current the colour anomaly cancels between flavours and the electromagnetic anomaly is proportional to $N_c(q_u^2-q_d^2)=1$. At leading chiral and electromagnetic order,
$$
\begin{aligned}
{\cal L}_{\pi^0\gamma\gamma}&=-\frac{g_{\pi\gamma\gamma}}4\,\pi^0 F\widetilde F,\qquad
|g_{\pi\gamma\gamma}|=\frac{\alpha}{\pi F_\pi},\\
\Gamma_{\pi^0\to\gamma\gamma}&=\frac{|g_{\pi\gamma\gamma}|^2m_{\pi^0}^3}{64\pi}.
\end{aligned}
\tag{10}
$$
Corrections include quark-mass effects and isospin mixing. Matching the anomaly coefficient tests more structure than simply allowing a pseudoscalar to decay electromagnetically. At positive quark masses the neutral pion is narrow but has an allowed two-photon decay. A neutral source with a nonzero soft two-photon form factor has support at arbitrarily small invariant mass. For the mass-weighted density $m_uP_u-m_dP_d$, where the smooth low-energy longitudinal form-factor assumption is made explicit in the companion calculation, that contribution to the zero-spatial-momentum Euclidean correlator falls as $t^{-5}$. The power follows from the two-photon spectral density. For a pseudoscalar source the two-photon matrix element is $F(s)\,\epsilon^{\mu\nu\rho\sigma}k_{1\mu}\varepsilon_{1\nu}k_{2\rho}\varepsilon_{2\sigma}$; its square summed over polarizations is $|F(s)|^2s^2/2$, and massless two-body phase space is constant, so the two-photon contribution has $\rho_{2\gamma}(s)\sim c\,s^2$ with $c>0$ when $F(s)\to F(0)\ne0$. At zero spatial momentum $C(t)=\int ds\,\rho(s)\,e^{-\sqrt s\,t}/(2\sqrt s)$, and $ds/(2\sqrt s)=d\sqrt s$ gives $C_{2\gamma}(t)\sim24c/t^5$. A vanishing soft form factor changes the leading power. A single pion-scale exponential on intermediate times can coexist with that tail. [Adler, axial-vector vertex and the anomaly](https://doi.org/10.1103/PhysRev.177.2426) · [Source normalization, two-photon spectral density and assumptions](https://github.com/arivero/piongap/blob/e605f87/gauge-extensions.md)

At zero light-quark mass and nonzero $e$, the strong and electromagnetic chiral limits do not have the same symmetry. The charged directions acquire electromagnetic contributions to their squared masses; the neutral axial source has the anomaly above. The leading potential in (9) is constant along the neutral pion direction, and the anomalous vertex (10) is not by itself a neutral-pion mass term. At nonzero mass an electrically charged hadron can have a positive threshold in a sector which includes arbitrarily soft photons, so the mass shell is not separated from soft radiation by an interval. Moreover, Gauss's law in a Coulomb phase obstructs an ordinary sharp-mass Wigner particle of nonzero electric charge. Infrared-safe mass thresholds and inclusive observables are appropriate in that sector. Net baryon number can exclude pure photons from a baryon correlator. For physical $uud$ and $udd$ the electric charges are respectively $+1$ and zero, although both have $B=1$. The Coulomb photon renders the global infinite-volume gap zero in either mass case. Consequently the appropriate four-dimensional pion-matching conjecture in QCD plus QED concerns a specified sector or source and its inclusive thresholds. [Buchholz, Gauss's law and the infraparticle problem](https://doi.org/10.1016/0370-2693(86)91110-X)

### Solved exercises

**12.1 • Does the anomaly alone count colours?** For hypothetical quark charges $q_u=(1+1/N_c)/2$ and $q_d=(-1+1/N_c)/2$, evaluate the colour–charge factor in (10). Compare with varying $N_c$ at fixed charges $2/3,-1/3$.

*Solution.* In the first assignment $q_u-q_d=1$ and $q_u+q_d=1/N_c$, hence $N_c(q_u^2-q_d^2)=1$ for every $N_c$. In the second assignment the factor is $N_c/3$. An inference about colour from this coefficient must specify what is held fixed, as well as the normalization of the axial current.

**12.2 • A source whose two-photon form factor vanishes at zero.** Suppose $F(s)=f_1s+o(s)$ in the pseudoscalar two-photon matrix element and $f_1\ne0$. Determine the two-photon density and large-time power. Does the source recover a positive threshold?

*Solution.* The kinematic epsilon tensor already supplies one power of $s$ in the amplitude. Squaring and using constant massless two-body phase space gives $\rho_{2\gamma}(s)\sim c s^4$. At zero spatial momentum $ds/(2\sqrt s)=dE$, so $C_{2\gamma}(t)\sim c\int_0^\infty E^8e^{-Et}dE=8!c/t^9$. Soft suppression changes the power but leaves spectral support down to zero.

## 13. Limits of a purely hadronic description

An all-orders low-energy expansion, an exact representation of selected observables and an ultraviolet-complete autonomous theory are three different statements. Spectra, unitarity and short-distance current correlations give ways to decide among them.

A proposed low-energy Lagrangian can answer three questions.

1. **Can one predict to any fixed order in small momenta?** In a broken four-dimensional chiral theory a connected meson graph with $L$ loops and vertices of chiral order $d_v$ has momentum order $D_\chi=2+2L+\sum_v(d_v-2)$, using $m_q=O(p^2)$ and the usual chiral scaling for external sources ($e=O(p)$ when dynamical photons are counted). Each fixed order needs only finitely many local terms compatible with the symmetries. Matching their renormalized coefficients and including the loops at the same order gives a regulator-independent prediction to that accuracy. Increasing the order introduces new parameters. The counting is a formal low-energy statement under the assumed scale hierarchy; it gives no convergence radius for a sum over all orders at arbitrary energies.

2. **Is the chosen Hilbert subspace closed under time evolution or scattering?** For a unitary scattering operator $S$ and projection $P$ onto retained asymptotic channels, on $\mathrm{ran}\,P$ one has
$$
 (PSP)^\dagger(PSP)=P-PS^\dagger(1-P)SP .
 \tag{11}
$$
The subtracted term is positive and its quadratic form is $\|(1-P)SP\psi\|^2$. An amplitude into an omitted channel proves directly that the restricted scattering operator fails to preserve probability for that input. Use inclusive or infrared-regulated channels where a massless photon complicates Fock asymptotics. A resonance such as parapositronium is not itself an asymptotic stable particle; its two-photon width is the corresponding self-energy test and can equivalently be studied in the resolvent of a prepared state. With $Q=1-P$ the exact reduced Hamiltonian in a resolvent contains $PHQ(z-QHQ)^{-1}QHP$. Omitted on-shell states generate a cut and an imaginary part. If the eliminated resolvent is analytic around the reference energy, it admits an expansion in residual energy there. A local expansion also in space requires regularity in the external spatial momenta. Cuts of coupled massless modes can reach the expansion point. A real, local, Hermitian pion-only Lagrangian cannot give the lost flux of (3) or (10) as unitary evolution on a one-particle sector.

3. **Does a theory exist on its own up to arbitrarily high momenta, with the microscopic observables correctly identified?** Free Maxwell theory and a free scalar in four dimensions are UV-complete Gaussian theories. At finite electron mass the photon theory with the measured $F^4$ coefficient (2) also has to reproduce the electron pair threshold, and continuing the free theory to the UV does not do that. For $SU(N_c)$ with fundamental Dirac fermions the one-loop coefficient $b_0=(11N_c-2N_f)/3$ in $\mu\,dg_s/d\mu=-b_0 g_s^3/(16\pi^2)+\cdots$ gives asymptotic freedom in the cases above. This identifies a candidate perturbative ultraviolet trajectory for the colour factor. The continuum constructions discussed in Section 3.1 supply further nonperturbative information for their specified field hierarchies and parameters. A perturbatively positive Abelian beta function gives a Landau scale on extrapolation; it is no nonperturbative proof either of a QED fixed point or of its impossibility. For a product with a Coulomb $U(1)$ the colour factor's asymptotic freedom cannot establish the UV completion of the Abelian factor. Section 10 gives a more specific impossibility proof for a finite set of narrow poles under its stated assumptions.

An exact change of variables, if proved in a specified sector, is a different way a purely bosonic description can be complete. In four dimensions a simple control is a **free Abelian two-form** $B_{\mu\nu}$ on topologically trivial spacetime. Its gauge-invariant field strength is the three-form $H=dB$. The equations $dH=0$ and $d{*H}=0$ identify ${*H}$ locally with $d\phi$ and give the free massless wave equation for $\phi$. Equivalently, integrating an unconstrained Gaussian three-form with a scalar Lagrange multiplier for $dH=0$ produces the scalar kinetic action with inverse coupling, including the source contact terms. For local field-strength correlators this free duality is exact. Global flux sectors, boundaries and compact periods require their own matching. This control uses a *two-form* gauge field. The four-dimensional photon of (1) is a one-form with two polarizations, and its Maxwell dual is another one-form. None of the interacting four-dimensional Dirac examples reviewed here has thereby acquired an exact finite pion-only UV dual.

### Proving ultraviolet completeness with hadronic variables

Suppose a continuum gauge theory gives a pion mass, an axial residue and a low-energy scattering length. What precisely would count as a UV completion of the hadronic description? There are three possible accomplishments.

1. **A microscopic completion for an EFT.** An all-scale QFT and a verified low-energy matching map give the EFT a completion for the specified observables. QCD is the proposed microscopic theory for the chiral Lagrangian. Different microscopic theories can have the same finite set of chiral constants. In the six-flavour construction the source identifications and spectral qualifications of Section 15 still apply.
2. **An autonomous continuum theory.** Starting with hadronic variables and their own prescription, construct their correlation functions at every resolution. A finite polynomial bare action, particles with isolated masses, and a mass gap are not part of the definition. If an *interacting* theory is claimed, one must exhibit physical interaction in the intended sense.
3. **An exact hadronic representation of the gauge theory.** Establish an all-scale dictionary between the two continuum theories. Matching within the cyclic subspace of a chosen set of currents proves equivalence there. Claiming the entire theory additionally requires the missing observables, charge sectors and global information. A duality of local currents can be exact while giving no map for charged fields or line operators.

For the second accomplishment, here is a sufficient constructive route. Choose a hadronic regulator, for example a reflection-positive lattice action, with spacing $a$, spatial extent $L$ and renormalized local observables $\Phi_{a,i}(f)$. Fix physical conditions as $a\to0$ and $L\to\infty$. For a retained positive reference mass $M$, this means $aM\to0$ and $LM\to\infty$. A massive physical theory consequently has a diverging correlation length **in lattice units**. This criterion does not require the physical mass to go to zero.

Prove existence of the limiting smeared Schwinger functions for every order and family of test functions, including arbitrarily small supports. Control local terms when external sources coincide. Establish Euclidean covariance, the appropriate permutation or grading laws, reflection positivity, and sufficient regularity and growth for Osterwalder–Schrader reconstruction. Specify the vacuum or phase and prove clustering when a pure clustering phase is claimed. These conditions yield a Hilbert space and local continuum fields. At fixed cutoff, numerical agreement between two small values of $a$ does not supply these limits. For a massive particle theory, a nonzero connected **on-shell** scattering amplitude is one way to establish nontrivial scattering. A connected off-shell four-point function of a composite alone is weaker. Even the normal-ordered square of a free field has connected four-point contractions. [Osterwalder and Schrader, reconstruction and growth conditions](https://doi.org/10.1007/BF01608978)

The weakly coupled, stable $P(\phi)_2$ models provide a positive interacting example of the second accomplishment. In two spacetime dimensions the quartic coupling has mass dimension two. Constructive estimates on the Wick-ordered interaction give local continuum fields after removal of the cutoffs, and particle structure can be proved in the weak-coupling regime. This proves that an autonomous interacting scalar description is possible in that setting. An identification of the scalar as a composite of particular microscopic fermions is a further claim. [Glimm, Jaffe and Spencer, construction and particle structure](https://doi.org/10.2307/1970959)

For the third accomplishment one can instead start with an exact change of variables, carry the measure, sources and global sectors through it, and identify the resulting positive Hilbert spaces. The massless one-flavour Schwinger model illustrates this route. Equivalently, two independent all-scale constructions can be compared on a dense algebra by the reflected-moment test below. Importing the microscopic gauge correlators as the *definition* of the meson correlators already defines a continuum subtheory on its cyclic subspace. An independent hadronic regulator with the same limit would prove more.

**Where an impossibility conclusion is justified.**

| Proposed description | Decisive test | Consequence |
|:---|:---|:---|
| A finite sum of stable meson poles for an all-energy planar vector current | Its contact-subtracted Adler derivative tends to zero. The asymptotically free current has a nonzero leading limit. | This finite-pole ansatz fails even for that one current. |
| A unitary subsector of retained asymptotic channels | At some energy there is a measured or derived transition into an omitted channel. | The projected operator loses norm for that input, by (11). |
| Ordinary local, even meson polynomials acting on the vacuum, claimed to generate an odd baryon | Fermion grading annihilates every mixed matrix element. | This cyclic space misses the odd sector. A soliton or other enlarged sector would require a new construction. |
| A Gaussian scaling limit of a specified regulator claimed to have interacting elementary-particle scattering | In that scaling limit the fundamental correlators factor by Wick's rule. | The claimed nonzero scattering cannot arise on that trajectory. The theorem's hypotheses determine which actions it covers (Section 3.2). |

A finite number of fields can have infinitely many states. The vector-current argument excludes a finite **pole sum**, even if its couplings are fitted perfectly in a low-energy window. A leading chiral amplitude growing as $s/F^2$ eventually exceeds the range of perturbative partial-wave unitarity. This diagnoses the breakdown of that truncation. It leaves open an infinite tower, new variables, strong dynamics or a different fixed point. The open four-dimensional question here is whether an **independently specified** interacting hadronic theory at arbitrarily short distances can reproduce the claimed QCD observables. A mass gap would give information on the opposite end of the spectrum. Section 3.4 shows precisely what it would and would not buy.

**A sufficient test for an exact dual.** Suppose a proposed bosonic theory and a microscopic continuum theory are each defined for sources at all length scales, with reflection positivity and time translations. Match the vacuum and an algebra of smeared observables, including products and adjoints, and suppose *all* corresponding Euclidean moments agree. On positive-time words the reflected two-point form then agrees term by term, including all finite linear combinations. Sending a bosonic word to its microscopic partner is well defined on the null-space quotient and preserves the inner product. It extends by completion to an isometry, onto the cyclic sector if the matched words span that sector densely. Matching time shifts intertwines the transfer semigroups and hence their Hamiltonians. Density in every claimed sector of both theories gives a unitary identification there. For baryons at odd colour rank the identification must also implement fermion grading and any required charged fields or soliton sectors. An equivalence of only the neutral even observable algebra establishes equivalence on its cyclic sector. This gives a positive criterion: a continuum bosonic construction satisfying these hypotheses needs no extra UV prescription for the matched observables. A derivative expansion around zero momentum, or a few matching masses, supplies only a small fraction of the hypotheses. Section 3.2 supplies a regulated pion action and a perturbative chiral expansion. Neither supplies the all-scale moments in this criterion. [Osterwalder and Schrader, reconstruction from Euclidean Green functions](https://doi.org/10.1007/BF01645738)

In a strict decoupling example with the charged mass sent to infinity at fixed finite energy and fixed low-energy electric normalization, the four-photon coefficient and all inverse-mass corrections of the electron loop disappear. The resulting free Maxwell theory has its own continuum definition. At *finite* charged mass this strict-limit example supplies no all-energy equivalence. Similarly, a measurable flavour-sector mass and an exactly normalized symmetry current do not demonstrate density in sectors carrying baryon number.

Historically, Veneziano's 1968 dual-resonance amplitude related two channel expansions of the same four-point amplitude. It predates asymptotic freedom. Modern confining strings describe the long flux tube between colour probes. Its world-sheet displacement modes can be gapless even in a gapped bulk because their energies are measured relative to an already long string. Holographic examples also produce a discrete glueball spectrum and a Wilson-loop area law in specific large-colour, strong-coupling regimes. To transfer an existence or gap theorem to four-dimensional finite-colour QCD, a dual would need a construction and an operator correspondence valid in that theory and limit. The long-string expansion itself assumes a string with nonzero tension. [Veneziano, dual amplitude](https://doi.org/10.1007/BF02824451) · [Aharony and Komargodski, long-string effective theory](https://arxiv.org/abs/1302.6257) · [Witten, holographic confinement](https://arxiv.org/abs/hep-th/9803131)

### A slepton in one theory and a meson in another

The five-flavour bootstrap poses a question about two existence proofs. In one description a spin-zero slepton $S_A$ is an explicit field. In the other, the five quark flavours called *turtles* are $T=(u,c,d,s,b)$. A candidate field is the renormalized colour singlet $O_A=[\bar T\,t_A\Gamma T]_R$, where $t_A$ runs over traceless flavour matrices and $\Gamma$ specifies the spin and parity channel. The proposal compares the slepton degrees of freedom with the $\mathbf{24}$ in $\mathbf5\otimes\bar{\mathbf5}=\mathbf1\oplus\mathbf{24}$. It leaves the compositeness of the spin-$\tfrac12$ leptons open. The count gives six components of each electric charge $+1$ and $-1$ and twelve neutral components. It assigns neither masses nor a basis of physical particles. For this local comparison, treat electroweak charges as global labels probed by background sources. Dynamical electromagnetism requires the charged-sector prescription of Section 12. [Rivero, the five-flavour scalar construction, Section 3](https://doi.org/10.1140/epjc/s10052-024-13368-3)

The bootstrap also contains an ultraviolet counting argument. For $N$ generations the coloured scalar multiplicities require $k_u k_d=k_d(k_d+1)/2=2N$, where $k_u,k_d$ count up- and down-type turtles. The first allowed values of $N$ are $3,14,33$. If all $2N$ quarks run as fundamental Dirac flavours in ordinary $SU(3)$ colour, asymptotic freedom selects $N=3$ and $(k_u,k_d)=(2,3)$. Here $k_u=(k_d+1)/2$ and $N=k_d(k_d+1)/4$. The one-loop condition $2N<33/2$ selects the smallest positive integer solution under the stated matter assumptions. Removing the cutoff requires estimates for the chosen action. Adding ultraviolet coloured degrees of freedom changes the beta function used in this argument. [Rivero, *Bootstrapping generations*](https://citeseerx.ist.psu.edu/document?doi=1b46a2831ecdfc5c7415ad78b6b16d30f0505876&repid=rep1&type=pdf)

**What each construction supplies.** Once a continuum theory has renormalized $O_A$ insertions and their products with the required regularity, restricting its vacuum correlations to these operators gives a mesonic subtheory with inherited positivity. Reconstruction gives its cyclic space. Independent cutoff removal for an action with fields $S_A$ would give that theory its own correlations and Hamiltonian. Section 15 describes the calibrated bilinears and current identities available on one six-flavour Wilson trajectory with distinct positive masses. Picking five flavour indices in its correlation functions retains the sixth sea determinant. A theory with five dynamical flavours requires a separate result, such as a controlled heavy-mass limit with the low-energy scale matched. The separate chiral $SU(5)$ submission uses $SU(5)$ as a gauge group. Here $SU(5)$ labels global flavour. The explicit slepton action, its parameters and its continuum estimates are additional inputs to this proposed four-dimensional comparison. [Massive-QCD assessment](https://github.com/yang-mills-group/QCD) · [Scope and review status of the submissions](https://github.com/yang-mills-group/submissions)

**The extra theorem.** Fix the vacua, action of the exact symmetries, operator mixing and source contact terms. Let $\iota$ send $S_A$ to the chosen linear combination of renormalized $O_B$, and extend it to smeared words, adjoints, reflections and translations. For each pair of positive-time source polynomials $P,Q$, the required reflected-moment identity is
$$
 {\cal S}_{S}\big((\Theta P)Q\big)
 ={\cal S}_{T}\big((\Theta\iota P)\,\iota Q\big).
$$
The two sides are numbers obtained *separately* in the two theories. Equality gives the isometry $[P]_{S}\mapsto[\iota P]_{T}$ of the reconstruction above, because the two null spaces agree under this map. Translations then identify the Hamiltonians on the corresponding cyclic spaces. One can also transfer existence of the matched fields from the turtle side by proving that the *independently specified* slepton regulator converges to its composite Schwinger functions at every order, as distributions with the required reconstruction bounds. Agreement to finite order in a low-energy expansion establishes the corresponding EFT statement. Equality in an infrared scaling limit would identify a common limiting theory. [Osterwalder and Schrader, reconstruction hypotheses](https://doi.org/10.1007/BF01608978)

For families of theories the identity is an equation for a *pair* of parameter values. Each family's existence domain may be nonempty while no pair in their product solves the matching equations. A claim that consistency forces a quark-mass hierarchy would require a solution and a proof that every solution with the stated observables has that hierarchy.

A sharp stable particle additionally requires a mass-shell atom in that channel. An exact observable correspondence transports its mass and, for matched source normalizations, its residue. A gap bound transfers to the whole theory when the correspondence also covers its remaining low-energy states. A claimed equivalence of complete supersymmetric theories would also have to identify the supercurrent whenever supersymmetry is exact. The companion study gives two separately constructed theories with equal channel thresholds and different spectral measures. A further example matches the entire two-point function and finds a difference at four separated points. [Companion paper](https://github.com/arivero/piongap/blob/659813737cb0aac541992cae4bbfc65842acb0b3/papers/field-matching-counterexample/paper.pdf)

**Two examples of matching.** In two dimensions, Bauerschmidt and Webb constructed the truncated correlations of the sine-Gordon charge and gradient fields at $\beta=4\pi$ on the plane, on the test-function domains of their Theorem 1.1. For nonzero cosine coupling they proved the correspondence with chiral-density and vector-current correlations of a free massive Dirac field. This example identifies specified observables across two continuum descriptions. Seiberg's supersymmetric example gives the proposed identification $M^i{}_j\leftrightarrow Q^i\widetilde Q_j$ in an infrared duality. The lowest component of the SQCD meson superfield is a squark product. A quark bilinear enters its auxiliary component. Its magnetic meson is a full $\mathbf1\oplus\mathbf{24}$ under five-flavour vector symmetry. Interpreting its components as physical sleptons requires a further identification of symmetries and operators. [Bauerschmidt and Webb, the Coleman correspondence](https://doi.org/10.4171/jems/1329) · [Seiberg, supersymmetric electric-magnetic duality](https://arxiv.org/abs/hep-th/9411149)

### A calculable distinction between all orders and all energies

The one-loop photon two-point function makes the distinction explicit without a confinement assumption. For one massive unit-charge Dirac field, subtract the transverse vacuum polarization at $s=0$ and choose the sign in which the absorptive part is positive. Feynman parametrization gives
$$
\begin{aligned}
 \widehat\Pi(s)={}&\frac{2\alpha}{\pi}\int_0^1 dx\,x(1-x)\\
 &\times\log\frac{m_e^2}{m_e^2-sx(1-x)-i0}.
\end{aligned}
$$
For $|s|<4m_e^2$, $|sx(1-x)/m_e^2|<1$ uniformly on any compact subdisk. Expanding the logarithm and integrating term by term yields
$$
 \widehat\Pi(s)=\frac{2\alpha}{\pi}\sum_{n\ge1}
 \frac{[(n+1)!]^2}{n(2n+3)!}\left(\frac{s}{m_e^2}\right)^n .
 \tag{12}
$$
The first coefficient is $\alpha s/(15\pi m_e^2)$. Above threshold the range $x(1-x)>m_e^2/s$ contributes an imaginary part. For $s>4m_e^2$ its integral is
$$
 \mathrm{Im}\,\widehat\Pi(s+i0)=\frac{\alpha}{3}
 \left(1+\frac{2m_e^2}{s}\right)\sqrt{1-\frac{4m_e^2}{s}} .
$$
This is a convergent expansion to *every order in momentum at one loop*. The branch point fixes its radius. No finite Taylor polynomial has the cut. In this example the whole analytic germ and a prescription for analytic continuation can recover the one-loop amplitude; its continuation contains the charged-pair threshold that was integrated out in the local action. The result is a two-point calculation at fixed perturbative order, not an all-loop statement for QED. It gives a practical diagnostic for stronger claims about a mesonic action, and it is the model for the threshold condition of Section 3.3. [Schwinger, vacuum polarization](https://doi.org/10.1103/PhysRev.82.664)

![Electron vacuum polarization at one loop. Below the pair threshold the Taylor polynomials of (12) converge to the integral. The absorptive part on the right begins at the pair threshold. Its presence tests information that a finite derivative expansion cannot reproduce.](figures/electron-threshold.png)

### Four-dimensional decision list

For each case, the first sentence states what is established or controlled, and the second what a stronger statement would require.

- **Massive one- and two-lepton QED.** Low-energy photon matching below pair thresholds and a perturbatively matched bound-state pole or width near an isolated resonance are controlled, and exact relative flavour number protects off-diagonal muonium from pure annihilation. Radiative amplitudes need massless photons, and charged or higher bound-state channels enter as their thresholds are approached.
- **Massless QED.** Gapless charged fields belong in the weak-coupling Dirac theory, and a Coulomb photon gives zero global gap. A proposed massive pion-only phase needs evidence for different dynamics.
- **Two colours, one flavour.** Colour and Pauli selection of operators is exact, and the usual $SU(2)\to Sp(2)$ condensate breaks no generator. Spectral data must establish which channels have isolated stable shells or resonance poles and the energy window for its interactions.
- **Two colours, two flavours, with or without charge.** In the broken phase the vectorlike current inequality fixes the sign that selects an aligned vacuum at order $e^2$. The neutral diquark assignment for opposite charges is exact. The phase assumptions must be proved, the low-energy constants measured and other light states bounded.
- **General and three colours, massive or massless quarks.** The colour interaction is asymptotically free in the stated flavour range, chiral amplitudes follow in the broken phase at light masses, and heavy-quark decoupling yields a different effective action. A finite meson-only description of the entire four-dimensional theory is unestablished; thresholds, anomalies and high-energy correlators constrain any such equivalence.
- **Infinite colour.** Planar widths vanish at leading order, and a finite pole ansatz fails the short-distance vector-current test. A complete planar dual would need the entire tower, its residues and a consistent definition of the limit.
- **Three colours plus a photon.** The anomaly and the normalized pion decay constant give the leading two-photon amplitude in the broken phase, and long-range photons make the full gap zero. A sector-specific lower bound still needs control of every accessible state, including soft radiation.

The data in this list answer different questions. Normalized source correlators suffice for Euclidean matching of low-energy constants in a specified basis. Positive spectral weight at a sharp mass gives a stable-particle residue. A continued amplitude can reveal a resonance pole. A bound on the full nonvacuum spectrum requires control of all low states, including states invisible to the chosen sources.

For a photon in a Coulomb vacuum the gap statement follows directly from momenta. In a periodic spatial box take a transverse mode with $|\mathbf k|=2\pi/L$. Along a massless photon branch its energy tends to zero as $L\to\infty$; in infinite space wave packets can have arbitrarily small positive energy. A proof about a flavour-protected sector cannot remove these vectors from the full vacuum Hilbert space. Conversely, if only elastic amplitudes strictly below the first omitted threshold are requested, the low-energy constants can be measured there and used without specifying a unique UV model. That predictive independence below the cutoff is the sense in which many mesonic calculations need no explicit completion.

### Solved exercises

**13.1 • An explicit failure of channel closure.** At one energy let the full scattering matrix rotate two orthogonal channels by a real angle $\varphi$. Project onto channel one. Evaluate both sides of (11).

*Solution.* For a unit incoming vector in channel one, the retained outgoing amplitude is $\cos\varphi$ and the omitted amplitude is $\pm\sin\varphi$. On the retained line $(PSP)^\dagger(PSP)=\cos^2\varphi\,P$, while $PS^\dagger(1-P)SP=\sin^2\varphi\,P$. The difference in (11) is exactly the missing probability. A Hermitian closed one-channel model at that energy cannot reproduce both amplitudes if $\sin\varphi\ne0$.

**13.2 • A non-Gaussian correlator in a free theory.** In a Gaussian theory let $O(x)=:\!\phi(x)^2\!:$ and $G_{ij}=\langle\phi(x_i)\phi(x_j)\rangle$. Exhibit a connected contraction of four $O$'s. Does it certify nontrivial scattering?

*Solution.* Join one line from each vertex to its neighbour around a cycle. Wick expansion contains a positive combinatorial multiple of $G_{12}G_{23}G_{34}G_{41}$. This contraction connects all four distinct insertions and survives the connected subtraction. The underlying free Fock theory still has identity scattering. A proposed interaction diagnostic must specify the fields and, for a scattering claim, the asymptotic observable.

**13.3 • Constructing the mesonic Hilbert space.** Suppose a continuum theory supplies all reflected products of the renormalized $O_A$. Two positive-time words $P,Q$ have identical images in its reconstructed space. An independently specified scalar theory has equal moments for the same words and their products. Show that it gives the same identification, and say precisely which states this covers.

*Solution.* The squared distance of the two states is $\mathcal S(\Theta(P-Q)(P-Q))$. Equality of moments carries its vanishing to the scalar description. Polarization supplies all cross inner products and completion gives a unitary between the closures of the matched words acting on their vacua. Translating a word before taking its class intertwines the Euclidean-time semigroups. The conclusion covers those cyclic spaces. Extending it requires showing density in the other claimed sectors.

## 14. What changes in other dimensions?

Counting physical gauge polarizations and the mass dimension of the coupling explains why a bosonized result in one spatial dimension, a dual photon in two, and a five-dimensional Yang–Mills effective action have different ultraviolet interpretations.

In spacetime dimension $D$ a free massless vector has $D-2$ transverse polarizations, and the Yang–Mills coupling in canonical normalization has engineering dimension $(4-D)/2$. Those two counts already change the force and the types of observable that can survive a field elimination.

**$1+1$.** There is no transverse Maxwell photon. In massless one-flavour QED with unit charge, bosonization and Gauss's law give the physical neutral scalar a squared mass $e^2/\pi$ on the infinite line in the usual vacuum. The local physical boson is free and stable. For two massless unit-charge Dirac flavours, the charge combination has squared mass $2e^2/\pi$ and the orthogonal flavour mode is massless; counting components of a four-dimensional chiral multiplet would overcount these degrees of freedom. Fermion masses generate normal-ordered cosine interactions in bosonic variables. Keeping all the bosonized fields with the correct zero modes and vacuum angle retains the full operator content covered by bosonization. Dropping the heavy combination is a further effective approximation. In the massless one-flavour case both sides of the comparison exist without a cutoff and the identification is an operator statement. For the four-dimensional gauge constructions of Section 3.1 the corresponding all-energy bosonization has not been established. The interacting pion calculations in this review use a cutoff or a chiral expansion. [Schwinger, gauge invariance and mass](https://doi.org/10.1103/PhysRev.128.2425) · [Hetrick, Hosotani and Iso, two-dimensional massive flavours](https://arxiv.org/abs/hep-th/9502113)

### An exact comparison of a gap and a static force

In massless one-flavour QED on the infinite line choose the bosonization sign convention $j^0=\partial_x\phi/\sqrt\pi$. Gauss's law then gives $\partial_x E=e\,\partial_x\phi/\sqrt\pi$. Fixing the electric zero mode specifies a vacuum, and a constant field shift puts the electric energy density $E^2/2$ in the form $m_\gamma^2\phi^2/2$, with $m_\gamma=e/\sqrt\pi$. The bosonized Dirac kinetic term supplies the free scalar kinetic term. Thus a real Euclidean source $J$ coupled to this centered scalar has the normalized generating functional
$$
 \log\frac{Z[J]}{Z[0]}=
 \frac12\int\frac{d^2p}{(2\pi)^2}\,
          \frac{|\widehat J(p)|^2}{p^2+m_\gamma^2}.
$$
The formula is defined for test sources of arbitrarily small support. Wick's rule gives all scalar moments. The spectral measure of the scalar two-point function is concentrated at $m_\gamma^2$. The full Fock space also contains multiparticle states, starting at invariant mass $2m_\gamma$. The covariance has a $1/p^2$ ultraviolet asymptote and a positive infrared mass shell. Its one-particle dispersion is $E(k)=\sqrt{k^2+m_\gamma^2}$. The bosonization identity is the microscopic input which identifies this all-scale scalar theory with the physical local Schwinger sector. Sources coupled directly to the Euclidean electric field carry their Wick-rotation and contact-term conventions. [Lowenstein and Swieca, the physical Schwinger model](https://doi.org/10.1016/0003-4916(71)90246-6)

Now insert external charges $\pm q_{\rm ext}$, at separation $R$. In the convention $V(0)=0$ the screened static propagator gives
$$
 V(R)=q_{\rm ext}^2\int_{\mathbb R}\frac{dk}{2\pi}
          \frac{1-\cos(kR)}{k^2+m_\gamma^2}
      =\frac{q_{\rm ext}^2}{2m_\gamma}(1-e^{-m_\gamma |R|}).
$$
The large-distance string tension of these probes is zero. Removing the dynamical fermion from the outset gives ordinary $1+1$ Maxwell electrostatics with $V(R)=q_{\rm ext}^2|R|/2$. Both curves have the same short-distance slope. The large-distance slopes and the spectrum of local propagating degrees of freedom differ. Pure Maxwell theory on the line has no transverse photon. [Gross, Klebanov, Matytsin and Smilga, screening in two dimensions](https://arxiv.org/abs/hep-th/9511104)

![The static energy of two external charges on the line. The scale of the massless-fermion Schwinger model is also used to put the pure Maxwell curve in the same units. The Schwinger scalar is massive even though its static potential saturates.](figures/screening.png)


There is a useful comparison within the same bosonization. For two massless equal-charge flavours, set $\phi_c=(\phi_1+\phi_2)/\sqrt2$ and $\phi_f=(\phi_1-\phi_2)/\sqrt2$. Gauss's law generates a quadratic potential for $\phi_c$ only. The charge mode has $m_c^2=2e^2/\pi$ and the flavour current creates a gapless mode. The neutral current algebra therefore has an all-scale bosonization at both flavour numbers, whereas the global gaps differ. This statement can be made with derivatives of the massless field, avoiding the scalar zero-mode ambiguity on the line. [Hetrick, Hosotani and Iso, the multiflavour Schwinger model](https://arxiv.org/abs/hep-th/9502113)

**$2+1$.** A noncompact free Maxwell field has one local polarization. On a contractible patch its two-form field strength is dual to a scalar derivative. Charged matter, compact flux, induced Chern–Simons terms and monopole events can change that identification or the infrared spectrum. In the semiclassically controlled compact Abelian sector of the three-dimensional Georgi–Glashow model, a monopole gas generates a periodic dual-photon potential and a mass scale. That derivation requires its particular Higgs regime and monopole weight. The gauge coupling has positive mass dimension, and perturbative ultraviolet divergences have a different count from four-dimensional QCD. A four-component Dirac field in three spacetime dimensions is reducible; a comparison must state how the two irreducible fermions and parity are treated. [Polyakov, monopoles and confinement](https://doi.org/10.1016/0550-3213(77)90086-4)

**$4+1$.** There are three transverse vector polarizations. The gauge coupling has mass dimension $-1/2$, so the dimensionless loop expansion involves $g_5^2 E$ with group and phase-space factors. A bare five-dimensional Yang–Mills–Dirac Lagrangian requires higher-dimensional counterterms and a cutoff in ordinary perturbation theory. Compactification introduces a radius, Kaluza–Klein modes and often scalar zero modes, and truncating them requires another separation of scales. Certain supersymmetric five-dimensional theories admit evidence for nontrivial UV fixed points with additional degrees of freedom. A specific fixed-point construction would be needed before assigning such a completion to an ordinary nonsupersymmetric gauge–meson model. [Seiberg, supersymmetric five-dimensional fixed points](https://arxiv.org/abs/hep-th/9608111)

### Solved exercises

**14.1 • Screening length and string tension.** For $R>0$ differentiate the Schwinger-model potential in this section. Find the distance at which the force has fallen to half its initial magnitude. Compare its asymptotic slope with the neutral mass gap.

*Solution.* The force magnitude is $V'(R)=q_{\rm ext}^2e^{-m_\gamma R}/2$. It falls by half at $R=\log(2)/m_\gamma$, and its asymptotic limit is zero. The neutral spectrum has gap $m_\gamma=e/\sqrt\pi>0$. Screening and a mass gap coexist and involve different observables, even though the same exact scale enters both.

**14.2 • Why the dimension changes the ultraviolet question.** From $[g_D]=(4-D)/2$, form the dimensionless perturbative expansion parameter at energy $E$ in three, four and five spacetime dimensions. Interpret the five-dimensional result.

*Solution.* Up to group and numerical factors the parameter is $g_D^2 E^{D-4}$. It gives $g_3^2/E$, $g_4^2$ with logarithmic running, and $g_5^2E$, respectively. The last grows with energy even at tree-level dimensional counting, so ordinary perturbative five-dimensional Yang–Mills requires a cutoff and higher operators. This dimensional argument leaves open a separately demonstrated ultraviolet fixed point or completion.

## 15. What the constructions contribute now

An existence theorem that specifies gauge-invariant fields and their Ward identities supplies the microscopic side of a matching statement. A hadron mass, or a whole spectrum, additionally requires the spectral input of Section 3.3 for the specified physical states.

For the four-dimensional project two microscopic inputs must be kept distinct. The released pure Yang–Mills construction provides a pure-gauge field hierarchy and a stress trace; its vacuum contains no Dirac sea. The massive-QCD construction specifies one six-flavour Wilson sequence with a fitted positive distinct mass for each flavour, calibrated axial and vector divergence identities, a baryon field and a selected reconstruction. Changing from six flavours to exact two-flavour isospin, sending a quark mass to zero, or adding a photon changes a premise. The release identifies fields on which a matching argument can be based. How their continuum currents act on other insertions, including contact terms, and how the fitted masses convert to a standard scheme remain under review. It supplies neither the numerical low-energy couplings of (7) nor their spectral saturation by pions. Section 3.1 records the assessment status of these releases. [Massive-QCD endpoint](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Plata/Massive.lean) · [Pure-gauge trace interface](https://github.com/arivero/piongap/blob/e605f87/glue-trace-matching.md) · [QCD assessment and normalization checks](https://github.com/yang-mills-group/QCD)

The finite-volume coverage test complements operator matching. In a specified spatial-momentum and charge sector of the regulated theory let $H_L$ be the physical transfer Hamiltonian measured from its ground energy. Set $S_{<E_*}=\mathbf1_{(0,E_*)}(H_L)$, excluding the ground space. Let $W$ have vacuum-orthogonal columns orthonormal in the microscopic inner product. On a nonempty finite-dimensional low band, $\inf_{\|u\|=1,\,u\in\operatorname{ran}S_{<E_*}}\|W^\dagger u\|^2>0$ is equivalent to injectivity of $W^\dagger$ on that band. This measures visibility of all low states. It allows components outside the column span, and on its own gives no lower bound on their energies. A quantitative matching or transfer estimate is also needed. An open colour chain illustrates positive overlap and failure by dimension for short strings. In four-dimensional QCD both the complementary spectral weight and uniform control through the cutoff and volume limits remain to be established. [Coverage theorem and computed examples](https://github.com/arivero/piongap/blob/e605f87/papers/hadron-coverage/paper.md)

### A release-linked Lean demonstration

For the slepton comparison in Section 13, both candidate fields are even under fermion grading. The following theorem explains why that grading is decisive for a baryon. For the meson, any further exact internal symmetries and the reflected correlation functions must also agree. The companion paper treats the matter-parity test explicitly.

The vanishing mixed moment below follows from symmetry. The separate assertion that the baryon has positive reflected signal uses the release's nonzero field and positivity. The client imports the pinned six-flavour existence theorem and uses its **fermion grading** $(-1)^F$. This grading counts fermionic field insertions and is independent of the spatial parity in $0^{-+}$. Let $S_n(x;v_1,\ldots,v_n)$ be a phase Euclidean moment at distinct points, and suppose each field is a grading eigenvector of eigenvalue $c_i$. Invariance and multilinearity give $S_n=(\prod_i c_i)S_n$, so an odd number of odd insertions gives zero. The argument applies to arbitrary even insertions; a quark bilinear is even because its two Grassmann generators each change sign. The quotient to physical fields and the PCAC field rescaling preserve that grading in the release.

On one released scaling witness Lean extracts an odd three-quark baryon $B$ with positive reflected $B^\dagger B$ signal at some positive separation in **every phase**. In each of those phases the separated mixed two-point moment of an even field with $B$ vanishes. The theorem includes the renormalized pseudoscalar density, in particular the off-diagonal densities calibrated by the release. A meson-only even source family therefore gives zero in an entire mixed channel while the baryon itself is nonnull. A lower bound on the baryon energy, its pole mass, and a complete hadronic UV action each need additional information. The rule holds in any theory with a fermion grading; what the Lean check adds is that it holds for the fields of the constructed six-flavour theory. It is not a formalization of chiral symmetry breaking or of the effective Lagrangians in this review.

The project reports checks of the client and the separate pure-Yang–Mills stress-trace client with Lean 4.32.0 against their respective compiled release endpoints. The printed dependencies of the selection theorem are propositional extensionality, classical choice and quotient soundness. The pure-gauge client establishes a nonzero short-distance trace reading on its specified witness. To reproduce the matter check in a built checkout of the pinned massive proof, run **lake env lean** from its **proof** directory with the absolute path to **HadronSelection.lean**. [Selection proof](https://github.com/arivero/piongap/blob/main/lean/HadronSelection.lean) · [Ward identities in reconstructed fields](https://github.com/arivero/piongap/blob/e605f87/lean/WardProbe.lean) · [Pure-gauge client](https://github.com/arivero/piongap/blob/e605f87/lean/PureTrace.lean)

### Solved exercises

**15.1 • How a Ward identity leaves a normalization undetermined.** Suppose $\partial_\mu A^\mu=bP$ is known at separated points. Rescale $A$ and $P$ together. Which further measurement tests the continuum flavour normalization?

*Solution.* For every nonzero $\lambda$, $A'=\lambda A$ and $P'=\lambda P$ still obey the same equation with the same $b$. A normalized contact response to another field, equivalently the action of the charge on that field when defined, can fix the factor. The release's calibration gives more than the displayed identity. Conversion to a conventional current requires checking the relevant response in that calibration.

**15.2 • A coverage number that vanishes in a limit.** Let $e_1,e_2,e_3$ be orthonormal, with the low band spanned by $e_1,e_2$. Take the columns of $W$ to be $e_1$ and $\cos\vartheta\,e_2+\sin\vartheta\,e_3$. Find the coverage number. What goes wrong if $\vartheta_L\to\pi/2$?

*Solution.* For $u=ae_1+be_2$ with $|a|^2+|b|^2=1$, the squared overlap is $|a|^2+\cos^2\vartheta\,|b|^2$. Its infimum is $\cos^2\vartheta$. Each finite box can have strictly positive coverage while the uniform bound disappears. A continuum or thermodynamic estimate cannot use a positive constant that tends to zero with the regulator or volume.

## 16. Conclusions

A four-dimensional gauge action, its renormalized parameters and its vacuum specify the microscopic problem. The 2026 submissions give constructions for pure Yang–Mills theory, one massive six-flavour Wilson sequence and chiral $SU(5)$, with the assessment qualifications in Section 3.1. On the hadronic side the conventional symmetry-breaking patterns give $S^5$ for two colours and two massless flavours, $SU(N_f)$ for complex fundamentals with $N_f\ge2$, and $U(N_f)$ for complex fundamentals in the joint large-colour and chiral limit (a circle for one flavour). A one-flavour theory at finite colour has no symmetry-required Goldstone pion. The simplest compact-target lattice action is well defined at fixed spacing. In four dimensions the rigorous Gaussian limits for specific scalar models and the evidence for the nearest-neighbour $O(4)$ model leave the general question of an autonomous hadronic ultraviolet theory open.

There is a precise implication for the mass gap. If states of invariant mass below $E_*>0$ are exhausted by the vacuum and scattering states of finitely many species of positive masses, then $\Delta_{\rm phys}\ge\min(E_*,m_{\min})$. A gap alone permits a continuous spectral edge. Even isolated shells and agreement of spectral supports can leave orthogonal low-energy states unaccounted for. With a light pion in a chirally broken multi-flavour theory, $\Delta_{\rm phys}\le m_\pi$ and a uniform positive lower bound cannot survive its chiral limit. Equality with $m_\pi$ would also require excluding lighter states in all sectors. In the massless one-flavour Schwinger model, exact bosonization supplies the all-energy information as well.

The case studies combine exact selection rules with conditional or perturbative predictions for spectra. In massive QED the photon is the correct light field far below the charged mass, a positronium pole is useful in a different window, and its matched two-photon width gives a quantitative lifetime. A muon adds an electrically neutral channel protected by relative flavour number. Two colours change the representation theory: one Dirac flavour permits a vector baryon and no Goldstone multiplet, and a second light flavour puts a scalar diquark in the same chiral multiplet as the pions. Gauging opposite charges can leave that diquark neutral. For three or more colours the ordinary meson uses a quark and an antiquark, while an $N_c$-quark determinant creates a baryon. At large colour rank even stable narrow mesons must extend beyond a finite list to reproduce a quark current at short distance.

A mesonic Lagrangian predicts amplitudes to any specified chiral order once the relevant finite set of constants is matched. Matching can use Euclidean correlators. Ordinary stable-particle scattering requires suitable asymptotic states, and a resonance width instead appears in the analytic continuation through a decay cut. These differences already occur in QED, where the electron loop fixes the four-photon action and massless photons give zero global gap. An all-energy identification would require matching observables at all length scales and establishing that the matched algebra covers each claimed sector. Completeness below a fixed invariant mass leaves that ultraviolet question open.

### Solved exercises

**16.1 • What an actual infrared certificate would buy.** In units $\hbar=c=1$, let $T_\perp=e^{-\ell H}|_{\Omega^\perp}$ with a unique vacuum. Suppose on this entire space one has $\|T_\perp-K\|\le\varepsilon$ and $\|K\|\le q$ with $q+\varepsilon<1$. Give the physical energy bound. Would the same inequalities on a trial subspace suffice?

*Solution.* The triangle inequality gives $\|T_\perp\|\le q+\varepsilon$. Spectral calculus yields $\inf\mathrm{spec}(H|_{\Omega^\perp})\ge-\log(q+\varepsilon)/\ell>0$. For a relativistic spectrum this gives the corresponding invariant-mass gap. Restricting the estimate to a trial subspace leaves the orthogonal states uncontrolled. Even the full bound gives no all-scale hadronic operator dictionary.

**16.2 • A proposed ultraviolet proof.** An independent meson theory has all-scale reflection-positive Schwinger functions satisfying reconstruction. Its even-source moments coincide with those of QCD at every resolution, and a QCD odd baryon is known to have nonzero norm. State exactly what has been established.

*Solution.* The meson observables have a continuum QFT of their own. The reflected-moment argument gives unitary equivalence of the two vacuum-cyclic spaces generated by the matched algebra, with intertwined time translations. In the QCD field Hilbert space the odd baryon is orthogonal to that even cyclic space. Full equivalence still requires an identified odd sector and its matrix elements. No mass gap follows without separate infrared information.

## Appendix A. Mixing and chiral forces

### A.1 Leptonium and the choice of basis

Consider QED with an electron and a muon, with weak decays switched off. The spin-singlet $1S$ positronium and true-muonium resonances both have $J^{PC}=0^{-+}$ and zero net number for each lepton flavour. They can annihilate into the same two-photon state. Ordinary muonium, $e^-\mu^+$ or its conjugate, has a nonzero relative flavour number. This distinguishes it even though all three atoms are electrically neutral. Its ground state is protected against annihilation into pure photons. Coulomb attraction accounts for binding in all three. Annihilation is an additional short-distance interaction. No spontaneously broken chiral symmetry is needed for either calculation.

Let $P_e=\bar e i\gamma_5e$ and $P_\mu=\bar\mu i\gamma_5\mu$ be the two diagonal sources. They define a correlator matrix $\Pi_{ij}(s)$. A local parametrization near two narrow resonances has inverse propagator
$$
 D^{-1}(s)=s Z-\mathcal M^2-\Sigma(s).
 \tag{A.1}
$$
In a basis with nonsingular $Z$, resonance positions solve $\det D^{-1}(s)=0$ on the appropriate continuation through the open-channel cut. The source couplings must be transformed along with the fields. Pole positions and amplitudes between specified physical channels survive a nonsingular change of field coordinates. An isolated off-diagonal entry of $\mathcal M^2$ or a fitted mixing angle need not.

In a narrow energy window with common normalization, let $\mathcal A_{Xi}$ be the amplitude from basis state $i$ to an on-shell final channel $X$. Unitarity gives a positive semidefinite decay matrix
$$
 \Gamma_{ij}(E)=\frac{1}{2E}\sum_X\int d\Phi_X\,
              \mathcal A_{Xi}^{*}\mathcal A_{Xj}.
 \tag{A.2}
$$
At **equal lepton masses** and equal charges, choose phases so that the two singlet-source amplitudes into two photons are equal. The two-photon part is then $\Gamma_0\left(\begin{smallmatrix}1&1\\1&1\end{smallmatrix}\right)$. The even combination has partial width $2\Gamma_0$, the odd combination has zero width into that channel. Exchange symmetry gives $\Pi_{+-}=0$ in the $P_\pm=(P_e\pm P_\mu)/\sqrt2$ basis. In the original basis $\Pi_{e\mu}=(\Pi_{++}-\Pi_{--})/2$ can be nonzero already at equal masses. With the physical hierarchy $m_\mu\gg m_e$ the resonances are far apart. The symmetric example identifies an interference effect and does not predict a large physical positronium–true-muonium admixture. [Adkins et al., spin-singlet annihilation](https://arxiv.org/abs/hep-ph/0305251)

To isolate the **dispersive** part of the same two-state problem, temporarily neglect widths and energy dependence. For real $\kappa>0$ define
$$
 H=\bar E I+
 \begin{pmatrix}\delta/2&\kappa\\ \kappa&-\delta/2\end{pmatrix},
 \qquad
 E_\pm=\bar E\pm\sqrt{(\delta/2)^2+\kappa^2}.
 \tag{A.3}
$$
At zero detuning the splitting is $2\kappa$. For $|\delta|\gg\kappa$, the minority component has probability of order $\kappa^2/\delta^2$. Figure 4 illustrates this Hermitian limit. For overlapping unstable states $\Sigma(s)$ varies across the poles and (A.1) is the relevant object. A single real rotation generally cannot diagonalize the entire amplitude.

![A two-state calculation with constant real mixing. The dotted lines show the uncoupled levels. The right panel gives the probabilities in the lower eigenstate. The parameters are illustrative and are not fitted to the physical leptonium masses.](figures/two-state-mixing.png)

### A.2 Neutral pseudoscalars in three-flavour QCD

There is another source of mixing that needs no common decay channel. In QCD at $e=0$ and $\theta=0$, expand the three-flavour version of (7) to second order in the neutral fields $\pi_3,\eta_8$ with the usual Gell-Mann generators. At leading chiral order the canonical mass matrix is
$$
 \mathcal M^2=B
 \begin{pmatrix}
 m_u+m_d &(m_u-m_d)/\sqrt3\\
 (m_u-m_d)/\sqrt3 &(m_u+m_d+4m_s)/3
 \end{pmatrix}
 \equiv\begin{pmatrix}a&b\\ b&d\end{pmatrix}.
 \tag{A.4}
$$
The quark-mass spurion produces $b$ already at tree level. Isospin symmetry at $m_u=m_d$ forbids it. Choose $\pi_{\rm light}=\cos\epsilon\,\pi_3+\sin\epsilon\,\eta_8$, with $\epsilon\to0$ for $m_d-m_u\to0$ and $m_s>\hat m=(m_u+m_d)/2$. For this convention,
$$
 \tan(2\epsilon)=-\frac{2b}{d-a}
    =\frac{\sqrt3}{2}\frac{m_d-m_u}{m_s-\hat m},\qquad
 m_{\rm light}^2=a-\frac{b^2}{d-a}
       +O\!\left(\frac{b^4}{(d-a)^3}\right).
 \tag{A.5}
$$
The last expansion requires $|b|\ll|d-a|$. The angle is first order in strong isospin breaking, and the light eigenvalue shift from mixing is second order. The heavier state here is the **octet** neutral partner at this order. The physical $\eta,\eta'$ system also involves the flavour singlet, the axial anomaly and decay constants. Section 10 gives the leading anomalous singlet mass in the joint large-colour expansion. [Gasser and Leutwyler, three-flavour chiral expansion](https://doi.org/10.1016/0550-3213(85)90492-4) · [Pseudoscalar matrix elements and isospin breaking](https://arxiv.org/abs/hep-ph/9707230)

The off-diagonal Euclidean exchange propagator makes the connection to forces explicit. Write $q^2=\mathbf q^2$ for static exchange, and write $m_L^2,m_H^2$ for the two eigenvalues of $\mathcal M^2$, with $0<m_L<m_H$. Canonical normalization gives
$$
 [q^2 I+\mathcal M^2]^{-1}_{38}
 =-\frac{b}{(q^2+a)(q^2+d)-b^2}
 =\sin\epsilon\cos\epsilon
 \left(\frac{1}{q^2+m_L^2}-\frac{1}{q^2+m_H^2}\right).
 \tag{A.6}
$$
A source coupling to $\pi_3$ at one end and $\eta_8$ at the other therefore samples a difference of two Yukawa kernels. In a nuclear potential each end also contributes its own spin, flavour and coupling factors. A spectroscopic mixing angle alone determines neither the sign nor the strength measured by arbitrary external sources.

### A.3 Pion exchange and partial-wave mixing

Leptonium binding at leading order comes from the spin-independent Coulomb kernel $-\alpha/r$. In the nuclear case the derivative $\pi N$ vertex puts a spin operator and a momentum at each end of the propagator. This produces the tensor force of (8). Let $Y_m(r)=e^{-mr}/(4\pi r)$, $m=m_\pi$, $C=g_A^2/(4F_\pi^2)$ and $S_{12}=3(\boldsymbol\sigma_1\cdot\hat{\mathbf r})(\boldsymbol\sigma_2\cdot\hat{\mathbf r})-\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2$. With the Fourier convention of (8),
$$
 \begin{aligned}
 V_\pi(\mathbf r)=\frac{C}{3}(\boldsymbol\tau_1\cdot\boldsymbol\tau_2)
 \bigg[&(\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2)
       \big(m^2Y_m(r)-\delta^{(3)}(\mathbf r)\big)\\
       &+ S_{12}\left(m^2+\frac{3m}{r}+\frac{3}{r^2}\right)Y_m(r)\bigg].
 \end{aligned}
 \tag{A.7}
$$
For $r>0$ this follows by applying $(\boldsymbol\sigma_1\cdot\nabla)(\boldsymbol\sigma_2\cdot\nabla)$ to $Y_m$. The contact term follows from $\nabla^2Y_m=m^2Y_m-\delta^{(3)}(\mathbf r)$. The singular short-distance expression requires a regulator and short-range couplings when used in a dynamical calculation. At $m\to0$ and fixed $r>0$ the displayed spin–spin Yukawa piece disappears, while the tensor piece tends to $C(\boldsymbol\tau_1\cdot\boldsymbol\tau_2)S_{12}/(4\pi r^3)$. A massless derivative-coupled pion thus produces a different spatial law from Coulomb exchange.

![Radial factors of one-pion exchange for positive pion mass. Multiplication by $4\pi r^3$ removes the displayed dimensional power. The common factor $C/3$, spin and isospin operators, and contact terms are omitted. The curves describe the long-range kernel.](figures/pion-force.png)

In the deuteron channel $J^P=1^+$, $S=1$, $I=0$, angular momentum permits $L=0$ and $L=2$. In a conventional relative phase for the basis $(\,{}^3S_1,{}^3D_1\,)$, the angular matrix is
$$
 S_{12}=\begin{pmatrix}0&\sqrt8\\ \sqrt8&-2\end{pmatrix}.
 \tag{A.8}
$$
Its off-diagonal element couples radial waves of the **same two nucleons**. This mixing persists for $m_u=m_d$, where the $\pi_3$–$\eta_8$ mass mixing vanishes. The observable coupled-channel scattering and the asymptotic deuteron $D/S$ ratio require the nuclear dynamics, including short-distance input. The integrated $D$-state probability of a chosen wavefunction also depends on the potential convention. [Epelbaum, Hammer and Meißner, modern theory of nuclear forces](https://doi.org/10.1103/RevModPhys.81.1773)

| System | Quantities mixed | Origin of the off-diagonal term | Experimental or theoretical test |
|:---|:---|:---|:---|
| Diagonal spin-singlet leptonium | $e^+e^-$ and $\mu^+\mu^-$ source channels | Common annihilation channels contribute to the self-energy | Pole positions and amplitudes for specified channels |
| Neutral QCD octet | $\pi_3$ and $\eta_8$ | The strong mass spurion has $m_d\ne m_u$ | Pole residues for specified flavour currents, together with the mass matrix |
| Two-nucleon $J=1$ system | $\,{}^3S_1$ and $\,{}^3D_1$ partial waves | Tensor interaction in the two-body Hamiltonian | Coupled partial-wave scattering and the asymptotic bound-state $D/S$ ratio |

### Solved exercises

**A.1 • An annihilation null vector.** Two basis states have two-photon amplitudes $g$ and $2g$ with the same phase and common phase-space normalization. Find the two eigenvalues and a normalized combination with zero partial width.

*Solution.* In units $\gamma$ set by the first partial width, the matrix is $\left(\begin{smallmatrix}1&2\\2&4\end{smallmatrix}\right)$. Its eigenvalues are $5\gamma$ and zero. The normalized combination $(2|1\rangle-|2\rangle)/\sqrt5$ has zero amplitude. It is an energy eigenstate only if the dispersive dynamics preserves that line, and other open channels would add their own decay matrices.

**A.2 • From mass mixing to an exchange tail.** Fourier transform (A.6) at first order in $b$, assuming $0<a<d$ and $|b|\ll d-a$. Which range survives at large $r$?

*Solution.* To first order the kernel is $-[b/(d-a)]\{(q^2+a)^{-1}-(q^2+d)^{-1}\}$. Its transform is $-[b/(d-a)](e^{-\sqrt a r}-e^{-\sqrt d r})/(4\pi r)$. The longer range is $1/\sqrt a$ and its residue is suppressed by $b/(d-a)$. Relabelling the two neutral fields changes basis conventions. The amplitude for fixed external sources includes their transformed couplings.

**A.3 • Which tensor channel is attractive?** Diagonalize (A.8) and use $\boldsymbol\tau_1\cdot\boldsymbol\tau_2=-3$ at $I=0$. Which tensor eigenchannel is attractive in (A.7) for positive $C$? Does this determine the deuteron binding energy?

*Solution.* The eigenvalues solve $\lambda^2+2\lambda-8=0$, giving $2$ and $-4$. In the stated phase convention the eigenvector for $2$ has $D/S=1/\sqrt2$. The radial tensor factor for $r>0$ is positive, so isospin zero makes this eigenchannel attractive. Kinetic terms, the centrifugal barrier, central interactions and short-distance parameters remain in the radial problem. This angular eigenvector alone gives neither the observed asymptotic $D/S$ ratio nor the binding energy.
