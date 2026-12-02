---
title: "From Dirac gauge theories to mesons and baryons"
subtitle: "A four-dimensional review of matching, stability and ultraviolet completeness"
date: 2 December 2026
---

## Abstract

How far can a theory of neutral composites replace a gauge theory with charged fermions? We compare one- and two-lepton electrodynamics, one- and two-flavour two-colour theory, colour with electromagnetic charges, one-flavour general colour, its large-colour limit, and three-colour QCD with and without a photon. The microscopic matter in every main example is a four-component Dirac field in three spatial dimensions and one time dimension. For each case we specify an energy window, a gauge-invariant source, the proposed low-energy Lagrangian and the observable that matches its coefficients. Positronium supplies a quantitative annihilation match. Two colours put a meson and a diquark in a common multiplet for two light flavours. In three colours the anomalous two-photon channel gives a neutral pion source spectral weight down to zero energy. An optical-theorem test, chiral power counting and a large-colour current sum clarify what can be proved about an autonomous finite set of hadronic fields. Comparison with exact bosonization in two dimensions isolates the role of dimension.

## 1. The comparison at a glance

A label such as $SU(2)$ specifies a gauge group. It leaves the spacetime dimension, representation, number of Dirac species, charges, masses, vacuum and observable undetermined. Throughout the main text $D=3+1$, fundamental Dirac matter is vectorlike, the temperature and chemical potentials vanish, and the light-quark mass matrix is real and diagonal unless specified. We take $\theta=0$ where a CP-invariant vacuum is needed. Electromagnetism means an unbroken Coulomb photon. Bound-state masses are conditional on the phase and the existence of the stated states; the symmetry of a proposed interpolating field can be checked before either has been established.

| Four-dimensional gauge theory | Useful low-energy degrees of freedom | What determines the scope |
|---|---|---|
| $U(1)$, one massive electron | Photon far below the pair scale; electron and positron in NRQED, or a spin-singlet positronium resonance near its pole | Two-photon annihilation and the ionization threshold |
| $U(1)$, electron and muon | Photon, diagonal leptonium states and neutral off-diagonal muonium in specified windows | Exact relative lepton number separates the off-diagonal states |
| $SU(2)$, one colour doublet | Singlet pseudoscalar, glue and a vector multiplet if these levels are resolved | Pseudoreality, anomalous axial current and identical-fermion statistics |
| $SU(2)$, two light doublets | Three pions, a scalar diquark and its conjugate in the usual broken phase | $SU(4)/Sp(4)$ and a mass spurion |
| $SU(2)\times U(1)$, two charged doublets | Photon plus the light hadrons of specified electric charge | The pion charge is a difference and the diquark charge a sum |
| $SU(N_c)$, one flavour, $N_c\ge3$ | Singlet mesons and glue, or heavy quarkonium near threshold; an $N_c$-quark baryon in its sector | Centre charge and the axial anomaly |
| $N_c\to\infty$ at fixed flavour number | Narrow meson and glue poles and a light singlet in the joint chiral limit | A fixed finite list of poles misses the short-distance current logarithm |
| $SU(3)$, light quarks | Two-flavour pions or the three-flavour octet, plus nucleons in baryon sectors | Axial-current normalization, masses, amplitudes and independent spectral coverage |
| $SU(3)\times U(1)$, physical quark charges | Photons, pions and resolved baryons | Gauged chiral action, anomaly matching and massless thresholds |

## 2. What is being matched?

Fix a physical Hilbert space, a conserved-charge sector, external sources and a scale. The statement that an effective action reproduces low-momentum matrix elements has different content from a claim that it defines a quantum theory for arbitrarily large momenta. We will apply both tests to the same examples.

Write $\mathrm{tr}\,T^a T^b=\delta^{ab}/2$, $D_\mu=\partial_\mu-i g_s G_\mu^a T^a-i e Q A_\mu$ and $\widetilde F^{\mu\nu}=\epsilon^{\mu\nu\rho\sigma}F_{\rho\sigma}/2$. Our common microscopic convention in Minkowski signature is
$$
 {\cal L}_{c,\gamma}=-\tfrac14G_{\mu\nu}^aG^{a\mu\nu}
 -\tfrac14F_{\mu\nu}F^{\mu\nu}
 +\bar q\,i\gamma^\mu D_\mu q
 -(\bar q_L M q_R+\mathrm{h.c.}).
 \tag{1}
$$
Remove the corresponding kinetic and coupling terms when a gauge factor is absent. $N_c$ counts colours and $N_f$ counts independent Dirac species. Four spinor components do not count as four flavours. A vectorlike mass matrix is allowed only between equal gauge representations, in particular $Q_L M=M Q_R$. For the vector charges in this review this reads $[Q,M]=0$. We diagonalize positive masses within those blocks. Massless flavours change both the thresholds and the exact symmetries.

**Matching prescription.** Couple microscopic operators $J_i$ to classical sources $s_i$. At momenta in the chosen window, demand equality of connected generating functionals $W_{\rm micro}[s]$ and $W_{\rm low}[s]$ through the specified order in derivatives, masses and couplings, using compatible source normalizations and contact terms. Derivatives give correlators, current residues, scattering lengths or threshold amplitudes. Around a massive bound state, the small variable can be energy *relative to its rest mass*; call that a near-threshold effective theory. Around zero energy the correct fields are those that can propagate with small energy in the selected sector. Appelquist–Carazzone decoupling applies with its heavy-mass and renormalization assumptions. Massless particles that couple to the measured observable must be retained or represented by a nonlocal kernel. [Decoupling of massive fields](https://doi.org/10.1103/PhysRevD.11.2856) · [Gasser and Leutwyler, external sources and chiral matching](https://doi.org/10.1016/0003-4916(84)90242-2)

**Symmetries and names.** A local colour transformation rotates $q(x)$ at the same spacetime point. It cancels inside $\bar q_i(x)i\gamma_5 q_j(x)$ with contracted colour indices. A bilinear with separated endpoints requires a colour Wilson line. A global flavour rotation acts on $i,j$ and can change which meson is created. If the flavour charges are coupled to dynamical electromagnetism, a charged meson is matter under that local $U(1)$. Locality of an operator, invariance under a gauge redundancy, and transformation under a global symmetry describe three different properties. An ordinary pion is spin zero. A gauge connection has an inhomogeneous derivative term in its transformation law. Exchange of a pion between bodies does not make the pion a connection. We return to its observable force in Section 10.

A useful notation for keeping the two types of symmetry apart is to introduce *external* flavour connections $l_\mu,r_\mu$ and write $D_\mu U=\partial_\mu U-i l_\mu U+iUr_\mu$. Transforming $U,l,r$ together under space-dependent flavour rotations expresses local Ward identities of the generating functional. Setting $l=r=eQA$ and integrating over $A$ gauges a physical subgroup. There is also a “hidden local symmetry” parametrization $U=\xi_L^\dagger\xi_R$: replacing both factors by $h(x)\xi_{L,R}$ leaves $U$ invariant. A vector meson can be represented as a connection for this redundancy in an extended effective action. The pion remains the invariant combination or a coordinate on its coset. The invariance of this parametrization places no independent gauge photon in a pion force. [Bando et al., hidden local symmetry and vector mesons](https://doi.org/10.1103/PhysRevLett.54.1215)

## 3. One electron in electrodynamics

A massive electron supplies a tractable comparison between a photon effective action at small external energy and a neutral bound-state resonance at timelike energy near twice the electron mass. Their expansions use different degrees of freedom. In the massless theory the electron threshold reaches zero.

**Microscopic theory and scales.** Set $g_s=0$ in (1), take one electron $\psi$ of electric charge $-e$, and write ${\cal L}=-F^2/4+\bar\psi(i\!\not D-m_e)\psi$. At weak coupling $\alpha=e^2/(4\pi)$ the electron–positron threshold is $2m_e$. In the spin-singlet ground state of positronium the reduced mass is $m_e/2$, the Bohr radius is $2/(m_e\alpha)$, and the leading binding energy is $m_e\alpha^2/4$. The local density $P_e=\bar\psi i\gamma_5\psi$ has the neutral $0^{-+}$ quantum numbers of parapositronium. We use “pion analogue” for this channel. Its origin is Coulomb binding, and it has no nonsinglet chiral symmetry.

**Low energy around zero.** For external photon momenta $|p|\ll m_e$, integrating out the charged fermion gives the photon action. In Heaviside–Lorentz units its leading one-loop four-photon terms are
$$
 {\cal L}_\gamma=-\tfrac14 F^2+
 \frac{\alpha^2}{90m_e^4}
 \left[(F_{\mu\nu}F^{\mu\nu})^2+
 \tfrac74(F_{\mu\nu}\widetilde F^{\mu\nu})^2\right]+\cdots .
 \tag{2}
$$
The on-shell light-by-light amplitude matches these coefficients. The ellipsis includes higher derivatives, higher powers of the field and radiative corrections. Soft photons give zero global gap in infinite volume. In weakly coupled **massless** QED the charged field also remains light. The expansion in $p/m_e$ and the nonrelativistic Bohr hierarchy both lose their defining scale. Massless one-flavour QED in four dimensions has no exact Schwinger-model mass formula. [Schwinger, one-loop vacuum polarization in a background field](https://doi.org/10.1103/PhysRev.82.664)

**Low energy around the neutral pole.** NRQED keeps nonrelativistic electron and positron fields, Coulomb exchange, transverse photons and short-distance annihilation operators. It yields the $S$-wave density at the origin $|\psi_{1s}(0)|^2=m_e^3\alpha^3/(8\pi)$. The spin-singlet threshold annihilation coefficient is $(\sigma v_{\rm rel})_{2\gamma}=4\pi\alpha^2/m_e^2$ at tree level. Their product gives $\Gamma_{\rm para}=m_e\alpha^5/2$ at leading order. There is also a simple *pole description* of the same matrix element using a canonically normalized pseudoscalar $P$:
$$
 {\cal L}_{P,\gamma}=\tfrac12(\partial P)^2-\tfrac12 M_P^2 P^2
 -\tfrac14 F^2-\tfrac{g_{P\gamma\gamma}}4P F_{\mu\nu}\widetilde F^{\mu\nu}
 +\cdots,\qquad
 \frac{|g_{P\gamma\gamma}|^2 M_P^3}{64\pi}=
 \frac{m_e\alpha^5}{2}[1+O(\alpha)] .                             \tag{3}
$$
This matches a width as well as a pole position, $M_P=2m_e-m_e\alpha^2/4+\cdots$. The field $P$ is useful over residual energies small compared with the distance to neighboring resolved levels. A real stationary mass eigenvalue for an exactly stable $P$ would miss the decay.

The two light daughters are **photons**. A particle of mass $M>0$ cannot decay on shell to two copies of itself because their invariant mass is at least $2M$. In a parity-conserving theory a pseudoscalar of spin zero also cannot decay to two spin-zero pseudoscalars in a $J=0$ two-body final state of positive parity. The very long lifetime at small $\alpha$ follows from the power $\alpha^5$. It is a quantitative sense in which a single-field approximation can work for a finite time. Once photons are discarded, a width can still be encoded by a complex self-energy, at the price of an open description for $P$. The full time evolution also contains the two-photon continuum. [Adkins et al., matching and the two-photon decay of parapositronium](https://arxiv.org/abs/hep-ph/0305251)

The distinction between two effective Lagrangians in this example is quantitative. In NRQED the kinetic terms are $\sum_{a=e^-,e^+}\psi_a^\dagger(iD_t+\mathbf D_a^2/2m_e)\psi_a-F^2/4$, with opposite charges in $D_a$. If hard annihilation photons are integrated out of this threshold theory, a local spin-singlet four-fermion operator $(\psi_+\psi_-)^\dagger_{S=0}(\psi_+\psi_-)_{S=0}/m_e^2$ has a complex matching coefficient. Its imaginary part gives the same inclusive width as (3). Keeping the decay photons in (3) instead describes the outgoing state explicitly. One must match the annihilation effect once. The unknown short-distance coefficient in the threshold theory and the mass and coupling of the pole theory came from the same Dirac QED amplitude.

## 4. An electron and a muon

Two equal electric charges permit neutral diagonal and off-diagonal bilinears. The latter carry relative lepton number. In electrodynamics with weak interactions switched off that number is conserved even when the lepton masses differ.

Use ${\cal L}=-F^2/4+\sum_{f=e,\mu}\bar\ell_f(i\!\not D-m_f)\ell_f$, $Q=-{\bf 1}_2$. For both masses nonzero and $|p|\ll\min(m_e,m_\mu)$ the leading coefficient in (2) acquires the sum $m_e^{-4}+m_\mu^{-4}$ in place of $m_e^{-4}$ at one loop. In the actual hierarchy $m_e\ll |p|\ll m_\mu$, the electron belongs in the effective Lagrangian and the heavy-muon loop can still be expanded. If either mass is taken to zero its charged field cannot be integrated out around zero momentum. With two massless equal-charge flavours the nonsinglet axial symmetry of the classical action has no electromagnetic singlet-anomaly trace. Ordinary weak-coupling four-dimensional QED in the Coulomb phase supplies no premise of a QCD-like chiral condensate that would turn this symmetry into a pion triplet.

**Near the bound-state thresholds.** The sources $P_{ij}=\bar\ell_j i\gamma_5\ell_i$ are electrically neutral. $P_{ee}$ and $P_{\mu\mu}$ carry zero net lepton number of each species. Both can annihilate into common channels. $P_{e\mu}$ and $P_{\mu e}$ carry opposite nonzero relative numbers. Pure photons have zero relative number and cannot exhaust either sector. The lowest muonium state, with weak decays switched off and at zero temperature, is stable against electromagnetic annihilation into photons in vacuum. Its Coulomb binding begins at $\mu_r\alpha^2/2$, $\mu_r=m_e m_\mu/(m_e+m_\mu)$. Excited levels may radiate to lower states. True muonium ($\mu^+\mu^-$) belongs to the diagonal sector; the allowed annihilation channels also depend on spin and charge conjugation.

For a narrow energy window around specified spin-zero poles use real fields $P_e,P_\mu$ and a complex muonium field $X$ carrying the relative charge. A convenient quadratic and radiative Lagrangian is
$$
 {\cal L}_{\rm res}=-\tfrac14 F^2+
 \tfrac12\partial P^T Z\,\partial P-\tfrac12P^T{\cal M}^2P
 +|\partial X|^2-M_X^2|X|^2-\tfrac14(g^T P) F\widetilde F+\cdots,
 \quad P=(P_e,P_\mu)^T .                                         \tag{4}
$$
Keep only the poles resolved by an experiment. Match $Z,{\cal M}^2$ and the possibly energy-dependent self-energies using the full $2\times2$ matrix of density correlators. Match $g$ to two-photon amplitudes and $M_X$ in the relative-charge sector. Equal masses and identical charges give flavour exchange symmetry: $P_e-P_\mu$ is odd, $P_e+P_\mu$ even, and their cross correlator vanishes in a symmetric vacuum. Mass splitting removes this selection rule. A common photon channel can induce off-diagonal self-energy even when the microscopic Dirac mass matrix was diagonal. It cannot mix the diagonal sector with $X$ while relative lepton number is conserved. This is the precise role of the mass matrix in the proposed pion analogy.

With both elementary species of the same unit electric charge, a **local** neutral matter monomial has as many fermion as antifermion factors. It can carry relative flavour, but it has zero total net lepton number. There is no colour determinant producing a baryon of several same-sign fundamental charges in this model. Charged states with their electric dressing, photons, neutral atoms and multiparticle continua remain part of the full theory. A list of neutral pseudoscalars therefore addresses a selected spectrum.

## 5. Two colours with one Dirac flavour

A two-quark colour singlet exists by the antisymmetric colour tensor. For one species its local scalar operator vanishes. A vector diquark is allowed and can be studied beside singlet pseudoscalar and gluonic sources.

Take ${\cal L}=-G^2/4+\bar q(i\!\not D_c-m)q$, $q$ an $SU(2)_c$ doublet. The invariant tensor $\epsilon_c=i\sigma_2$ identifies the conjugate representation with the fundamental. In Weyl notation combine $q_L$ and $\epsilon_c C\bar q_R^T$ into two left-handed doublets. The nonanomalous continuous flavour symmetry at $m=0$ is $SU(2)$ acting on this pair. A conventional bilinear condensate and a real Dirac mass preserve $Sp(2)=SU(2)$; the coset has dimension zero. The flavour-singlet axial current is anomalous. There is consequently **no symmetry-required Goldstone pion**, even at $m=0$. A pseudoscalar singlet $\eta\sim\bar q i\gamma_5q$ can nevertheless be interpolated and measured. Purely gluonic scalar and pseudoscalar sources should also be tested.

Give a quark global baryon number $1/2$. A colour-antisymmetric $qq$ operator then carries $B=1$. The local scalar candidate $q^T(C\gamma_5)\epsilon_c q$ vanishes for identical flavours: spin and colour tensors are both antisymmetric, so their product is symmetric under interchange of the two combined indices. Anticommuting fields annihilate that contraction. $C\gamma_\mu$ has the opposite transpose symmetry, permitting a vector diquark. Its antiparticle and the neutral vector meson form a flavour triplet when the vacuum preserves the global $SU(2)$. A four-component Dirac doublet is two Weyl doublets for the global $SU(2)$ gauge anomaly, an even number. Pure colour theory here has no electromagnetic gauge field. “Neutral” here means **colour singlet**; the vector baryon carries an exact global number. [Francis, Hudspith, Lewis and Tulin, one-flavour operators and spectrum](https://arxiv.org/abs/1610.10068)

A possible **resonance EFT** in a window containing stable or narrow poles uses
$$
 {\cal L}_{\rm res}=\tfrac12(\partial\eta)^2-\tfrac12M_\eta^2\eta^2
 -\tfrac14 R_{\mu\nu}^aR^{a\mu\nu}+\tfrac12 M_R^2 R_\mu^aR^{a\mu}
 +{\cal L}_{\rm int},\qquad R_{\mu\nu}^a=\partial_\mu R_\nu^a-\partial_\nu R_\mu^a .
$$
$R_\mu^a$ is an interpolating massive vector triplet. A complex combination gives the baryon. Fit the poles and residues in pseudoscalar, vector and diquark correlators, including disconnected singlet contractions. Spin, exact charges and parity constrain ${\cal L}_{\rm int}$; they do not fix its coefficients. In the heavy-quark limit the low source-free vacuum window can instead be governed by glue, with the quark determinant matched to Yang–Mills plus inverse-mass corrections. A baryon sector still needs a baryonic source. No meson-only result for all energies follows from pseudoreality.

## 6. Two colours with two light Dirac flavours

Pseudoreality and two flavours give a five-dimensional Goldstone manifold in the usual chirally broken phase. The pion and the scalar diquark now test the same pattern of symmetry breaking in different quark-number sectors.

Now $q=(u,d)$ in the same colour doublet and $M=\mathrm{diag}(m_u,m_d)$. At $m_u=m_d=0$ the two left-handed doublets and the conjugates of the right-handed doublets form a flavour four. Assuming the usual condensate in infinite volume, its stabilizer is $Sp(4)$ inside $SU(4)$. Here $Sp(4)$ denotes the compact symplectic group on a four-dimensional complex fundamental. The dimension difference $15-10=5$ counts the Goldstone directions. They consist of three pseudoscalar mesons of $B=0$ and the scalar $u^TC\gamma_5\epsilon_c d$ and its conjugate, with $B=\pm1$. The second flavour supplies the antisymmetry missing in Section 5. At equal small positive masses the five become a degenerate pseudo-Goldstone multiplet while the exact vectorlike symplectic symmetry remains. Finite-volume levels and the infinite-volume order parameter should be distinguished. [Kogut et al., symmetry analysis and effective Lagrangian](https://arxiv.org/abs/hep-ph/0001171) · [Lewis, Pica and Sannino, lattice spectra and diquark correlators](https://arxiv.org/abs/1109.3513)

To write the action take $J=\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)$ and $\Sigma=VJV^T$, $V\in SU(4)$. Thus $\Sigma$ is antisymmetric and unitary, with fixed Pfaffian, and transforms as $\Sigma\mapsto g\Sigma g^T$. For a real mass matrix define the mass spurion $\chi=2B_\Sigma\left(\begin{smallmatrix}0&M\\-M^T&0\end{smallmatrix}\right)$ in the same representation. One normalization of the leading Lagrangian is
$$
 {\cal L}_2=\frac{F_\Sigma^2}{8}\mathrm{tr}(\partial_\mu\Sigma\,\partial^\mu\Sigma^\dagger)
 +\frac{F_\Sigma^2}{4}\mathrm{Re\,tr}(\chi^\dagger\Sigma)+\cdots . \tag{5}
$$
Expanding at $J$ with $M=mI$ gives $m_{\rm PG}^2=2B_\Sigma m$ at leading order after canonical normalization. $F_\Sigma$ must be matched to the chosen normalization of a broken current. The vacuum derivative with respect to the mass fixes the condensate convention and the slope of the common squared mass fixes $B_\Sigma$. Correlators in both $B=0$ and $B=1$ sectors test the predicted degeneracy. A trial space built entirely from baryon-number-zero quark–antiquark mesons would miss two members of this *same* light multiplet. Nondegenerate masses reduce the symmetry further; equalities of residues then require an explicit surviving symmetry or a new matching calculation. For both masses much heavier than the confinement scale, the chiral counting in (5) ceases to apply.

The project's two-flavour Wilson box measures a flavour-charged meson and a glue observable. Its use of the two-flavour determinant is important for sea dependence, but an effective-mass reading at one time on a finite box does not establish a chiral coset or prove spectral completeness. The zero-density correlator identity and a comparison using both source types are more direct tests of the proposed pion–diquark matching. [Finite Wilson calculation and replay data](https://github.com/arivero/piongap/blob/e605f87/wilson-determinant-box.md)

## 7. Adding electric charge to two colours

A photon distinguishes the meson built from a quark and an antiquark from a diquark built from two quarks. A singlet under colour can carry electric charge, and a neutral local source can still couple to soft photons.

Use (1) with $N_c=2$, two Dirac doublets and $Q=\mathrm{diag}(q_u,q_d)$. Weakly gauge the vector charge so the vacuum remains in the colour-confined, electromagnetic Coulomb phase. On the enlarged left-handed flavour multiplet the generator is ${\cal Q}=\mathrm{diag}(q_u,q_d,-q_u,-q_d)$. It obeys ${\cal Q}J+J{\cal Q}^T=0$. Replace the derivative in (5) by
$$
 D_\mu\Sigma=\partial_\mu\Sigma-i e A_\mu({\cal Q}\Sigma+\Sigma{\cal Q}^T).
$$
Add $-F^2/4$ and the allowed leading electromagnetic potential, proportional to $e^2 C_\Sigma\,\mathrm{tr}({\cal Q}\Sigma{\cal Q}^T\Sigma^\dagger)$, with the sign absorbed in $C_\Sigma$. Further local couplings are required at higher chiral order. Match charge-normalized vector-current form factors and mass differences in addition to the current residues and mass slopes of the ungauged theory. Charge counting is exact. The coefficient $C_\Sigma$ and the magnitude of the splitting are physical matching data.

| Charges in units of $e$ | $Q(\bar d i\gamma_5 u)$ | $Q(u^T C\gamma_5\epsilon_c d)$ | Which operator can be local and electrically neutral? |
|---|---:|---:|---|
| $(1,1)$ | 0 | 2 | Off-diagonal meson |
| $(1,-1)$ | 2 | 0 | Scalar diquark |
| $(2/3,-1/3)$ | 1 | $1/3$ | Diagonal neutral meson densities |

The charge unit in the last row can equivalently be $e/3$ with integer labels. The row with opposite charges gives a neutral diquark without adding a compensating spectator. It still carries global baryon number and cannot annihilate into photons alone. For equal electric charges the gauged matter charge is proportional to total quark number, so there is no additional independent global label of that form. A charged interpolator needs dressing or an electric boundary prescription. Neutrality of a bilinear alone gives neither a stable particle nor a positive lowest mass. In the chiral limit electromagnetism explicitly breaks those flavour rotations which fail to commute with the gauge action. Taking $m\to0$ at fixed $e$ therefore need not reproduce the five ungauged massless particles. At $e=0$ their ungauged relations are recovered.

For the neutral flavour difference the electromagnetic axial anomaly carries the factor $N_c(q_u^2-q_d^2)$. It vanishes for equal magnitudes of electric charge. Exact global quantum numbers can then protect particular channels from pure photons; this cancellation by itself gives no lower bound for all other states with those quantum numbers. The global infinite-volume gap of the whole Coulomb theory is zero throughout this comparison. With only one electrically charged colour doublet, the meson density remains neutral while the allowed vector diquark has charge $2q$. It is an instructive boundary case of the same test. [Project charge assignments and sectors](https://github.com/arivero/piongap/blob/e605f87/models/su2xu1_nf2_4d_charged/README.md)

There is a sharper prediction for the proposed *opposite-charge* theory at zero quark mass. In the basis above the electric generator has two eigenvalues $+q$ and two $-q$. Its commutant inside $SU(4)$ is $S(U(2)_+\times U(2)_-)$. The vector $U(1)$ along the charge generator is gauged. The remaining two independent $SU(2)$ rotations act on the two charge eigenspaces. The condensate $J$ pairs these spaces nondegenerately, locking the rotations to one diagonal $SU(2)$, up to complex conjugation and discrete quotients. The traceless generators in each block have zero colour and two-photon axial anomaly trace. **If that aligned condensate persists at weak electromagnetic coupling**, there are three symmetry-protected neutral Goldstone directions: the diagonal isovector meson and the real and imaginary parts of the neutral diquark. The other two directions have charges $\pm 2q$. For equal rather than opposite charges the same group count selects the *three ordinary pions* as neutral. Thus the charge assignment can exchange which hadrons survive in the light symmetry multiplet. This deduction uses the ungauged symmetry pattern plus vacuum alignment, not an extrapolation of the finite Wilson-box measurements.

## 8. One flavour at general colour rank

For $N_c\ge3$ the fundamental representation is complex. Centre charge identifies the allowed singlet operators. The singlet pseudoscalar has no nonanomalous axial symmetry protecting its mass at finite colour rank.

Set $e=0$ in (1), $M=m$, and take one Dirac fundamental of $SU(N_c)$ with $N_c\ge3$. The vacuum-sector meson interpolator is $P=\bar q i\gamma_5 q$, with colour indices contracted. Normalize the global baryon number by $B(q)=1/N_c$. The baryon source is built with $\epsilon_{a_1\ldots a_{N_c}}q^{a_1}\cdots q^{a_{N_c}}$, with spin, flavour and derivatives chosen to satisfy Fermi statistics. At fixed flavour number the baryon is bosonic for even $N_c$ and fermionic for odd $N_c$. The choice of spin contraction can make a particular local expression vanish.

A centre transformation $zI$, $z^{N_c}=1$, multiplies a product containing $n_q$ quarks and $n_{\bar q}$ antiquarks by $z^{n_q-n_{\bar q}}$. Colour singlets require $n_q-n_{\bar q}=0\bmod N_c$; further tensor and statistics conditions may still be needed. Thus $q^{N_c-1}\bar q$ would have centre charge $N_c-2\bmod N_c$ and cannot be a singlet for $N_c>2$. There is a related, correct construction behind that intuition. The antisymmetrized cluster of $N_c-1$ quarks transforms as $\overline{\mathbf N}_c$. It can replace an antiquark **as a colour representation**. Combining it with a fundamental produces the $N_c$-quark baryon. A prescribed heavy fundamental source can be screened either by one light antiquark or by such a cluster; the two light clouds have different baryon numbers. An ordinary meson uses one quark and one antiquark for every colour rank. [Witten, baryons in the colour expansion](https://doi.org/10.1016/0550-3213(79)90232-3)

What can its low-energy Lagrangian be? At $m=0$ the would-be singlet axial symmetry has a colour anomaly. For $m>0$ the mass term also breaks it. At finite $N_c$ there is no theorem requiring a parametrically light one-flavour “pion.” If the light singlet levels actually isolated in a window are a scalar glueball $G$ and pseudoscalar $\eta$, for example, an interpolating action in a CP-invariant vacuum begins with
$$
 {\cal L}_{\rm low}=\tfrac12(\partial G)^2+\tfrac12(\partial\eta)^2
 -\tfrac12M_G^2G^2-\tfrac12M_\eta^2\eta^2-c_1G\eta^2-c_2G^3+\cdots .
$$
No parity-even quadratic $G\eta$ term is allowed at $\theta=0$. Glue with $0^{-+}$ quantum numbers can mix with $\eta$. Determine the poles and overlaps with a matrix built from $\bar q i\gamma_5q$, $G^a_{\mu\nu}\widetilde G^{a\mu\nu}$ and scalar sources in the corresponding channels. The displayed action assumes measured low levels and does not predict their ordering. For $m\gg\Lambda_c$, integrating out the quark instead gives pure Yang–Mills with matched coupling plus gauge invariants of dimension six and higher, suppressed by inverse powers of $m$. Heavy quarkonium belongs near $2m$ and a heavy baryon near $N_c m$. A baryon pole requires its own field or correlator if its sector is included.

An operational way to distinguish one and several flavours is to compare axial divergences. With one Dirac fundamental and $P=\bar q i\gamma_5 q$, a compatible normalization gives $\partial_\mu J_5^\mu=2mP+2{\cal Q}_{\rm top}$, with ${\cal Q}_{\rm top}=g_s^2G^a_{\mu\nu}\widetilde G^{a\mu\nu}/(32\pi^2)$. At $m=0$ the divergence still contains a gluonic operator. With two exactly massless flavours, a traceless flavour current cancels that colour-anomaly trace. Goldstone saturation then requires the additional dynamical fact of spontaneous breaking. This provides a concrete reason why introducing a second light flavour is a qualitative change in the meson force Lagrangian.

## 9. What survives at infinite colour?

Take the 't Hooft limit with $g_s^2N_c$ and $N_f$ fixed. The masses of ordinary mesons stay of order one and their widths vanish at leading order. A finite set of such states can describe a low-energy window. The short-distance current correlation tests what an all-energy description would need.

The electric and colour interactions in (1) are now specialized to pure colour with $g_s^2N_c=\lambda$ fixed, $N_f$ fixed, $m_f$ held specified, and the limit taken at fixed external momenta. For canonically normalized mesons, connected $n$-meson vertices scale as $N_c^{1-n/2}$ in the planar expansion. Their masses are $O(1)$, $F_\pi=O(\sqrt{N_c})$ in the broken phase, and ordinary allowed two-meson widths are $O(1/N_c)$. Baryon masses are $O(N_c)$ in units of the strong scale. Thus an $O(1)$ energy window can lose baryons while retaining many distinct mesons. This is a consequence of taking the limit at fixed energy, not an operator identity between a quark theory and a single free pion. [’t Hooft, planar expansion](https://doi.org/10.1016/0550-3213(74)90154-0) · [Witten, baryons](https://doi.org/10.1016/0550-3213(79)90232-3)

In the one-flavour joint chiral and large-colour regime write the phase of a condensate as $U=e^{i\phi}$, with $\phi$ dimensionless. One consistent local-branch normalization at small $\phi,\theta$ is
$$
 {\cal L}_\phi=\frac{f^2}{2}(\partial\phi)^2
 +m{\cal S}\cos\phi-\frac{\chi_{\rm YM}}2(\theta-\phi)^2+\cdots .
 \tag{6}
$$
Here $f^2$ and the positive condensate parameter ${\cal S}$ scale as $N_c$, while the pure-gauge topological susceptibility $\chi_{\rm YM}$ is $O(1)$. The quadratic physical mass near $\theta=0$ is $(m{\cal S}+\chi_{\rm YM})/f^2$ at this order. A multiple-branch potential is needed to discuss large changes of $\theta$. At mass zero and large finite $N_c$ this formula exhibits an anomalous $1/N_c$ contribution to the squared mass. At fixed nonzero mass the explicit mass term survives $N_c\to\infty$. For several light flavours the phase enters through $\arg\det U$; the normalization of the conventional singlet decay constant gives $m_0^2=2N_f\chi_{\rm YM}/F_0^2$ at leading order. The counting $p^2\sim m\sim1/N_c$ explains why the singlet can belong in this low-energy action. This is a controlled expansion about a phase, with coefficients to be matched. [Kaiser and Leutwyler, singlet sources and the large-colour chiral action](https://arxiv.org/abs/hep-ph/0007101)

There is an all-energy test which already fails for **any fixed finite leading-pole model**. Let $J_\mu=\bar q\gamma_\mu t q$ be a vector current with nonzero flavour generator $t$. Factor $q_\mu q_\nu-q^2g_{\mu\nu}$ out of its two-point function and use Euclidean $Q^2=-q^2$. A finite sum $\sum_{n=1}^{k}f_n^2/(Q^2+M_n^2)$, up to subtraction polynomials, is rational. Its subtracted derivative $-Q^2\Pi'(Q^2)$ tends to zero after contact terms are removed. A massless asymptotically free quark loop gives $N_c\,\mathrm{tr}_f(t^2)/(12\pi^2)$ in this normalization, up to running corrections. Equivalently the high-energy spectral density is nonzero and the polarization has a logarithm. A confining leading-planar representation by isolated poles consequently needs an infinite tower to reproduce that short-distance behavior. This proves an obstruction for the finite pole ansatz. Interacting multiparticle continua at finite $N_c$ and other possible ultraviolet descriptions have different analytic structures.

## 10. Three colours and the hadronic force

One, two and three light species give different infrared actions even at the same colour rank. In two-flavour QCD a measured axial current creates the pion. Its interaction with nucleons gives the long-distance pion-exchange part of the nuclear force.

For $N_c=3$ take $q=(u,d)$ or $(u,d,s)$ with positive masses in (1), $e=0$. If only one of these flavours is light while the others decouple, Section 8 applies. For two massless quarks assume the usual infinite-volume breaking $SU(2)_L\times SU(2)_R\to SU(2)_V$; three massless quarks give the analogous octet. The axial singlet still couples to topological charge. When $m_s$ is large relative to the momenta in question it enters the two-flavour low-energy constants. Keeping it as light instead introduces kaons and the octet eta as explicit fields. Very heavy flavours use the distinct heavy-quark expansion.

For $U=\exp(i\tau^a\pi^a/F)$ in the two-flavour normalization, $U\mapsto LUR^\dagger$, $\chi=2B M$, and the pion Lagrangian begins
$$
 {\cal L}_{\pi}^{(2)}=\frac{F^2}{4}\mathrm{tr}\!
 \left(\partial_\mu U\,\partial^\mu U^\dagger+
                 \chi^\dagger U+U^\dagger\chi\right).
 \tag{7}
$$
The matched axial source gives $\langle0|A^a_\mu|\pi^b(p)\rangle=i\delta^{ab}F_\pi p_\mu$ with $A^a_\mu=\bar q\gamma_\mu\gamma_5\tau^a q/2$ and $F_\pi$ in the approximately 92 MeV convention. The nonsinglet Ward identity fixes the divergence of that current. For a charged channel with consistently normalized density it implies $(m_u+m_d)\langle0|P_{ud}|\pi\rangle=F_\pi m_\pi^2$, up to the conventional charged Clebsch factor used on both sides. In the chiral expansion $m_\pi^2=B(m_u+m_d)+O(m_q^2\log m_q,m_q^2)$ and $F_\pi=F+O(m_q\log m_q,m_q)$. A bound on a positive mass parameter in a Ward identity alone is weaker than a pole or a bound on all states.

Expanding (7) to fourth order in the fields gives a measurable pion–pion interaction. For degenerate pions at leading order the invariant amplitude multiplying $\delta^{ab}\delta^{cd}$ in $\pi^a\pi^b\to\pi^c\pi^d$ is $(s-m_\pi^2)/F_\pi^2$; the other two isospin tensors have the crossed $t,u$ arguments. In the massless limit it vanishes at zero momentum. That low-energy zero and the residue of the axial-current pole test different coefficients or symmetries from the pole mass. The leading strong chiral action with a parity-invariant vacuum has no three-pion vertex. Interactions between pions do not require a separate gauge field made of pions. [Weinberg, pion scattering lengths](https://doi.org/10.1103/PhysRevLett.17.616) · [One-loop chiral matching](https://doi.org/10.1016/0003-4916(84)90242-2)

For a baryon-number-one or two source, keep the nucleon isodoublet $N$ in a nonrelativistic expansion. Its kinetic operator and leading derivative pion coupling contain
$$
 {\cal L}_{\pi N}=N^\dagger(i\partial_t+\nabla^2/2M_N)N+
 \frac{g_A}{2F_\pi}N^\dagger\sigma^i\tau^a N\,\partial_i\pi^a+\cdots .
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
Match $g_A$ to the nucleon axial matrix element, $F_\pi$ to the vacuum–pion current and $m_\pi$ to the pole. Local two-nucleon interactions and shorter-range channels contribute independent terms. The pole and derivative residues explain the range and the spin structure of the force. The massless chiral limit changes that range; a positive common mass makes it finite. The construction uses a colour-singlet pseudoscalar matter field with a global isospin index. [Weinberg, effective chiral Lagrangians for nucleons, pions and nuclear forces](https://inspirehep.net/literature/29549)

There is a possible baryon description inside a mesonic field theory itself. At two or more light flavours a finite-energy chiral field approaching a fixed vacuum at spatial infinity defines a map $S^3\to SU(N_f)$, with integer winding since $\pi_3(SU(N_f))=\mathbb Z$. The Skyrme construction uses this sector for a baryon. A static texture of size $R$ has a two-derivative energy proportional to $R$ in three spatial dimensions and can collapse; a positive four-derivative Skyrme term scales as $1/R$ and can stabilize a size. Matching that size, mass, quantum numbers and fluctuation spectrum is another dynamical problem. At a size of order the effective cutoff length the derivative expansion alone cannot justify the soliton mass. For a single compact singlet phase $\pi_3(U(1))=0$. For two colours with two flavours $SU(4)/Sp(4)\simeq S^5$ also has $\pi_3=0$, but the complex scalar diquark carries baryon number directly. These examples show two quite different meanings of “baryons in a bosonic theory.” [Skyrme, a nonlinear field theory](https://doi.org/10.1098/rspa.1961.0018) · [Witten, global aspects of current algebra](https://doi.org/10.1016/0550-3213(83)90063-9)

## 11. Three colours plus electromagnetism

For physical up and down charges, the neutral isovector axial current has an electromagnetic anomaly. This fixes a pion–photon amplitude under low-energy matching and gives a sensitive test of any proposed pion-only theory.

For two light quarks take the full (1) with $Q=\mathrm{diag}(2/3,-1/3)$ and add further flavours explicitly when required. For the mesonic theory let
$$
 \begin{split}
 D_\mu U&=\partial_\mu U-ieA_\mu[Q,U],\\
 {\cal L}_{\pi,\gamma}&={\cal L}_\pi^{(2)}(\partial\to D)-F_{\mu\nu}F^{\mu\nu}/4
 +e^2C\,\mathrm{tr}(Q U Q U^\dagger)+{\cal L}_{\rm anomalous}+\cdots .
 \end{split}                                                     \tag{9}
$$
The charge convention agrees with (1). In this normalization the tree-level charged–neutral squared-mass difference at degenerate light masses is $2e^2 C(q_u-q_d)^2/F^2$. The sign and size of $C$ are fixed by matching. Virtual photons also require further electromagnetic low-energy constants. Other charges, magnetic moments and attractive channels enter if dynamical leptons or nucleons are added. [Urech, virtual photons in chiral perturbation theory](https://arxiv.org/abs/hep-ph/9405341)

For the isovector current the colour anomaly cancels between flavours and the electromagnetic anomaly is proportional to $N_c(q_u^2-q_d^2)=1$. At leading chiral and electromagnetic order,
$$
 {\cal L}_{\pi^0\gamma\gamma}=-\frac{g_{\pi\gamma\gamma}}4\pi^0 F\widetilde F,\qquad
 |g_{\pi\gamma\gamma}|=\frac{\alpha}{\pi F_\pi},\quad
 \Gamma_{\pi^0\to\gamma\gamma}=\frac{|g_{\pi\gamma\gamma}|^2m_{\pi^0}^3}{64\pi}.
 \tag{10}
$$
Corrections include quark-mass effects and isospin mixing. Matching the anomaly coefficient tests more structure than simply allowing a pseudoscalar to decay electromagnetically. At positive quark masses the neutral pion is narrow but has an allowed two-photon decay. A neutral source with a nonzero soft two-photon form factor has support at arbitrarily small invariant mass. For the mass-weighted density $m_uP_u-m_dP_d$, where the smooth low-energy longitudinal form-factor assumption is made explicit in the companion calculation, that contribution to the zero-spatial-momentum Euclidean correlator falls as $t^{-5}$. A clean pion-scale exponential on intermediate times can coexist with that tail. [Adler, axial-vector vertex and the anomaly](https://doi.org/10.1103/PhysRev.177.2426) · [Source normalization, two-photon spectral density and assumptions](https://github.com/arivero/piongap/blob/e605f87/gauge-extensions.md)

At zero light-quark mass and nonzero $e$, the strong and electromagnetic chiral limits do not have the same symmetry. The charged directions acquire electromagnetic contributions to their squared masses; the neutral axial source has the anomaly above. At nonzero mass an electrically charged hadron can have a positive threshold in a sector which includes arbitrarily soft photons, so a pole isolated by a positive energy interval is a stronger requirement. Net baryon number can exclude pure photons from a baryon correlator. For physical $uud$ and $udd$ the electric charges are respectively $+1$ and zero, although both have $B=1$. The Coulomb photon renders the global infinite-volume gap zero in either mass case. Consequently the appropriate four-dimensional pion-matching conjecture in QCD plus QED concerns a specified sector or source and its inclusive thresholds.

## 12. Limits of a purely hadronic description

An all-orders low-energy expansion, an exact representation of selected observables and an ultraviolet-complete autonomous theory are three different statements. Spectra, unitarity and short-distance current correlations give ways to decide among them.

There are three questions a proposed low-energy Lagrangian can answer.

1. **Can one predict to any fixed order in small momenta?** In a broken four-dimensional chiral theory a connected meson graph with $L$ loops and vertices of chiral order $d_v$ has momentum order $D_\chi=2+2L+\sum_v(d_v-2)$, using $m_q=O(p^2)$ and the usual chiral scaling for external sources ($e=O(p)$ when dynamical photons are counted). Each fixed order needs only finitely many local terms compatible with the symmetries. Matching their renormalized coefficients and including the loops at the same order gives a regulator-independent prediction to that accuracy. Increasing the order introduces new parameters. The counting is a formal low-energy statement under the assumed scale hierarchy; it gives no convergence radius for a sum over all orders at arbitrary energies.

2. **Is the chosen Hilbert subspace closed under time evolution or scattering?** For a unitary scattering operator $S$ and projection $P$ onto retained asymptotic channels, on $\mathrm{ran}\,P$ one has
$$
 (PSP)^\dagger(PSP)=P-PS^\dagger(1-P)SP .
 \tag{11}
$$
The subtracted term is positive and its quadratic form is $\|(1-P)SP\psi\|^2$. An amplitude into an omitted channel gives a direct proof that the restricted scattering operator fails to preserve probability for that input. Use inclusive or infrared-regulated channels where a massless photon complicates Fock asymptotics. A resonance such as parapositronium is not itself an asymptotic stable particle; its two-photon width is the corresponding self-energy test and can equivalently be studied in the resolvent of a prepared state. With $Q=1-P$ the exact reduced Hamiltonian in a resolvent contains $PHQ(z-QHQ)^{-1}QHP$. Omitted on-shell states generate a cut and an imaginary part. Far below a separated threshold this kernel can be expanded locally in residual energy; massless cuts can reach the expansion point. A real, local, Hermitian pion-only Lagrangian cannot give the lost flux of (3) or (10) as unitary evolution on a one-particle sector.

3. **Does a theory exist on its own up to arbitrarily high momenta, with the microscopic observables correctly identified?** Free Maxwell theory and a free scalar in four dimensions are UV-complete Gaussian theories. At finite electron mass the photon theory with the measured $F^4$ coefficient (2) also has to reproduce the electron pair threshold. Continuing the free theory to the UV does not do that. For $SU(N_c)$ with fundamental Dirac fermions the one-loop coefficient $b_0=(11N_c-2N_f)/3$ in $\mu\,dg_s/d\mu=-b_0 g_s^3/(16\pi^2)+\cdots$ gives asymptotic freedom in the cases above. This supplies a microscopic UV framework for the non-Abelian low-energy expansions. A perturbatively positive Abelian beta function gives a Landau scale on extrapolation; it is no nonperturbative proof either of a QED fixed point or of its impossibility. For a product with a Coulomb $U(1)$ the colour factor's asymptotic freedom cannot establish the UV completion of the Abelian factor. Section 9 gives a more specific impossibility proof for a finite set of narrow poles under its stated assumptions.

An exact change of variables, if proved in a specified sector, is a different way a purely bosonic description can be complete. In four dimensions a clean control is a **free Abelian two-form** $B_{\mu\nu}$ on topologically trivial spacetime. Its gauge-invariant field strength is the three-form $H=dB$. The equations $dH=0$ and $d{*H}=0$ identify ${*H}$ locally with $d\phi$ and give the free massless wave equation for $\phi$. Equivalently, integrating an unconstrained Gaussian three-form with a scalar Lagrange multiplier for $dH=0$ produces the scalar kinetic action with inverse coupling, including the source contact terms. For local field-strength correlators this free duality is exact. Global flux sectors, boundaries and compact periods require their own matching. This control uses a *two-form* gauge field. The four-dimensional photon of (1) is a one-form with two polarizations; its Maxwell dual is another one-form. None of the interacting four-dimensional Dirac examples reviewed here has thereby acquired an exact finite pion-only UV dual.

**A sufficient test for an exact dual.** Suppose a proposed bosonic theory and a microscopic continuum theory are each defined for sources at all length scales, with reflection positivity and time translations. Match the vacuum and an algebra of smeared observables, including products and adjoints, and suppose *all* corresponding Euclidean moments agree. On positive-time words the reflected two-point form then agrees term by term, including all finite linear combinations. Sending a bosonic word to its microscopic partner is well defined on the null-space quotient and preserves the inner product. It extends by completion to an isometry, onto the cyclic sector if the matched words span that sector densely. Matching time shifts intertwines the transfer semigroups and hence their Hamiltonians. Density in every physical sector is needed for full spectral equivalence. This gives a positive criterion: a continuum bosonic construction satisfying these hypotheses needs no extra UV prescription for the matched observables. A derivative expansion around zero momentum, or a few matching masses, supplies only a small fraction of the hypotheses. [Osterwalder and Schrader, reconstruction from Euclidean Green functions](https://doi.org/10.1007/BF01645738)

In a strict decoupling example with the charged mass sent to infinity at fixed finite energy and fixed low-energy electric normalization, the four-photon coefficient and all inverse-mass corrections of the electron loop disappear. The resulting free Maxwell theory has its own continuum definition. At *finite* charged mass this strict-limit example supplies no all-energy equivalence. Similarly, a measurable flavour-sector mass and an exactly normalized symmetry current do not demonstrate density in sectors carrying baryon number.

### A calculable distinction between all orders and all energies

The one-loop photon two-point function makes the distinction precise without a confinement assumption. For one massive unit-charge Dirac field, subtract the transverse vacuum polarization at $s=0$ and choose the sign in which the absorptive part is positive. Feynman parametrization gives
$$
 \widehat\Pi(s)=\frac{2\alpha}{\pi}\int_0^1 dx\,x(1-x)
       \log\frac{m_e^2}{m_e^2-sx(1-x)-i0}.
$$
For $|s|<4m_e^2$, $|sx(1-x)/m_e^2|<1$ uniformly on any compact subdisk. Expanding the logarithm and integrating term by term yields
$$
 \widehat\Pi(s)=\frac{2\alpha}{\pi}\sum_{n\ge1}
 \frac{[(n+1)!]^2}{n(2n+3)!}\left(\frac{s}{m_e^2}\right)^n .
 \tag{12}
$$
The first coefficient is $\alpha s/(15\pi m_e^2)$. Above threshold the range $x(1-x)>m_e^2/s$ contributes an imaginary part. Its integral is
$$
 \mathrm{Im}\,\widehat\Pi(s+i0)=\frac{\alpha}{3}
 \left(1+\frac{2m_e^2}{s}\right)\sqrt{1-\frac{4m_e^2}{s}}
 \qquad(s>4m_e^2).
$$
This is an actual convergent expansion to *every order in momentum at one loop*. The branch point fixes its radius. No finite Taylor polynomial has the cut. In this example the whole analytic germ and a prescription for analytic continuation can recover the one-loop amplitude; its continuation contains the charged-pair threshold that was integrated out in the local action. The result is a two-point calculation at fixed perturbative order, not an all-loop statement for QED. It gives a practical diagnostic for stronger claims about a mesonic action. [Schwinger, vacuum polarization](https://doi.org/10.1103/PhysRev.82.664)

![The subtracted one-loop polarization below the pair threshold and its absorptive part across threshold. The variable is invariant mass squared in units of four electron masses squared. The Taylor curves use the coefficients in Eq. (12).](electron-threshold.png)

### Four-dimensional decision table

| Case | What is established or controlled | What would be required for a stronger statement |
|---|---|---|
| Massive one- and two-lepton QED | Low-energy photon matching below pair thresholds and a perturbatively matched bound-state pole or width near an isolated resonance. Exact relative flavour number protects off-diagonal muonium from pure annihilation. | Include massless photons for radiative amplitudes, and charged or higher bound-state channels as their thresholds are approached. |
| Massless QED | Gapless charged fields belong in the weak-coupling Dirac theory; a Coulomb photon gives a zero global gap. | A proposed massive pion-only phase needs evidence for different dynamics. |
| Two colours, one flavour | Exact colour and Pauli selection of operators. There is no broken generator for the usual $SU(2)\to Sp(2)$ condensate. | Spectral data must establish any isolated singlet or vector resonance and the energy window for its interactions. |
| Two colours, two flavours, with or without charge | Chiral and electromagnetic matching order by order in the stated broken, aligned phase. The neutral diquark assignment for opposite charges is exact. | Prove phase assumptions, measure low-energy constants and bound other light states. |
| General and three colours with massive or massless quarks | Asymptotic freedom of the colour interaction in the stated flavour range. Chiral amplitudes follow in the broken phase at light masses. Heavy quark decoupling yields a different effective action. | A finite meson-only description of the entire four-dimensional UV theory is unestablished. Thresholds, anomalies and high-energy correlators constrain any such equivalence. |
| Infinite colour | Planar widths vanish at leading order. A finite pole ansatz fails the short-distance vector-current test. | A complete planar dual would need the entire tower, its residues and a consistent definition of the limit. |
| Three colours plus a photon | The anomaly matches a two-photon amplitude; long-range photons make the full gap zero. | A sector-specific lower bound still needs control of every accessible state, including soft radiation. |

For a photon in a Coulomb vacuum the gap statement follows directly from momenta. In a periodic spatial box take a transverse mode with $|\mathbf k|=2\pi/L$. Along a massless photon branch its energy tends to zero as $L\to\infty$; in infinite space wave packets can have arbitrarily small positive energy. A proof about a flavour-protected sector cannot remove these vectors from the full vacuum Hilbert space. Conversely, if only elastic amplitudes strictly below the first omitted threshold are requested, the low-energy constants can be measured there and used without specifying a unique UV model. That predictive independence below cutoff is the sense in which many mesonic calculations need no explicit completion.

## 13. What changes in other dimensions?

Counting physical gauge polarizations and the mass dimension of the coupling explains why a bosonized result in one spatial dimension, a dual photon in two, and a five-dimensional Yang–Mills effective action have different ultraviolet interpretations.

In spacetime dimension $D$ a free massless vector has $D-2$ transverse polarizations and the Yang–Mills coupling in canonical normalization has engineering dimension $(4-D)/2$. Those two counts already change the force and the types of observable that can survive a field elimination.

**$1+1$.** There is no transverse Maxwell photon. In massless one-flavour QED with unit charge, bosonization and Gauss's law give the physical neutral scalar a squared mass $e^2/\pi$ on the infinite line in the usual vacuum. The local physical boson is free and stable. For two massless unit-charge Dirac flavours, the charge combination has squared mass $2e^2/\pi$ and the orthogonal flavour mode is massless; counting components of a four-dimensional chiral multiplet would overcount these degrees of freedom. Fermion masses generate normal-ordered cosine interactions in bosonic variables. Keeping all the bosonized fields with the correct zero modes and vacuum angle retains the full operator content covered by bosonization. Dropping the heavy combination is a further effective approximation. This exact example answers a question left open in four dimensions because the microscopic theories themselves are different. [Schwinger, gauge invariance and mass](https://doi.org/10.1103/PhysRev.128.2425) · [Hetrick, Hosotani and Iso, two-dimensional massive flavours](https://arxiv.org/abs/hep-th/9502113)

**$2+1$.** A noncompact free Maxwell field has one local polarization. On a contractible patch its two-form field strength is dual to a scalar derivative. Charged matter, compact flux, induced Chern–Simons terms and monopole events can change that identification or the infrared spectrum. In the semiclassically controlled compact Abelian sector of the three-dimensional Georgi–Glashow model, a monopole gas generates a periodic dual-photon potential and a mass scale. That derivation requires its particular Higgs regime and monopole weight. The gauge coupling has positive mass dimension; perturbative ultraviolet divergences have a different count from four-dimensional QCD. A four-component Dirac field in three spacetime dimensions is reducible; a comparison must state how the two irreducible fermions and parity are treated. [Polyakov, monopoles and confinement](https://doi.org/10.1016/0550-3213(77)90086-4)

**$4+1$.** There are three transverse vector polarizations. The gauge coupling has mass dimension $-1/2$, so the dimensionless loop expansion involves $g_5^2 E$ with group and phase-space factors. A bare five-dimensional Yang–Mills–Dirac Lagrangian requires higher-dimensional counterterms and a cutoff in ordinary perturbation theory. Compactification introduces a radius, Kaluza–Klein modes and often scalar zero modes. Truncating them requires another separation of scales. Certain supersymmetric five-dimensional theories admit evidence for nontrivial UV fixed points with additional degrees of freedom. A specific fixed-point construction would be needed before assigning such a completion to an ordinary nonsupersymmetric gauge–meson model. [Seiberg, supersymmetric five-dimensional fixed points](https://arxiv.org/abs/hep-th/9608111)

## 14. What a constructive Yang–Mills or QCD input contributes

An existence theorem specifying a gauge-invariant field and its Ward identities supplies a concrete microscopic side for matching. To infer a hadron mass or a whole spectrum still requires an infrared estimate for the specified physical states.

For the four-dimensional project two microscopic inputs must be kept distinct. The released pure Yang–Mills construction provides a pure-gauge field hierarchy and a stress trace. Its vacuum contains no Dirac sea. The massive-QCD construction specifies one six-flavour Wilson sequence with a fitted positive distinct mass for each flavour, associated axial and vector identities, a baryon field and a selected reconstruction. Changing from six flavours to exact two-flavour isospin, sending a quark mass to zero, or adding a photon changes a premise. The release identifies physical sources for a matching argument on its own sequence. It supplies neither the numerical low-energy couplings of (7) nor their spectral saturation by pions. [Massive-QCD endpoint](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Plata/Massive.lean) · [Pure-gauge trace interface](https://github.com/arivero/piongap/blob/e605f87/glue-trace-matching.md)

The finite-volume coverage test complements operator matching. Choose vacuum-subtracted hadron columns $W$ orthonormal in the *microscopic* physical space and the low spectral projector $S_{<E_*}$. Then $\inf_{\|u\|=1,\,u\in\mathrm{ran}S_{<E_*}}\|W^\dagger u\|^2>0$ quantifies which states the interpolators can see. A separate estimate on the matching error in time evolution can turn this number into an energy bound. An open colour-chain calculation illustrates both a positive overlap and a family of short strings which misses states by dimension. It is a finite-dimensional test in another dimension. In four-dimensional QCD the residual, complementary spectral weight, cutoff removal and subsequent volume limit still need estimates on the actual source family. [Coverage theorem and computed examples](https://github.com/arivero/piongap/blob/e605f87/papers/hadron-coverage/paper.md)

### A release-linked Lean demonstration

The new client imports the pinned six-flavour existence theorem and uses its **fermion grading** $(-1)^F$. This grading counts fermionic field insertions and is independent of the spatial parity in $0^{-+}$. Let $S_n(x;v_1,\ldots,v_n)$ be a phase Euclidean moment at distinct points and suppose each field is a grading eigenvector of eigenvalue $c_i$. Invariance and multilinearity give $S_n=(\prod_i c_i)S_n$. Thus an odd number of odd insertions gives zero. This argument applies to arbitrary even insertions; a quark bilinear is even because its two Grassmann generators each change sign. The quotient to physical fields and the PCAC field rescaling preserve that grading in the release.

More specifically, on one released scaling witness Lean extracts an odd three-quark baryon $B$ with positive reflected $B^\dagger B$ signal at some positive separation in **every phase**. In each of those same phases the separated mixed two-point moment of an even field with $B$ vanishes. The theorem includes the actual renormalized pseudoscalar density, in particular the off-diagonal densities calibrated by the release. Hence a meson-only even source family gives zero in an entire mixed channel while the baryon itself is nonnull. A lower bound on the baryon energy, its pole mass, and a complete hadronic UV action each need additional information. This is an exact selection rule on the constructed six-flavour theory. It is not a formalization of chiral symmetry breaking or of all the effective Lagrangians in this review.

The client and the separate pure-Yang–Mills stress-trace client were checked with Lean 4.32.0 against their respective compiled release endpoints. The printed dependencies of the selection theorem are propositional extensionality, classical choice and quotient soundness. The pure-gauge client establishes a nonzero short-distance trace reading on its specified witness. To reproduce the matter check in a built checkout of the pinned massive proof, run **lake env lean** from its **proof** directory with the absolute path to **HadronSelection.lean**. [New selection proof](https://github.com/arivero/piongap/blob/main/lean/HadronSelection.lean) · [Ward identities in reconstructed fields](https://github.com/arivero/piongap/blob/e605f87/lean/WardProbe.lean) · [Pure-gauge client](https://github.com/arivero/piongap/blob/e605f87/lean/PureTrace.lean)

## 15. Conclusions

In four-dimensional massive QED the photon is the correct light field far below the charged mass. A positronium pole is useful in a different window, and its matched two-photon width gives a quantitative lifetime. Adding a muon supplies an electrically neutral channel protected by relative flavour number. Changing to two colours changes the representation theory: one Dirac flavour permits a vector baryon and no ordinary Goldstone multiplet; a second light flavour permits a scalar diquark in the same chiral multiplet as the pions. Gauging opposite charges can leave precisely that diquark neutral. For three or more colours the ordinary meson uses a quark and an antiquark, while an $N_c$-quark determinant creates a baryon. At large colour rank even stable narrow mesons must extend beyond a finite list to reproduce a quark current at short distance.

A mesonic Lagrangian can predict scattering and forces at any fixed chiral order once its finite set of coefficients at that order is matched. An all-energy identification requires more: closure against omitted channels, the correct short-distance correlations, and completeness in each claimed sector. Four-dimensional QCD plus QED exhibits all three tests in one theory, through the pion–photon amplitude, the quark current, and the baryon sector. These are concrete criteria by which a proposed ultraviolet-complete mesonic theory could succeed or fail.
