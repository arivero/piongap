---
title: From hadrons to nuclei and electrons
subtitle: Existence of a rest-frame Hamiltonian and the alpha-decay channel
date: 2 December 2026
---

A nucleus, a daughter nucleus accompanied by an alpha particle, and electrons can share a single quantum dynamics. For finitely many channels with given positive masses, a square-root kinetic energy and bounded Hermitian interactions define a unique self-adjoint Hamiltonian on the free kinetic domain. It generates unitary evolution for every real time in infinite spatial volume. The construction also gives a bound electron in a simple finite-size atom. Predicting which nuclei bind, or how long an alpha-emitting level lives, requires additional information about the strong interaction. The difference is visible in an explicit continuum channel with positive energy release and nonzero coupling that still has an embedded eigenstate.

## What must be matched

Work in units $\hbar=c=1$. At momenta below hadron excitations, QCD with electromagnetism can be matched to nucleons, pions, electrons and photons. A hadron's mass, charge, electromagnetic form factors and pion couplings have distinct matching observables. The electron mass and electromagnetic coupling are further inputs. The pion pole and the pion–nucleon axial vertex determine the long-range one-pion-exchange kernel. Short-distance two-nucleon operators and, at the relevant orders, three-nucleon operators have coefficients that require few-body data or a microscopic calculation. An attractive eigenchannel of the pion tensor force alone does not determine the deuteron binding energy. [Teaching edition, appendix A](https://github.com/arivero/piongap/blob/108e725/papers/gauge-to-hadrons/teaching/paper.md) · [Weinberg's chiral nuclear forces](https://doi.org/10.1016/0550-3213(91)90231-L) · [Epelbaoum, Glöckle and Meißner on energy-independent potentials](https://arxiv.org/abs/nucl-th/9801064)

There are two practical descriptions of nuclear channels. With nucleons resolved, a stable nucleus must appear as a normalizable internal state below its allowed breakup thresholds. A metastable level requires scattering or spectral information. At coarser resolution a stable nucleus and an alpha particle can be assigned their measured rest masses as effective species. The parent level and its coupling to outgoing clusters must then be matched, for example to a resonance position and a channel residue. If both representations are used together, an explicit channel projection or subtraction must prevent double counting of the same nucleon states. The bare energy of a parent level can shift when channels are coupled. [Feshbach's reaction-theory projection](https://doi.org/10.1016/0003-4916(58)90007-1)

The Hamiltonian below uses a positive-energy particle sector, finite spin multiplicities and instantaneous forces in a chosen frame. Recoil retains the exact free dispersion for electrons and heavy clusters alike. Spin forces, magnetic terms and finite-size effects can be matched to a chosen order. Real pair creation and radiative photon states require additional channels. Interacting boosts satisfying the Poincaré relations and cluster separability are further requirements for a fully relativistic many-body theory. A finite list of masses and a square-root dispersion do not by themselves construct those boosts. [Polyzou on interacting Poincaré representations and clusters](https://arxiv.org/abs/nucl-th/0201013)

## The action after the descent

The low-energy variables are channel wavefunctions $\Psi_c(x_1,\ldots,x_{n_c};t)$ with spin indices. In a fixed total-charge sector let $H_{cc}$ be the kinetic and diagonal interaction operator, and $W_{cc'}=W_{c'c}^\dagger$ the transition kernel between different channels. With the scalar product linear in its second entry, the quantum-mechanical action is
$$
 \begin{split}
 I[\Psi]=\int dt\,\bigg\{&
 \frac{i}{2}\sum_c\big(\langle\Psi_c,\dot\Psi_c\rangle-
                        \langle\dot\Psi_c,\Psi_c\rangle\big)
 -\sum_c\langle\Psi_c,H_{cc}\Psi_c\rangle\\[-2pt]
 &-2\operatorname{Re}\sum_{c<c'}\langle\Psi_c,W_{cc'}\Psi_{c'}\rangle
 \bigg\}.
 \end{split}
$$
Independent variations of the real and imaginary parts with fixed time endpoints give $i\dot\Psi_c=H_{cc}\Psi_c+\sum_{c'\ne c}W_{cc'}\Psi_{c'}$. For the diagonal, spin-independent case with a coordinate potential, the corresponding particle Lagrangian in the chosen frame is $L_c=-\sum_jm_{cj}\sqrt{1-|\dot x_j|^2}-V_c(x)$ for $|\dot x_j|<1$. Its Legendre transform gives the positive-energy square roots below. The wavefunction action also covers nonlocal kernels and changes of cluster content. The symbol $a$ below is the electromagnetic coupling; the emitted alpha particle is a composite species with its own rest mass and charge $+2$.

Matching requires the nuclear rest energies and the elastic charge form factors, then the scattering amplitudes or matrix elements connecting the retained clusters. For a charged spin-zero nucleus with a smooth form factor, the small spacelike momentum slope in $F(\mathbf q^2)=Z[1-\mathbf q^2\langle r^2\rangle/6+\cdots]$ fixes a charge radius in addition to the charge $Z$. Neither number fixes the probability amplitude for forming an alpha cluster. Fixing $a$ and the strong few-body interaction defines a Hamiltonian once a regulator and its parameters have also been specified. Deriving that Hamiltonian from the quark theory would require controlling the omitted channels. In particular an unbroken photon permits arbitrarily soft radiation. A conservative particle theory has a specified observable range and accuracy even below the pair-creation threshold.

## A continuum mechanics for specified interactions

Fix a finite nonempty set of channels $c$. Channel $c$ contains a fixed finite number $n_c$ of particles with positive masses $m_{cj}$, charges $q_{cj}$ in positron units and a finite-dimensional spin space $S_c$. Its Hilbert space is $L^2(\mathbb R^{3n_c},S_c)$, with the appropriate permutation symmetry for identical particles. Use the orthogonal direct sum for coupled channels. Choose interactions which respect this symmetry and the conserved total charges. Before separating centre-of-mass motion, define the free operator in momentum space by

$$
 t_c(p)=\sum_{j=1}^{n_c}\sqrt{m_{cj}^2+|p_j|^2},\qquad
 (T\widehat\psi)_c=t_c\widehat\psi_c,\qquad
 D(T)=\{\psi:\ \sum_c\|t_c\widehat\psi_c\|_2^2<\infty\}.
$$

For example, the finite-size Coulomb interaction can be specified by the real multiplier

$$
 C_c(x)=\sum_{i<j}\frac{q_{ci}q_{cj}}{\sqrt{|x_i-x_j|^2+R_{cij}^2}},\qquad R_{cij}>0 .
$$

This kernel has a Coulomb tail and a finite value at coincidence. Other bounded charge profiles work as well. Let $V_s$ be any bounded self-adjoint residual strong interaction and let $J$ be a bounded map on the direct sum, with allowed transitions placed in its off-diagonal blocks. A finite cutoff on derivative or contact interactions is one way of obtaining such operators. For real electromagnetic coefficient $a$, set

$$
 V=V_s+aC+J+J^\dagger,\qquad H=T+V.
$$

**Existence.** $H$ is self-adjoint on $D(T)$ and satisfies
$H\ge \min_c\sum_jm_{cj}-\|V\|$. In particular $U(t)=e^{-itH}$ exists for all $t\in\mathbb R$, preserves norm and gives the unique strong solution of $i\dot\psi=H\psi$ for initial data in $D(T)$. All Hilbert-space initial data have a strongly continuous unitary orbit. This statement is independent of the microscopic derivation of the coefficients. The bound applies at fixed particle contents and fixed regulators.

To see this directly, each real multiplier is self-adjoint on its maximal domain. The two inverses $(t_c\pm i)^{-1}$ are bounded multipliers into that domain. The Fourier transform, finite direct sum and reducing permutation subspaces preserve self-adjointness. For any densely defined $T$ and bounded $V$, continuity of $x\mapsto\langle z,(T+V)x\rangle$ on the kinetic domain with the Hilbert-space norm is equivalent to continuity of $x\mapsto\langle z,Tx\rangle$. Therefore $(T+V)^\dagger=T^\dagger+V^\dagger$ on precisely $D(T^\dagger)$. The lower bound follows from the quadratic form, and the spectral theorem gives the unitary group. [Stone's one-parameter unitary groups](https://doi.org/10.2307/1968538) · [Kato's operator and form perturbation theory](https://link.springer.com/book/10.1007/978-3-642-66282-9)

**One binding conclusion.** Consider a positive nucleus of mass $M$ and an electron of mass $m$ in the zero total momentum fibre. Use only $-g/\sqrt{|x|^2+R^2}$ with $g,R>0$. The free threshold is $M+m$. The potential is relatively compact with respect to the free resolvent. Indeed the resolvent maps $L^2$ into $H^1$, multiplication by the potential restricted to a ball is compact by local Rellich compactness, and the sup norm of its tail tends to zero. Consequently the essential spectrum still starts at $M+m$.

Take a smooth normalized test function $\phi$ supported in $1<|x|<2$ and set $\phi_L(x)=L^{-3/2}\phi(x/L)$. The inequality $\sqrt{m^2+p^2}-m\le p^2/(2m)$ bounds the kinetic excess by $\|\nabla\phi\|_2^2/(2\mu L^2)$, where $\mu^{-1}=m^{-1}+M^{-1}$. The attraction is at most $-g/\sqrt{4L^2+R^2}$. The expectation therefore lies below threshold for large $L$, giving an actual discrete eigenvalue. For a finite-range attractive nuclear force the negative $1/L$ tail driving this argument is absent. A trial energy below a justified nuclear breakup threshold would instead supply a binding test for that interaction.

### A sufficient point-Coulomb condition

For mobile particles in three dimensions the unregularized Coulomb form can also be handled in a specified subcritical range. In one channel, Kato's inequality $|x|^{-1}\le(\pi/2)|p|$ holds as a quadratic-form inequality on $H^{1/2}(\mathbb R^3)$. Fixing the other coordinates, translating the origin to $x_j$ and integrating bounds the pair form by $(\pi/2)\langle |p_i|\rangle$. Interchanging $i,j$ and averaging yields $(\pi/4)\langle |p_i|+|p_j|\rangle$. Define

$$
 \rho_c=\frac{\pi |a|}{4}\max_i\sum_{j\ne i}|q_{ci}q_{cj}|.
$$

The absolute Coulomb form is bounded by $\rho_c\langle T_c\rangle$. If $\max_c\rho_c<1$, the KLMN form theorem gives a unique self-adjoint operator associated with the closed semibounded sum on the free *form* domain $D(T^{1/2})$. Bounded strong and channel terms can be added there. This sufficient condition counts repulsive pairs as well and can be quite conservative. A fixed external Coulomb centre has no kinetic energy to share in the pair estimate. For one attracted mobile particle the corresponding sufficient bound is $g<2/\pi$. The form theorem specifies the distinguished form realization and makes no claim that its operator domain equals $D(T)$. The singular unregulated pion tensor force and a three-dimensional delta interaction require their own short-distance prescription. [Herbst's relativistic Coulomb operator](https://doi.org/10.1007/BF01609852) · [Kato, quadratic forms](https://link.springer.com/book/10.1007/978-3-642-66282-9)

## The parent and the outgoing threshold

Take an initial nuclear level $(A,Z)$ and $n_e$ electrons. The alpha channel contains a daughter $(A-4,Z-2)$, a ground-state alpha $(4,2)$ and the same total number of electrons, possibly redistributed or ionized. Both sides have baryon number $A$ and charge $Z-n_e$. Rotations, parity and particle statistics impose further selection rules. In a nuclear ground-state alpha channel, for example, $J_\alpha^{\pi}=0^+$ and orbital angular momentum must couple to $J_D$ to give $J_P$ with $\pi_P=\pi_D(-1)^\ell$.

Work at zero total momentum with translation-invariant channel interactions. Choose specified asymptotic clusters and internal levels whose interactions vanish upon separation. The threshold is the sum of their rest energies, including the rest mass of each free spectator electron. This assertion about a physical continuum requires a cluster or essential-spectrum argument. In the two-body example above it follows from relative compactness. In the one-level model below the coupling has finite rank in the relative space, which also preserves the essential spectrum. Boundedness of an arbitrary off-diagonal interaction alone is insufficient to identify a breakup threshold.

For bare nuclei write $Q_{\rm nuc}=M_P-M_D-M_\alpha$ for the selected nuclear levels. For electrons in specified internal states let $B_P,B_D,B_{\rm He}$ be their positive total binding energies relative to free electrons and the respective nuclei, with $B=0$ for completely stripped fragments. At the separation threshold the electron rest masses cancel and

$$
 Q_{\rm channel}=Q_{\rm nuc}-B_P+B_D+B_{\rm He}.
$$

Nuclear excitation of the parent raises the available energy and excitation of a final cluster lowers it. In neutral ground states the conventional value is $Q_\alpha=M_{\rm atom}(P)-M_{\rm atom}(D)-M_{\rm atom}({}^4{\rm He})$. A specified final ion plus free electrons can have a different threshold. Solid-state or molecular binding would likewise have to be included when resolved. [Atomic Mass Evaluation 2020, Appendix C](https://www-nds.iaea.org/amdc/ame2020/AME2020-a.pdf#page=29)

For two outgoing clusters of rest masses $d,a_\alpha>0$, momentum conservation gives equal and opposite momenta. If the parent's available rest energy is $M$, their energy is

$$
 E(k)=\sqrt{d^2+k^2}+\sqrt{a_\alpha^2+k^2}.
$$

It rises continuously and strictly from $d+a_\alpha$ to infinity for $k\ge0$. There is positive relative momentum exactly when $Q=M-d-a_\alpha>0$. At equality only $k=0$ is possible. Squaring gives $k=\sqrt{[M^2-(d+a_\alpha)^2][M^2-(d-a_\alpha)^2]}/(2M)$ on the open channel. Additional free electrons give a many-body phase space. For an unstable parent the relevant physical energy is that of the prepared spectral component or the narrow resonance, with any coupling-induced shift included.

For positive daughter charge the emitted alpha encounters repulsion outside the nuclear surface. In the unscreened region this has the tail $2(Z-2)\alpha_{\rm em}/r$. The centrifugal interaction can further suppress transmission in an allowed partial wave. Electron screening changes the large-distance potential, with neutral atomic clusters carrying zero monopole charge at asymptotic separation. At energies below the barrier a nonzero decay width needs an allowed outgoing continuum, an internal alpha-formation amplitude and nonzero on-shell coupling through the barrier. A measured example is $^{209}{\rm Bi}\to{}^{205}{\rm Tl}+\alpha$. De Marcillac and coauthors reported an energy release of $3137\pm1_{\rm stat}\pm2_{\rm syst}$ keV and a half-life of $(1.9\pm0.2)\times10^{19}$ years. These are separate observations. The sign of $Q$ accounts for the open channel and the half-life requires dynamics. [Barrier penetration, Gamow](https://www.nature.com/articles/122805b0) · [Thomas's channel treatment](https://academic.oup.com/ptp/article/12/3/253/1866337) · [Original bismuth measurement](https://www.nature.com/articles/nature01541)

## Transfer into a continuum and the lifetime

At rest, consider one parent level and a Hilbert space of outgoing states with self-adjoint Hamiltonian $H_f$. A form factor $g$ of finite Hilbert norm defines a bounded transition. With inner product linear in the second argument,

$$
 H(c,f)=\bigl(M_0 c+\langle g,f\rangle,\; cg+H_f f\bigr),
 \qquad D(H)=\mathbb C\oplus D(H_f).
$$

For the state $(1,0)$ and the projection $P_f$ onto the final channel, differentiating its unitary orbit at zero gives

$$
 \lim_{t\to0}\frac{\|P_f e^{-itH}(1,0)\|^2}{t^2}=\|g\|^2.
$$

This establishes short-time transfer when $g\ne0$. At $g=0$ the two channels evolve independently for all time. A pair of coupled discrete levels can also have this short-time transfer and a finite avoided crossing, with oscillatory return. An irreversible decay law would require additional spectral or scattering information.

For $\operatorname{Im}z>0$ the Schur complement gives the parent resolvent

$$
 \langle (1,0),(z-H)^{-1}(1,0)\rangle
 =\left[z-M_0-\int_{\mathbb R}\frac{d\mu_g(E)}{z-E}\right]^{-1},
 \qquad \mu_g(I)=\langle g,\mathbf 1_I(H_f)g\rangle .
$$

This is the Friedrichs model. A positive continuous spectral density $d\mu_g/dE$ at $\lambda$ makes $\int |E-\lambda|^{-2}d\mu_g(E)$ diverge. The final-component eigenvector equation then excludes an eigenstate at $\lambda$ with nonzero parent component. A simple resonance pole and an approximately exponential lifetime require further regularity and control of the continuum. For instance, in the usual weak-coupling regime the leading width for $g\mapsto\epsilon g$ reads $2\pi\epsilon^2(d\mu_g/dE)(M_0)$. Coulomb-distorted outgoing states and nuclear formation enter the same spectral measure. [Friedrichs on perturbing continuous spectra](https://doi.org/10.1002/cpa.3160010404)

**A continuum with complete transfer.** One can exhibit a model in which the late-time parent probability actually tends to zero. Set $E_0=d+a_\alpha$ and choose $M_0>E_0$. For $x>0$ take

$$
 \rho_g(E_0+x)=\eta x\,e^{-x/\Lambda-\beta/\sqrt x},
 \qquad \rho_g(E)=0\ \text{for }E\le E_0 ,
$$

with $\eta,\Lambda,\beta>0$ and $\eta\Lambda<M_0-E_0$. This smooth choice suppresses the onset at threshold. It is an assigned form factor. For the actual free dispersion $E(k)$ above, a radial coupling satisfying $4\pi k^2|g(k)|^2=\rho_g(E(k))E'(k)$ realizes it in $L^2(\mathbb R^3,d^3k)$. No finite-volume limit enters this example.

Write $\Sigma(z)=\int\rho_g(E)/(z-E)\,dE$. Below threshold $z-M_0-\Sigma(z)$ is strictly increasing, and its threshold limit is at most $E_0-M_0+\eta\Lambda<0$. There is no pole there. Above threshold the imaginary part of its upper boundary value is $\pi\rho_g(E)>0$. The density extends smoothly by zero and decreases rapidly, so its Cauchy transform has continuous boundary values on compact real intervals. Stieltjes inversion gives a purely absolutely continuous parent measure with density

$$
 \frac{\rho_g(E)}{[E-M_0-\operatorname{Re}\Sigma(E+i0)]^2+\pi^2\rho_g(E)^2}.
$$

This density integrates to one, the norm squared of the parent vector. Its Fourier transform is the parent survival amplitude and tends to zero by the Riemann–Lebesgue lemma. The outgoing-channel probability therefore tends to one, consistently with unitary evolution of the complete system. This example establishes the existence of genuine continuum transfer without prescribing a physical nuclear half-life.

**An embedded state at positive energy release.** Choose $E_*$ inside the free two-cluster continuum, choose $h\in D(H_f)$ supported spectrally a positive distance above $E_*$ and put $g=(H_f-E_*)h\ne0$. Set $M_0=E_*+\langle g,h\rangle$. This is real and above threshold. Direct substitution yields $H(1,-h)=E_*(1,-h)$. The bounded finite-rank coupling leaves the continuum present at $E_*$. Thus both positive energy release and a nonzero transition norm can coexist with an embedded eigenstate carrying parent weight. Deciding a physical width requires the *on-shell* strength and channel dynamics.

## Formal scope

The Lean client proves the adjoint identity including equality of domains on any complex Hilbert space, and self-adjointness for the sum with bounded strong, real-scaled electromagnetic and adjoint-paired transition terms. It also proves the two-body open-channel equivalence and the short-time projected-norm limit for a differentiable orbit. The Fourier multiplier construction, all-time evolution by the spectral theorem, variational atomic binding, point-Coulomb form estimate and Friedrichs examples are written proofs. The matching coefficients and any measured lifetime remain physical inputs. These are applications of established spectral theory and nuclear reaction theory. [Lean client](https://github.com/arivero/piongap/blob/main/lean/NuclearDynamics.lean)

With the compiled PionGap sibling checkout, the following Bash commands replay the client from the PionGap root using Lean 4.32.0 and Mathlib revision `81a5d257c8e410db227a6665ed08f64fea08e997`.

```bash
pion_note="$PWD/lean/NuclearDynamics.lean"
(
  cd ../ym-release/OpenAI-YM-20261028 || exit 1
  pion_deps=(.lake/packages/*/.lake/build/lib/lean)
  IFS=:
  export LEAN_PATH="${pion_deps[*]}"
  "$(elan which lean)" -j1 -DwarningAsError=true "$pion_note"
)
```

All five printed declarations report `propext`, `Classical.choice` and `Quot.sound`.
