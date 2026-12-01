# Which threshold does a color-singlet pion source see?

In a theory with a Coulomb photon, even a local neutral quark bilinear can create states of arbitrarily small invariant mass. For electromagnetic quark charges, the neutral pseudoscalar correlator has a positive two-photon contribution proportional to $t^{-5}$ at zero spatial momentum. Gauging only $B-L$ gives a different answer in this channel. Breaking extended color at a high scale can remove its massless vector, while leaving a calculable light lepton-pair cut in the same hadronic channel.

The calculations below assume a four-dimensional vacuum, infinite spatial volume, and natural units. The hadronic matching uses conventional two-flavor currents and, where specified, the spontaneously broken chiral effective theory with positive light-quark masses. The local YM review derives the extended-color branching rules in notes 3 and 7 under `ym-release/fork-review/independent-review/notes/`. The QCD assessment identifies the continuum current normalization still required to import a physical Ward identity into that construction. The external-flux energies in the QCDString construction concern a different Hilbert space with prescribed sources. [QCD current assessment](https://github.com/yang-mills-group/QCD/blob/9b2971888b9d525431bdb398ae2cb3ac33bf28e5/docs/mass-current-normalization.md#the-remaining-continuum-check) · [QCDString, color sources and screening](https://github.com/arivero/qcdstring/blob/1230eb80fbad92c273592b51b267d025c59b31a1/outputs/1998-colour-across-dualities/paper.md)

## A neutral pion interpolator with a two-photon cut

Let $A^3_\mu=\bar q\gamma_\mu\gamma_5\tau^3q/2$, $P_f=\bar f i\gamma_5 f$, and choose the mass-weighted, gauge-invariant source $O=m_uP_u-m_dP_d$. In pure QCD its axial Ward identity gives $\langle0|O|\pi^0\rangle=F_\pi m_\pi^2$, with $F_\pi$ in the 92 MeV convention. This specifies the source also away from the pion mass shell. In QCD with a canonically normalized Abelian gauge field, use $D_\mu=\partial_\mu+ieq_f A_\mu$, $\widetilde F^{\mu\nu}=\epsilon^{\mu\nu\alpha\beta}F_{\alpha\beta}/2$. Up to the joint sign convention for $\gamma_5,\epsilon$, the anomalous Ward identity is

$$
\partial^\mu A^3_\mu=O+cF_{\mu\nu}\widetilde F^{\mu\nu},
\qquad c=\frac{e^2N_c(q_u^2-q_d^2)}{16\pi^2}.
$$

The gluonic anomaly cancels between flavors. Write the matrix element $\langle\gamma_1\gamma_2|O|0\rangle=H(s)\mathcal E$, where $\mathcal E=\epsilon_{\mu\nu\rho\sigma}\epsilon_1^{*\mu}\epsilon_2^{*\nu}k_1^\rho k_2^\sigma$ and $s=(k_1+k_2)^2$. Work to leading nonzero order in $e$. Assume a regular longitudinal axial form factor at the origin in the strong theory with these positive masses. Gauge invariance then gives $\langle\gamma\gamma|\partial A^3|0\rangle=sL(s)\mathcal E$ with $sL(s)\to0$. Equivalently, a local gauge-invariant photon representation of an axial vector requires a derivative in addition to two field strengths. The matrix element of $F\widetilde F$ has magnitude $4|\mathcal E|$, so

$$
|H(0)|=4|c|=\frac{\alpha}{\pi}|N_c(q_u^2-q_d^2)|,\qquad \alpha=e^2/(4\pi).
$$

This is a soft two-real-photon matrix element of the specified density. As a check, the leading chiral pion exchange has numerator $F_\pi m_\pi^2 g_{\pi\gamma\gamma}$, denominator $m_\pi^2-s$, and $g_{\pi\gamma\gamma}=N_c(q_u^2-q_d^2)\alpha/(\pi F_\pi)$. The width convention is $\Gamma_{\gamma\gamma}=|g_{\pi\gamma\gamma}|^2m_\pi^3/(64\pi)$. PrimEx measured $7.806\pm0.052_{\rm stat}\pm0.105_{\rm syst}$ eV on shell. It verifies a physical decay. The Ward argument supplies the additional information at $s\to0$. [Adler, axial-vector vertex and soft-photon theorem](https://doi.org/10.1103/PhysRev.177.2426) · [PrimEx, neutral pion width](https://doi.org/10.1126/science.aay6641)

Normalize the scalar Källén–Lehmann measure so that a stable particle contributes $|\langle0|O|n\rangle|^2\delta(s-m_n^2)$. With two identical massless photons, $\int d\Phi_2=1/(8\pi)$, $\sum|\mathcal E|^2=s^2/2$. Thus

$$
\rho_{O,\gamma\gamma}(s)=\frac1{2\pi}\frac1{2!}\int d\Phi_2 |H(s)\mathcal E|^2_{\rm pol\,sum}
=\frac{|H(s)|^2s^2}{64\pi^2}.
$$

For $t>0$, the connected, zero-spatial-momentum Euclidean correlation function is $C_O(t)=\int_0^\infty ds\,\rho_O(s)e^{-\sqrt s t}/(2\sqrt s)$. With $E=\sqrt s$, the two-photon contribution is

$$
C_{O,\gamma\gamma}(t)\sim\frac{3|H(0)|^2}{8\pi^2t^5}.
$$

This positive cut rules out a positive spectral lower edge for this source whenever the soft form factor is nonzero. The displayed coefficient is its leading electromagnetic value. Calling it the leading tail of the entire correlator additionally requires that no other massless channel contributes at equal or lower power. For $N_c=3$ and $(q_u,q_d)=(2/3,-1/3)$, the charge factor is one. Replacing the intermediate-time pion resonance by its narrow-width exponential, the ratio of the two-photon tail to $F_\pi^2m_\pi^3e^{-m_\pi t}/2$ is approximately $8.8\times10^{-7} e^x/x^5$, $x=m_\pi t$, for $m_\pi=135$ MeV, $F_\pi=92$ MeV, $\alpha=1/137$. These two approximate terms cross at $x\simeq31$, or 45 fm. This estimate illustrates how a clean pion effective mass can coexist with a zero threshold. Finite spatial volumes discretize the soft momenta and can conceal the cut.

## Charge assignment and symmetry tests

* **Flavor-blind fourth-color photon.** For $U(1)_{B-L}$, both quark charges are $1/3$. The two-identical-photon anomaly coefficient vanishes. With degenerate quarks, exact unbroken vector isospin, and a flavor-blind photon, the vacuum and pure photon states have $I=0$. $P^3=(P_u-P_d)/2$ has $I=1$. All its pure-photon matrix elements vanish. A strictly positive lower bound on *all* states carrying this isospin would transfer to this channel. The photon still belongs to the vacuum representation of the full observable algebra. Mass splittings, other gauged interactions, and light matter carrying the isospin require separate checks.
* **Two unbroken photons.** With both electromagnetism and a canonically normalized, independent $B-L$ photon $X$, in a basis with the stated charge couplings, the mixed soft form factor has magnitude $e g_X N_c|q_ux_u-q_dx_d|/(4\pi^2)=e g_X/(4\pi^2)$ for $x_u=x_d=1/3$. Expand the anomaly in $e q_f F+g_X x_f F_X$ to get this result. Distinct particles remove the $1/2!$ in the spectral weight. With kinetic mixing one first diagonalizes the kinetic term and uses the resulting coupling matrices.
* **Massive Abelian vector.** If the only would-be massless field is instead a stable vector of mass $m_X>0$, a nonzero $F_X\widetilde F_X$ coupling gives an identical-vector cut starting at $2m_X$. At leading order the weight above threshold is $|H(s)|^2s^2(1-4m_X^2/s)^{3/2}/(64\pi^2)$. This removes this particular zero threshold. A lighter Higgs excitation, lepton, mixed channel, bound state, or an unbroken photon may set the physical edge. A small nonzero coupling to a *massless* field changes the coefficient, leaving its threshold at zero. A compact Abelian theory can also be in a confining phase. To use that route one needs a bound on its gauge-invariant excitations in the phase and limits at issue. [Fradkin and Shenker, lattice gauge–Higgs phases](https://doi.org/10.1103/PhysRevD.19.3682)
* **Baryon sector.** An exact conserved global baryon number can exclude pure photons from a baryon-number-one correlator. It gives a positive sector edge only with a positive lower bound on states carrying that charge. Gauging an unbroken $B-L$ makes a three-quark operator charged and requires Gauss-law dressing or a neutral composite. A charged state can carry arbitrarily soft photons, so a massive sector threshold need not be an isolated mass eigenvalue. An exactly decoupled spectator gives a case with an exact answer. For independent Hamiltonians and unique vacua the full gap is $\min(\Delta_{\rm had},\Delta_{\rm sp})$, and a hadron-only operator probes the hadron factor even if $\Delta_{\rm sp}=0$. At finite coupling lower bounds for the coupled theory require new dynamics. [Buchholz, Gauss' law and charged masses](https://doi.org/10.1016/0370-2693%2886%2991110-X)

## Which SU(4) breaking?

Write $D=\mathrm{diag}(1,1,1,-3)$, $T^{15}=D/(2\sqrt6)$, $B-L=D/3$ and $\operatorname{tr}T^AT^B=\delta^{AB}/2$. An adjoint Higgs background proportional to $D$ has stabilizer $S(U(3)\times U(1))$. The fundamental branches as $3_{1/3}+1_{-1}$, the adjoint as $8_0+1_0+3_{4/3}+\bar3_{-4/3}$, in $B-L$ units. The off-diagonal charge is the difference of the quark and lepton eigenvalues. On integer $D$ charges the common center gives $D\equiv\mathrm{triality}\pmod3$. A Coulomb phase of the surviving diagonal field has a massless photon. An unbroken SU(4) color singlet formed with a single epsilon tensor uses four fundamentals. Its $qqq\ell$ term shares the full invariant; an undressed $qqq$ alone transforms in $\wedge^3 4=\bar4$ for its antisymmetric color indices. [Pati and Salam, lepton number as the fourth color](https://doi.org/10.1103/PhysRevD.10.275)

In the left-right model take $G=SU(4)_C\times SU(2)_L\times SU(2)_R$, with left and right fermions in $(4,2,1)$ and $(4,1,2)$ respectively. A $(4,1,2)$ scalar with neutral component $\langle H^{4,+}\rangle=v/\sqrt2$ has $T^3_R=+1/2$, $B-L=-1$. It preserves $Y=T^3_R+(B-L)/2$. Subsequently, a neutral bidoublet background then preserves $Q=T^3_L+Y$. Acting on the fundamental gives the ordinary $(u,d,\nu,e)$ charges $(2/3,-1/3,0,-1)$. A broken $i4$ vector has $Q=2/3$. The factor $g_4/\sqrt2$ at its quark–lepton vertex follows by combining the two real normalized off-diagonal generators into a complex vector. The scalar kinetic term gives $M_X=g_4 v/2$. Above electroweak breaking, the heavy diagonal and charged right-vector masses are $M_{Z'}=v\sqrt{g_R^2+3g_4^2/2}/2$ and $M_{W_R}=g_Rv/2$. The neutral massless direction satisfies $g_Y^{-2}=g_R^{-2}+2/(3g_4^2)$. The later electromagnetic photon reproduces the first section at low energy. [Molinaro, Sannino and Wang, Eqs. 7–10, with their hypercharge twice ours](https://arxiv.org/pdf/1807.03669#page=3) · [Fileviez Pérez et al., Eqs. 4–9 in the reduced right-Abelian model](https://arxiv.org/pdf/2308.07367#page=2)

## A finite-scale matching experiment without a photon

To isolate lepton exchange, gauge only the vectorlike $SU(4)_C$, with Dirac quartets $\Psi_u=(u^i,\nu)$, $\Psi_d=(d^i,\ell)$ and a complex fundamental $H$. Take a weak Higgs regime with $H=v e_4/\sqrt2$ in a fixed gauge. A fixed fundamental vector has stabilizer SU(3), so seven vectors acquire Higgs masses. The six off-diagonal vectors have the mass $M_X$ above and the diagonal one has mass $g_4v\sqrt{3/8}$. Gauge-invariant mass terms, for example $\bar\Psi_f\Psi_f$ and $\bar\Psi_f HH^\dagger\Psi_f/\Lambda$ in a cutoff theory, permit independent quark and lepton masses. Choose positive physical masses consistent with the hierarchy below, a heavy radial mode, and no other mediators coupling quark and lepton pseudoscalar sources at tree level.

Here are two local **SU(4)-invariant** operators whose leading Higgs expansions actually give the desired hadronic operators. Put $K=(H^\dagger H)\mathbf1-HH^\dagger$. Then

$$
\frac{2}{v^2}\bar\Psi K i\gamma_5\frac{\tau^3}{2}\Psi
\ \longrightarrow\ P^3,\qquad
\frac{\sqrt2}{v}\epsilon_{ABCD}\Psi_1^A\Psi_2^B\Psi_3^C H^D
\ \longrightarrow\ \epsilon_{ijk}q_1^iq_2^jq_3^k .
$$

The labels on the second expression include the usual spin and flavor contractions for a chosen baryon. The lepton itself is interpolated by $\sqrt2 H^\dagger\Psi_d/v$. These expansions use the semiclassical Higgs matching. Higher operators and radiative normalization enter beyond leading order.

At $s\ll M_X^2$, exchange of the complex $i4$ vector gives, for the $d,\ell$ terms,

$$
\mathcal L_{\rm eff}\supset-C_X(\bar d_i\gamma_\mu\ell)(\bar\ell\gamma^\mu d_i),
\qquad C_X=\frac{g_4^2}{2M_X^2}=\frac{2}{v^2}.
$$

The two cross-chirality terms, after a Fierz rearrangement, give $+C_X[(\bar dd)(\bar\ell\ell)+P_d P_\ell]$ with $P_\ell=\bar\ell i\gamma_5\ell$. The equal-chirality terms give vector and axial currents. The diagonal massive vector couples vectorially and has zero vacuum-to-pion matrix element at this order. The $P_dP_\ell$ coefficient runs between $M_X$ and the hadronic scale. Write it as $C_P(\mu)$ in the same scheme as $P_d(\mu)$. This mechanism has been used explicitly for a neutral pion decaying to a Dirac neutrino pair in a vectorlike fourth-color model. [Kuznetsov and Mikheev, four-fermion operators and neutral pion amplitude, Eq. 15](https://arxiv.org/pdf/hep-ph/9406347)

Take degenerate quark masses in the zeroth-order strong dynamics and define $G_\pi=\langle0|P^3|\pi^0\rangle$. Then $\langle0|P_d|\pi^0\rangle=-G_\pi$, and $G_\pi=F_\pi m_\pi^2/(2m_q)$ by the pure-QCD Ward identity. Thus the induced pion–lepton pseudoscalar coupling has magnitude $|C_P G_\pi|$ to leading order, with axial corrections proportional to $C_X F_\pi m_\ell$. Assume $2m_\ell\ll m_\pi\ll4\pi F_\pi$, sufficiently small $1/v^2$ for this expansion, and no additional fine-tuned cancellation. For the matched $P^3$ source the reduced $\ell\bar\ell$ form factor, defined by factoring out $\bar u i\gamma_5v$, has a leading chiral term of magnitude

$$
|h(s)|\simeq\frac{|C_P(\mu)|G_\pi(\mu)^2}{m_\pi^2-s}\qquad (s\ \text{near }4m_\ell^2).
$$

The inverse pion mass squared reflects the strong pseudoscalar susceptibility at low momentum. Local matching terms regular in the quark mass and higher chiral orders do not supply this leading singularity. Both pseudoscalar insertions run. The full matrix element carries the renormalization of the chosen external source.

The spin sum gives $2s|h(s)|^2$, hence the positive contribution

$$
\rho_{P^3,\ell\bar\ell}(s)=\frac{|h(s)|^2s}{8\pi^2}
\sqrt{1-\frac{4m_\ell^2}{s}}\,\mathbf1_{s>4m_\ell^2}
$$

at leading order with a stable lepton species and short-range final-state interactions. Its large-time contribution is proportional to $t^{-3/2}e^{-2m_\ell t}$ for $m_\ell>0$ and a nonzero threshold form factor. For example, take $v=10^7$ GeV, $m_\ell=1$ MeV and $m_\nu>m_\pi$. Fix the strong scale and quark mass by matching the low theory to $F_\pi=92$ MeV and $m_\pi=135$ MeV, with $g_4=g_3$ at the tree-level color matching scale. Then $M_X=(5\times10^6\,\mathrm{GeV})g_4$, $C_X=2\times10^{-14}\,\mathrm{GeV}^{-2}$, and this cut begins at **2 MeV**. Its weight is suppressed by $v^{-4}$, while its threshold stays at $2m_\ell$ for every finite $v$ with nonzero coupling. These are illustrative effective-theory inputs. They give a countertest to identifying the matched neutral spectral edge with the pion mass after extended-color breaking. Establishing a common positive lower bound on the full gauge-invariant spectrum would additionally require control of every lighter channel, including glue, leptons and symmetry-breaking excitations.
