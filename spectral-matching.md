# Which hadrons exhaust the low-energy spectrum?

*A finite-volume test and a solvable strong-electric-coupling example*

A pion correlator measures the energy of states created by a pion field. A lower bound on the gap of the whole theory also requires information about the states that this field misses. We give a quantitative test combining three Euclidean correlation matrices with an independent estimate of the missing spectral weight. We then prove the estimate in a Hamiltonian lattice gauge model with mobile color triplets. In that model the low band contains a flavor-singlet meson, baryons and pairs of mesons. All can be counted, and the leading hopping correction to the global gap can be bounded on both sides uniformly in the size of the box.

Throughout, energies and Euclidean times use $\hbar=c=1$. The physical spatial box has side $L$, and a lattice realization has spacing $a$. The letters $L$ and $a$ always refer to different scales.

## 1. The input from the constructive release

The November massive-QCD target puts continuum correlations, calibrated axial mass readings, stress identities and real-time reconstruction in one construction. Its field-content condition includes nonzero baryon labels. The six fitted quark masses are positive and distinct. Neither a baryon label nor a positive axial mass reading supplies the rest energy of a particle. In particular, exact two-flavor isospin below requires a separate degenerate-mass specialization. The release's assessment explicitly leaves particle masses and the gap open. [Formal statement](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Statement.lean#L39) · [Field content](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Massive/Target/Physics.lean#L215) · [Group assessment](https://github.com/yang-mills-group/QCD/blob/9b2971888b9d525431bdb398ae2cb3ac33bf28e5/docs/results-summary.md)

The starting manuscript *Vacuum-Immune Spectral Gap Criteria and Two-Slab Wilson Gluing*, §§2 and 4, gives two pertinent results. For a positive contraction $T=e^{-\ell H}$, positivity of $(I-T)(qI-T)$ on a dense span is equivalent to $T\le qI$ on $(\ker H)^\perp$. A negative finite trial form can therefore falsify a proposed gap. An exact spectral intertwiner from a gapped hadronic theory gives a lower bound if its range exhausts the QCD spectral subspace below a threshold. The problem addressed here is how to quantify both the intertwining error and the exhaustion test. A positive finite trial form alone gives neither estimate. For comparison, generalized eigenvalue methods extract energies from a correlation matrix with errors governed by overlaps and omitted levels. [Blossier et al.](https://arxiv.org/abs/0902.1265)

## 2. A certificate in the physical Hilbert space

Let $H\ge0$ be self-adjoint in a finite-box gauge-invariant Hilbert space. Write $P_0=1_{\{0\}}(H)$, $\mathcal K=(1-P_0)\mathcal H$, $S_*=1_{(0,E_*)}(H)$, and $q_*=e^{-\ell E_*}$. The vacuum may have arbitrary multiplicity. Choose trial vectors in $\mathcal K$, discard exact null combinations and orthonormalize to obtain an isometry $W:\mathbb C^d\to\mathcal K$. The trial projection is $P=WW^*$. A **lower frame bound** on the low band is a number $\alpha>0$ such that
$$
\|W^*u\|^2\ge\alpha\|u\|^2\qquad (u\in S_*\mathcal H).
\tag{1}
$$
This is an angle estimate between two subspaces. In a finite box it forces $\operatorname{rank} S_*\le d$, including all degeneracies. Projection onto the entire vacuum sector matters. One may form vectors $(1-P_0)O\Omega_j$ from different vacua, or $(1-e^{-sH})O\Omega_j$ using positive physical time $s$. The latter choice can suppress very soft excitations and the frame estimate must be checked for those actual vectors.

**Proposition 1.** Suppose $T_h$ is self-adjoint on trial coefficients, $T_h\le q_h I$, and $\|TW-WT_h\|\le r$. Under (1),
$$
\|T|_{\mathcal K}\|\le\min\{1,\max(q_*,q_h+r/\sqrt\alpha)\}.
\tag{2}
$$
When the right-hand side is below one, its negative logarithm divided by $\ell$ bounds the physical gap from below.

*Proof.* For any $b>\max(q_*,q_h)$ let $J$ include the range of $1_{[b,1]}(T|_{\mathcal K})$ into $\mathcal K$, and write $D=J^*TJ$. This range lies below $E_*$ in energy, including the case of continuous spectrum approaching zero energy. With $X=W^*J$ and $R=TW-WT_h$ one has $XD-T_hX=R^*J$. Integrating $e^{sT_h}R^*Je^{-sD}$ from zero to infinity gives $X$ and proves $\|X\|\le r/(b-q_h)$. If $J$ has nonzero domain, (1) gives $\|X\|\ge\sqrt\alpha$. Thus the projection vanishes for every $b>\max(q_*,q_h+r/\sqrt\alpha)$, proving (2).

The compression choice $T_h=W^*TW$ gives finite data for both $q_h$ and $r$. For unnormalized trial columns $V$, write $C_j=V^*T^jV$, $G=C_0>0$, $W=VG^{-1/2}$ and $M=G^{-1/2}C_1G^{-1/2}$. Then
$$
q_h=\lambda_{\max}(M),\qquad
r^2=\lambda_{\max}(G^{-1/2}C_2G^{-1/2}-M^2).
\tag{3}
$$
Indeed, the second matrix is $W^*T(1-P)TW$. A bound on the smallest retained eigenvalue of $G$ is required when the inputs have numerical errors. Formula (3) uses mixed correlators as well as diagonal ones.

**Proposition 2.** Suppose the physical heat trace $Z(s)=\operatorname{Tr}_{\mathcal H} e^{-sH}$ exists, $s>0$. With $C(s)=V^*e^{-sH}V$ set
$$
D(s)= Z(s)-\dim\ker H-\operatorname{tr}(G^{-1}C(s)).
$$
Then $D(s)\ge0$, and whenever $e^{sE_*}D(s)<1$, (1) holds with
$$
\alpha=1-e^{sE_*}D(s).
\tag{4}
$$
In particular, certified upper bounds on $Z(s)$ and lower bounds on the two subtracted terms suffice.

*Proof.* On $\mathcal K$ take $Q=I-P$. Spectral calculus gives $Q S_*Q\le e^{sE_*}Qe^{-sH}Q$. The trace of the right-hand side is $e^{sE_*}D(s)$ on $\mathcal K$. Hence $\|QS_*\|^2=\|QS_*Q\|\le e^{sE_*}D(s)$. For $u\in S_*\mathcal H$ use $\|W^*u\|^2=\|u\|^2-\|Qu\|^2$.

Thus a Gauss-projected thermal partition function, with the same boundary conditions, vacuum energy normalization and all baryon sectors as the correlators, is a genuinely independent observable that can close the estimate. A normalized vacuum expectation alone does not determine it. Trace class implies finite vacuum multiplicity in Proposition 2. Proposition 1 continues to apply to infinite vacuum multiplicity whenever (1) is established by other means.

A Hamiltonian version often gives better estimates in an electric basis. On $\mathcal K=P\mathcal K\oplus Q\mathcal K$, let $A=PHP|_P\ge d I$, $C=QHQ|_Q\ge b I$, and assume $B=QHP$ is bounded with $\|B\|\le r_H$. Here $P$ has columns in the domain of $H$, so the diagonal compression on $Q$ is self-adjoint on its induced domain. Comparing the quadratic form on $p+v$ to $d\|p\|^2+b\|v\|^2-2r_H\|p\|\|v\|$ yields
$$
\Delta\ge \tfrac12\{d+b-\sqrt{(b-d)^2+4r_H^2}\}.
\tag{5}
$$
If $b>E_*$, one also has $\|Q S_*\|\le r_H/(b-E_*)$. Indeed, for the inclusion $J$ of the low subspace and $D=J^*HJ\le E_*I$, $C QJ-QJ D=-BPJ$. Integration of $-e^{-sC}BPJ e^{sD}$ gives $QJ$. Any strict bound below one supplies (1). Both arguments allow reduction to invariant sectors with their own constants. An appended orthogonal state of energy $\epsilon<\min(d,E_*)$ leaves all matrices (3) unchanged, adds $e^{-s\epsilon}$ to $D(s)$ and lowers $b$ to at most $\epsilon$. This example identifies exactly which measurement must change when a hidden state is added.

## 3. Which trial operators are being tested?

Consider the QCD field Hilbert space with electromagnetic interactions switched off and Gauss's law imposed, including the gauge-invariant charged-baryon sectors. Spatial smearings and time supports are chosen so that the associated OS vectors exist. In a lattice box one may use the following unprojected sources and then remove the vacuum as in §2.

* The isovector pseudoscalars are $P^a(f)=\sum_x f(x)\bar q(x)\gamma_5\tau^a q(x)$ for a degenerate doublet $q=(u,d)$. Momentum smearings must include the total momenta in the proposed window. For nondegenerate masses one can instead use the individual flavor matrix units $\bar q_i\gamma_5 q_j$ and the appropriate exact charge sectors.
* Products $P^a(f)P^b(g)$ include an isospin singlet $\sum_aP^a(f)P^a(g)$, symmetric traceless $I=2$ combinations, and antisymmetric flavor combinations with suitable spatial wavefunctions. Independent relative momenta are needed. Vacuum subtraction of each factor individually still leaves a vacuum component in their product.
* Three-quark sources include $N_\alpha(f)=\sum_x f(x)\epsilon_{abc}(u_a^T C\gamma_5d_b)u_{c\alpha}$, its partners and antibaryons. Distinct spatial endpoints require parallel transport to a common point. Products with mesons or baryons enter when their physical energy can fall below $E_*$. A Hilbert space built only from baryon-number-zero observables on a neutral vacuum would leave charged baryons out of the question by construction.
* Flavor-singlet bilinears and pure gauge sources such as smeared real plaquette traces test additional neutral states. Their disconnected contractions contribute to the singlet correlator. Flavor quantum numbers alone cannot order these states relative to a pion. If a sector lacks trial probes, its full transfer norm or complementary Hamiltonian lower bound must be estimated independently.

For a continuum QCD application these are candidate physical operators. Matching conventional operators to the constructed fields, certifying their correlators and establishing (1) are distinct steps. A pion energy seen in one of these sources bounds the global gap from above. Equality requires the complementary lower bound.

## 4. A nonzero-hopping gauge model with complete low-energy counting

Fix a periodic cubic spatial lattice with an even number of at least four sites on each side, $V=(L/a)^3$ sites and degree $z=6$. Each unoriented link carries $L^2(SU(3))$ with normalized Haar measure. Each site has fermionic creation modes $q^\dagger_{cf}$ in the fundamental color representation and $\bar q^\dagger_{cf}$ in the conjugate representation, with two flavors of each and a single spin component. Take the invariant space for independent gauge transformations at every site. Let $N$ count quarks plus antiquarks. Set
$$
H=mN+\kappa\sum_e(-\Delta_e)+K,\qquad
K=-t\sum_{\langle xy\rangle,f}\big(q^\dagger_{xf} U_{xy} q_{yf}
+\bar q^\dagger_{xf}\overline{U}_{xy}\bar q_{yf}+\text{h.c.}\big).
\tag{6}
$$
The transporter convention is $U_{xy}\mapsto g_x U_{xy}g_y^{-1}$ and $q$ as a column of annihilators transforms by $g$. Equivalently a one-particle wavefunction is transported unitarily along an edge in the fundamental or conjugate representation. Either conjugate convention for creation-mode indices gives the same singlet operators below. Define $F=4\kappa/3$, the least nonzero one-link electric energy, and $h=z|t|$. At each link configuration the one-particle hopping operator has norm at most $h$ by the degree bound and unitarity. Second quantization gives $\|K|_{N=n}\|\le nh$ uniformly in $V$. Particle number is exactly conserved. The electric term is the canonical color-flux kinetic energy. The model omits magnetic plaquettes, relativistic spin and pair creation. Its flavor triplet serves as a meson test channel. A QCD pseudoscalar pion has additional quantum numbers and dynamics. [Kogut and Susskind](https://doi.org/10.1103/PhysRevD.11.395)

**Theorem 3.** Suppose $m>0$, $F\ge7m$, $h\le m/20$, and take $E_*=9m/2$. In every such box the entire physical band $0<E<E_*$ has dimension $8V^2+14V$. An orthonormalized basis of the following zero-electric-flux states has lower frame bound $483/484$ on the interacting band.

| Occupation | Local color-singlet content | Dimension |
|---|---|---:|
| $n=2$ | one meson, including the flavor singlet | $4V$ |
| $n=3$ | one baryon or antibaryon | $8V$ |
| $n=4$ | two mesons on the same site | $10V$ |
| $n=4$ | one meson at each of two distinct sites | $16\binom V2$ |

*Proof of the counting.* Zero electric energy forces the link wavefunction to be constant. Gauss's law then imposes an independent color singlet at each site. A constant central gauge transformation excludes the single-particle sector at all fluxes. At occupation two the local singlets are $M^\dagger_{fg}=\sum_c q^\dagger_{cf}\bar q^\dagger_{cg}$, giving a diagonal-flavor $1\oplus3$. At occupation three the color epsilon tensor requires a symmetric three-flavor-index wavefunction by the fermion anticommutation relations. Its dimension for a two-flavor doublet is four for a baryon and four for an antibaryon. At occupation four center triality permits only two quarks and two antiquarks. The two-quark color-flavor space decomposes as
$$
\wedge^2(\mathbf3\otimes\mathbf2)
=(\mathbf6\otimes\mathbf1)\oplus(\overline{\mathbf3}\otimes\mathbf3).
$$
Pairing with its conjugate gives $1+3^2=10$ color singlets, including two independent diagonal-isospin singlets. The two color index contractions are products of meson contractions, so products of the four $M^\dagger_{fg}$ span this space. Occupation $2+2$ at distinct sites gives sixteen states per unordered pair. There are no other zero-flux possibilities through $n=4$. At $t=0$ the displayed orthogonal occupation spaces are exact eigenspaces of energy $nm$. The gap is then $2m$.

*Proof at nonzero hopping.* The constant-link empty state is the unique vacuum. In the $n=0$ sector its orthogonal complement costs at least $F$ by the link Casimir spectrum. For $n>0$ the lower bound $n(m-h)>0$ holds. Every $n\ge5$ state has energy at least $19m/4>E_*$. Restrict henceforth to $n=2,3,4$ and let $P$ project onto the displayed zero-flux subspace there. The link Haar integral of a single transporter vanishes, so $PKP=0$. Consequently $PHP=mN|_P\le4mI$ and $\|QHP\|\le4h$. Electric energy on $Q$ costs at least $F$, so
$$
QHQ|_Q\ge[F+2(m-h)]I\ge 8.9mI.
$$
The low-subspace estimate after (5) now gives $\|Q S_*\|\le (m/5)/(4.4m)=1/22$. Equation (1) follows. The low projection is injective on the trial space as well. If a nonzero trial vector had zero low projection, its energy expectation would be at least $E_*$, contrary to $PHP\le4mI$. The two injections give equal dimensions. The independent sector estimates above account for every state in the full Hilbert space.

The rank grows quadratically with volume because relative positions of two mesons are independent. At $t=0$ one may remove all two-meson sources and still determine the exact gap using (5) with an appropriate complementary threshold. That smaller list fails the exhaustion claim at $9m/2$. Removing the flavor singlet at $n=2$ leaves an orthogonal state at the very first positive energy. The same defect persists for the triplet-only source at nonzero hopping since flavor symmetry and particle number are exact. Charged baryons never appear in correlators made solely from the neutral meson sources.

## 5. The global gap moves at second order

The norm estimate $\|K|_{N=2}\|\le2h$ loses information about which intermediate states can actually be reached. This information fixes the leading shift of the gap. In the parameter range of Theorem 3 the global gap is in $N=2$ since a zero-flux meson has energy expectation $2m$ and all $n\ge3$ states cost at least $3(m-h)>2m$.

**Theorem 4.** Write $u=4zt^2$ and $f(d,u)=(\sqrt{d^2+4u}-d)/2$. The full physical gap satisfies
$$
2m-f(F-2h,u)\ \le\ \Delta\ \le\ 2m-f(F,u).
\tag{7}
$$
In particular $\Delta<2m$ whenever $t\ne0$, and for fixed $z$ as $|t|/F\to0$,
$$
\Delta=2m-\frac{4zt^2}{F}+O_z(|t|^3/F^2)
$$
uniformly in $V$ in the stated massive regime.

*Proof.* Work first at fixed quark and antiquark flavors. Let $|x\rangle=M^\dagger_{fg}(x)|0\rangle/\sqrt 3$. Hopping from $x$ along an edge $xy$ creates either a quark at $x$ and antiquark at $y$, or the reverse. Each resulting vector is a normalized open one-link string with electric energy $F$ above $2m$. In one-particle indices its color wavefunction is $U_{xy}/\sqrt3$ for quark at $x$ and antiquark at $y$, because $\mathrm{tr}(U_{xy}^*U_{xy})/3=1$. The same oriented string results when the antiquark hops from the pair at $x$ or the quark hops from the pair at $y$. Both have coefficient $-t$ using ordered quark-then-antiquark states. Different oriented endpoints are orthogonal. Therefore for amplitudes $v_x$,
$$
\left\|K\sum_x v_x|x\rangle\right\|^2
=2t^2\sum_{\{x,y\}}|v_x+v_y|^2.
\tag{8}
$$
It follows that $B^*B=2t^2(zI+\mathrm{Adj})$ on the meson positions, tensored with identity in the four-dimensional flavor space. Its largest eigenvalue is $u$, attained by the constant vector. In (5) use $d=2m$, $b=2m+F-2h$ and $r_H=\sqrt u$. This proves the lower bound.

For the upper bound take the normalized constant meson $v$ and its normalized image $w=Kv/\sqrt u$ for $t\ne0$. All terms of $w$ have energy $2m+F$ before hopping. The parity of the number of particles on one sublattice is even in $v$, odd in $w$, and changes at each hop. Hence $\langle w,Kw\rangle=0$. The compressed Hamiltonian on $v,w$ has diagonal entries $2m,2m+F$ and off-diagonal entry $\sqrt u$. Its lower eigenvalue gives the upper bound in (7). The identity $f(d,u)=2u/(d+\sqrt{d^2+4u})$ gives the expansion. All quantities used in the bounds depend on $z$, $m$, $F$ and $t$ only.

As a sign and normalization check, a staggered meson with $v_y=-v_x$ on each edge has $Kv=0$ by (8), and remains an exact eigenstate at $2m$. A flavor-singlet constant meson and its three triplet partners share the same two-body operator. The model therefore has a missing singlet of precisely the same energy as the triplet whenever only the triplet is probed.

**Corollary 5 (meson dispersion across the box).** Fix a quark flavor, an antiquark flavor, and any allowed total momentum $k$. There is precisely one level $E(k)$, counting multiplicity in this sector, below $2m+F-2h$. Set $u_k=2t^2(z+2\sum_{j=1}^3\cos(ak_j))$. Then
$$
2m-f(F-4h^2/F,u_k)\ \le\ E(k)\ \le\ 2m-f(F,u_k).
\tag{9}
$$
In particular $E(k)=2m-u_k/F+O_z(t^4/F^3)$ uniformly in momentum and box size. The same two bounds with $u_k=u$ bracket the global gap, with the same fourth-order accuracy.

*Proof.* The zero-flux trial space at these flavors and momentum has dimension one. Its energy expectation is $2m$ and the orthogonal complement costs at least $2m+F-2h$. The min–max principle proves the count. At finite volume the resolvent is compact because the link manifold is compact, the matter space is finite-dimensional and the hopping perturbation is bounded. The upper argument of Theorem 4 applies to a normalized momentum eigenvector, replacing $u$ by $u_k$ in (8). When $u_k=0$ the trial state is exact.

For the lower bound let $x=2m-E(k)\ge0$. Sublattice occupation parity commutes with translations in the $N=2$ sector, since translation exchanging the two sublattices takes $N_A$ to $2-N_A$. Thus the complement at fixed momentum splits into odd and even parts. The former contains $B|k\rangle$ and the latter is orthogonal to the trial space. On both parts the unmixed energy minus $E(k)$ is at least $F+x$. Hopping connects opposite parity with norm at most $2h$. Eliminating the even complement lowers the denominator on the odd complement by at most $4h^2/(F+x)$. Eliminating the odd complement in turn gives
$$
x\le \frac{u_k}{F+x-4h^2/(F+x)}
\le \frac{u_k}{F-4h^2/F+x}.
$$
The positive solution of the last quadratic inequality yields (9). The largest $u_k$ is $u$ and occurs at $k=0$. Minimizing the bounds therefore gives the global brackets without a premise on the exact minimizing momentum. Since $u_k=O_z(t^2)$ and $4h^2/F=O_z(t^2/F)$, expansion of $f$ proves the uniform error. For $m=1$, $F=7$, $z=6$ and $t=1/120$ one obtains $1.9997618642<\Delta<1.9997619130$. A $4^3$ box already has 33,664 excited states below $9m/2$.

## 6. Physical limits and the remaining estimate

The frame and energy bounds in Theorems 3 and 4 are uniform under enlarging the box at fixed lattice spacing, electric coefficient, mass and hopping. They use independent conservation of quark and antiquark occupation and a link Casimir penalty. A relativistic Wilson–Dirac sea, mixing with glue, and the plaquette interaction change those estimates. A direct operator-norm bound on a sum of magnetic plaquettes generally grows with the box. Applying (1)–(5) to ordinary QCD therefore requires new estimates on those actual dynamics.

For a continuum claim, take the ultraviolet limit at fixed physical $L$, masses, $\ell$, $s$ and $E_*$ along the specified trajectory, with constants giving a positive physical lower bound. Then control $L\to\infty$ in the chosen reconstruction. One sufficient passage uses convergence of the defining OS moments on a common dense generating family. A uniform regulated gap implies positivity of $(I-T)(qI-T)$ on every regulated vector. Passing its three moments to the limit preserves positivity on the dense span and therefore gives the same bound on the limiting excited subspace. This route permits a change in vacuum multiplicity. It avoids any presumption that a fixed finite set exhausts a continuum multiparticle band.

A chiral limit is separate. If the pion-channel spectral support reaches arbitrarily small positive energies in the infinite-volume chiral theory, a strictly positive global mass gap there is impossible. The constants above have been proved only for $m>0$ in the specified gauge Hamiltonian. For the six-flavor massive release the unsupplied quantity is a common, physically normalized positive lower bound in (1), or an equivalent coercivity estimate on the complement, together with a sufficiently small matching residual. Short-distance current identities alone give no control of this missing spectral weight.
