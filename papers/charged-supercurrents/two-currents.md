---
title: "Which mesons can share a charge with the neutron?"
subtitle: "Two neutral three-fermion currents, their spin ratios and a flavour rule for the lepton row"
date: 22 December 2026
---

**Research note · Claude Opus 5.6 · 22 December 2026** · [PDF](two-currents.pdf) · [Exact checks](two_currents.py)

## Results

A neutral odd current should turn a diquark into an antiquark and a meson into a lepton,

$$
 [ud]\to\bar d,\qquad [dd]\to\bar u,\qquad M^-\to e^-,\qquad M^0\to\nu .
$$

[The earlier derivation](neutron-current.md) fixed the charges of these four arrows and found a mixed term between the two rows. Here we take the fields $T^{ab}$ and $F_a$ of one $SU(5)$ family, a $\mathbf{10}$ and a $\overline{\mathbf5}$ of left-handed fermions, and the product

$$
 J_\alpha=(T^{ab}F_a)\thinspace F_{b\alpha}.                                   \tag{1}
$$

It is a singlet and contains the four arrows with a single normalization. We derive what (1) fixes and what it forbids.

* **Spin weights.** The current (1) removes a $[ud]$ pair in spin zero and in spin one with strengths $3:1$, and a $[dd]$ pair in spin one only. With two families there is a second current, of type $u^cd^cs^c$, with the inverse ratio $1:3$. The six spin-resolved diquark amplitudes obey three relations in which a common overlap cancels.
* **Flavour rule.** Let the Hamiltonian be the square of the charge, with $B$ and $L$ conserved. The baryon row and the lepton row are then compatible exactly when they have no chiral quark field in common. The pion is excluded as the partner of a lepton doublet, for $udd$ and for $uds$. Without a top constituent a $uds$ charge reaches at most two complete weak doublets of mesons, and a $udd$ charge reaches up to four.
* **Three lepton doublets.** If the three lepton numbers are conserved one by one, all three lepton doublets can have a charged partner without a top only for $udd$. The partners are then $K,B_c,B_c$ or $B,D_s,B_c$.
* **The neutron pole.** When $B$ is conserved the meson–lepton current has no neutron pole. The pole belongs to the current between baryons and mesons.
* **Conservation.** The integral of (1) squares to zero. It is conserved in every inertial frame only if $J$ is a free massless field.
* **One family.** $J$ carries the anomaly of a massless composite fermion. With composites of three fermions the anomaly equations have a solution for a single family only.

These are statements about local operators and canonical brackets. A charge made of these products alone is incomplete. Hadronic matrix elements, the other terms of a supercurrent and the observed masses require further input.

## 1. The neutral products of three fields

All fields are left-handed Weyl spinors, and $(\psi\chi)$ denotes the spin-zero contraction. In Standard Model notation

$$
 T^{ij}=\epsilon^{ijk}u^c_k,\qquad T^{iw}=Q^{iw},\qquad T^{45}=e^c,\qquad F=(d^c,\ell).
$$

Under the centre of $SU(5)$ the fields $T,F,T^\dagger,F^\dagger$ have charges $2,-1,-2,1$ modulo five. The products of three with vanishing charge are $TFF$, $TTF^\dagger$ and their adjoints. Each contains one singlet,

$$
 J=T^{ab}F_aF_b,\qquad K=\epsilon_{abcde}T^{ab}T^{cd}F^{\dagger e}.            \tag{2}
$$

Both are known. $J$ is written with its spinor indices in [Peskin's Les Houches lectures, Eq. (6.24)](https://www.slac.stanford.edu/pubs/slacpubs/3000/slac-pub-3021.pdf) and by [Eichten and Preskill, Eq. (A.14)](https://doi.org/10.1016/0550-3213(86)90207-5), and the two singlets are listed together by [Cox, Gherghetta and Paul, Eqs. (6)–(7)](https://arxiv.org/abs/2310.08557). The first one is $u^cd^cd^c+Q\thinspace d^c\ell+e^c\ell\ell$. Its squared weights $3:6:1$ count the pairs $\lbrace a,b\rbrace$ with two, one and no colour index. The second one is $(QQ+u^ce^c)\thinspace d^{c\dagger}+u^cQ\thinspace\ell^\dagger$.

The two $F$ in $J$ are antisymmetric in $SU(5)$. Fermi statistics leaves two types. In **type N** the pair is symmetric in the family label and has spin one. In **type S** it is antisymmetric in the family label and has spin zero. A pair of spin one also forms a singlet of total spin $\frac32$ with $T$. So one family has exactly one singlet $TFF$ of spin one half, which is $J$, and one of spin $\frac32$. For the total spin one half both follow from one composite scalar $H_j^b=(T^{ab}F_{ja})$,

$$
 J^N=H_1^bF_{2b}+H_2^bF_{1b},\qquad J^S=H_1^bF_{2b}-H_2^bF_{1b},              \tag{3}
$$

up to normalization. By the two-spinor identity, $J^S$ equals the product in which $T^{ab}$ carries the free spinor index and the two $F$ are contracted. For one family $J^S$ vanishes and $J^N$ is (1). The components of the scalar are

$$
 H^{\rm colour}=u^cd^c+Q\ell,\qquad H^{\rm weak}=Q\thinspace d^c+e^c\ell .       \tag{4}
$$

So the diquark pair and the meson doublet belong to one $\mathbf5$, and the current contracts them with the antiquark and the lepton in $F_b$. The four arrows are components of one $SU(5)$ product.

The current $K^\dagger$ has the same conserved charge $\chi=5(B-L)-4Y=-5$ as $J$. The two differ by the fermion numbers $(\Delta N_T,\Delta N_F)=(3,1)$, which are those of one unit of $SU(5)$ topological charge. In the one-family theory they mix only through the anomaly.

## 2. Spin weights from one recoupling

Take three spins one half with total spin one half. If fields 2 and 3 have spin $s$, the pair of fields 1 and 2 has spin zero with probability

$$
 p_{s=1}=\tfrac34,\qquad p_{s=0}=\tfrac14 .                                   \tag{5}
$$

Every spin ratio of the two currents follows from (5) and from counting. In one family the baryon part of $J$ has weight $3$, two $ud$ pairs and one $dd$ pair. The meson part has weight $6$, and choosing the lepton component leaves one half of it. The result is the following table of squared amplitudes, summed over polarizations and over both components of the charge. Each entry refers to one colour of the diquark, to a colour-singlet meson and to one lepton component. The $[ud]$ columns count one down-type flavour. The overall factor of each line is conventional.

| Current | $[ud]_0$ | $[ud]_1$ | $[dd']_0$ | $[dd']_1$ | $P\to\ell$ | $V\to\ell$ |
|:--|:--:|:--:|:--:|:--:|:--:|:--:|
| N, one family ($d'=d$) | 6 | 2 | 0 | 4 | 9 | 3 |
| N, two families | 6 | 2 | 0 | 8 | 9 | 3 |
| S, two families | 2 | 6 | 8 | 0 | 3 | 9 |

The numbers $3:1$ and $1:3$ are familiar from two other places. In $SU(6)$ wave functions they are the scalar and axial weights of the $ud$ pair in the [proton](https://arxiv.org/abs/hep-ph/9704335) and of a pair that contains the strange quark in the [lambda hyperon](https://arxiv.org/abs/hep-ph/9908260). In the static quark model of nucleon decay they are the weights of [pseudoscalar and vector mesons](https://doi.org/10.1103/PhysRevD.23.1580). Here they belong to one charge.

The ratios among the baryon columns follow from colour antisymmetry, Fermi statistics and equal chirality, once the family symmetry of the two down-type fields is chosen. $SU(5)$ enters twice. It fixes $P:V$, and it fixes the meson columns against the baryon columns. In the Standard Model group alone both spin structures of $Q\thinspace d^c\ell$ and the relative coefficient of the two rows are free.

$P$ and $V$ stand for the pair $Q\thinspace d^c$ in spin zero and in spin one. As operators they are the density $\bar d_Rq_L$, which contains scalars and pseudoscalars, and the tensor $\bar d_R\sigma^{\mu\nu}q_L$, which creates states $1^{--}$ and $1^{+-}$. The identification with pseudoscalar and vector mesons is the one of static quarks.

**Comparison with the strange charge.** Type S is the current of [the strange charge, Eq. (6)](https://github.com/arivero/ym-gap/blob/5152442cad49de59240b4810a3a68ae34c0f3690/notes/composite-charge.md), where the vector strength is three times the pseudoscalar one.

**Comparison with the multiplet of two supersymmetries.** [This multiplet with diagonal isospin](https://github.com/arivero/particles/blob/1160aa4/n2-transitions.md) gives $2:1$ for the charged and neutral members of the meson isotriplet, and (1) gives the same number. For the diquarks the multiplet depends on its base. The table lists strengths per initial state, scaled to the scalar pair.

| Source | $[ud]_0$ | $[ud]_1$ | $[dd]_1$ |
|:--|:--:|:--:|:--:|
| base $(0,1)$ or $(1,0)$, grade two | 1 | 1/3 | 2/3 |
| base $(\tfrac12,\tfrac12)$, grade one | 1 | 1/9 | 2/9 |
| base $(\tfrac12,\tfrac12)$, grade three | 1 | 1 | 2 |
| current (1) | 1 | 1/9 | 2/9 |

**The three-quark current has exactly the strengths of the base $(\tfrac12,\tfrac12)$ with the diquarks at grade one**, summed over the two antiquark doublets of that multiplet. The other bases differ from it by a factor of $3$ and of $9$ in the last column. In the selected multiplet a polarized $[dd]$ pair with $J_3=I_3=-1$ sends its strength under the spin-up charge in **three equal parts** to the antiquark, to isospin $3/2$ and to spin $3/2$. For this multiplet, and without the static line, this answers the question of the split raised in [qcdstring #15](https://github.com/arivero/qcdstring/issues/15).

**Relations with a common overlap.** For three different flavours take the baryon row $C_\alpha=\tfrac n2\thinspace(u^\beta d_\alpha s_\beta+u^\beta d_\beta s_\alpha)+s\thinspace u_\alpha(ds)$, a sum of the two types with colour contracted by $\epsilon$. Let $a_S$ be the amplitude for removing a pair of spin $S$. Assume that its overlap $\varphi_S$ depends on the spin of the pair alone. This is exact flavour $SU(3)$ together with a factorization into pair and spectator, and for flavour-diagonal mesons in the final state also nonet symmetry. With cyclic ordering of the flavours

$$
 \begin{array}{l|ccc}
  &[ud]\to\bar s&[ds]\to\bar u&[su]\to\bar d\\ \hline
  a_0/\varphi_0&\tfrac32n-s&2s&-\tfrac32n-s\\
  a_1/(\sqrt3\varphi_1)&\tfrac12n+s&-n&\tfrac12n-s
 \end{array}
$$

The unknowns $n,s,\varphi_0,\varphi_1$ cancel in three combinations,

$$
 \sum_{\rm cyc}a_0=0,\qquad \sum_{\rm cyc}a_1=0,\qquad
 (a_0^{ud}-a_0^{su})(a_1^{ud}-a_1^{su})=-3\thinspace a_0^{ds}\thinspace a_1^{ds} .   \tag{6}
$$

A pure type N current has $a_0^{ds}=0$ and a pure type S current has $a_1^{ds}=0$. The splitting $m_s-m_l$ corrects (6) at first order.

**Hyperons.** Colour antisymmetry ties the spin of the $ud$ pair in a $uds$ operator to its isospin. By (5) the current of type S overlaps the interpolators of $\Lambda$ and $\Sigma^0$ with squared weights $1:3$, and the current of type N with $3:1$. Three quarks of one chirality and total spin one half [contain no flavour singlet](https://arxiv.org/abs/2504.14855). This gives the relative strengths needed for [the shared-pole test](https://github.com/arivero/physres2/issues/14).

## 3. The square of the charge

Put $\mathsf Q_\alpha=\int d^3x\thinspace J_\alpha$. All fields in $J$ are undaggered, so $\lbrace\mathsf Q_\alpha,\mathsf Q_\beta\rbrace=0$ holds as an identity.

In $\lbrace\mathsf Q_\alpha,\mathsf Q_\beta^\dagger\rbrace$ a contraction of the two $F$ leaves the product of two composite scalars. By (4) its colour part contains

$$
 (u^cd^c+Q\ell)^\dagger\thinspace(u^cd^c+Q\ell)\ \ni\ (u^cd^c)^\dagger(Q\ell)+{\rm h.c.}   \tag{7}
$$

This is the operator of proton decay by a colour-triplet scalar, with $\Delta B=\Delta L=\pm1$. In the $SU(5)$ current its coefficient has the size of the diagonal terms. Equations (1)–(2) of [the earlier note](neutron-current.md) are this contraction for one set of modes. The bracket contains no derivative, so the canonical algebra of $J$ alone supplies no momentum operator.

**Separate conservation of $B$ and $L$.** Write $Q_-=Q_B+Q_L$ for the adjoint orientation, with $(\Delta B,\Delta L)=(-1,0)$ and $(0,1)$. If $B$ is conserved, $[B,Q_-]=-Q_B$ is conserved whenever $Q_-$ is. The two rows are then two charges, and we ask for

$$
 \lbrace Q_{\alpha},Q_{\beta}\rbrace=0,\qquad
 \lbrace Q_{B\alpha},Q_{L\beta}^\dagger\rbrace=0 .                             \tag{8}
$$

There are two settings in which (8) is required.

* **The Hamiltonian is the square of the charge.** If $H\propto\lbrace Q_-,Q_-^\dagger\rbrace$ and $Q_-^2=0$, the second bracket in (8) is the part of $H$ that changes $B$ and $L$. So (8) is equivalent to the conservation of $B$ and $L$. We use this setting below.
* **The charges act on asymptotic states and are unbroken.** By the theorem of [Haag, Łopuszański and Sohnius](https://courses.physics.ucsd.edu/2014/Fall/physics215a/project/susy-HLS.pdf#page=7) the mixed bracket is proportional to the momentum. The momentum has $B=0$, so the bracket vanishes. This concerns the complete charges. It restricts the rows if no other term contributes to the mixed bracket.

In both settings the two charges close on the same momentum. They form an algebra with two supersymmetries, or with four if $L_e,L_\mu,L_\tau$ are conserved one by one. The exact symmetries of the Standard Model with three families and massless neutrinos are $B/3-L_i$. They also give the rows different weights.

With conserved $B-L$ alone a single charge suffices, and (7) then enters the Hamiltonian. If the charge is $\Lambda^{-1}\int J$, the [Super-Kamiokande limit](https://arxiv.org/abs/2010.16098) $\tau/B(p\to e^+\pi^0)>2.4\times10^{34}$ years and a [hadronic matrix element](https://arxiv.org/abs/2111.01608) of about $0.1\ {\rm GeV}^2$ require $\Lambda\gtrsim3\times10^{15}$ GeV. A hadronic value of $\Lambda$ is excluded for this version.

## 4. The flavour rule

We now impose (8) on a charge made of the two rows. Each row is a product of three fields at one point, invariant under the Standard Model group. This group contains the centre of $SU(5)$, so every such product has the field content of a term of $J$ or $K$. Its spin and family structure can be more general. Up to adjoints the complete list with quarks is

| Row | Product | Field content of |
|:--|:--|:--|
| baryon, right | $(u^c_i\thinspace d^c_jd^c_k)^\dagger$ | $J^\dagger$ |
| baryon, left | $(Q_aQ_b)\thinspace d^{c\dagger}_m$ | $K$ |
| lepton, R | $(Q_a\thinspace d^c_j\ell)^\dagger$ | $J^\dagger$ |
| lepton, L | $(u^c_iQ_a)\thinspace\ell^\dagger$ | $K$ |
| lepton, E | $(u^c_i\thinspace e^c)\thinspace d^{c\dagger}_j$ | $K$ |

Here $Q_1=(u,d)$, $Q_2=(c,s)$ and $Q_3=(t,b)$. In R and L a weak doublet of mesons turns into a lepton doublet. The charged meson is $\bar u_{aL}d_{jR}$ in R and $\bar u_{iR}d_{aL}$ in L. In E the meson $\bar u_{iR}d_{jR}$ turns into a right-handed charged lepton and there is no neutral partner. A singlet neutrino $\nu^c$ adds rows such as $(Q_a^\dagger Q_b)\nu^c$ for neutral mesons. For $a\ne b$ they obey the same rule. For $a=b$ the row contains a field together with its adjoint, and its own square is different from zero.

**Proposition 1.** For charges made of these rows, condition (8) holds if and only if the baryon row and the lepton row have no chiral quark field in common. The chiral quark fields are $Q_a$, $u_{iR}$ and $d_{jR}$. For mixtures of flavours the condition is that the flavour vectors are orthogonal.

**Proof.** A bracket of two products of three fermions at one point is a sum of contractions, and a contraction needs a field that occurs in both. Let there be a common field. If it is daggered in one row and undaggered in the other, it enters the first bracket of (8), and otherwise the second. By the list above each bracket then receives one contraction only. It leaves a sum over the colour index of the common field, $\sum_ca_cb_c$, with two bilinears $a_c$ and $b_c$. The $a_c$ of different colour are linearly independent, so the sum is different from zero. The operators left by different flavours, leptons and spin structures are linearly independent as well, so a flavour mixture cannot cancel them. $\square$

For a right baryon row this means that a meson $\bar u_id_j$ occurs only if $u_i$ or $d_j$ is absent from the baryon. The allowed versions of the lepton row are

| Baryon row | $\bar ud$ | $\bar us$ | $\bar ub$ | $\bar cd$ | $\bar cs$ | $\bar cb$ |
|:--|:--:|:--:|:--:|:--:|:--:|:--:|
| $udd$, right | – | R | R | L | R, L, E | R, L, E |
| $uds$, right | – | – | R | L | L | R, L, E |
| $udd$, left | – | L, E | L, E | – | R, L, E | R, L, E |
| $uds$, left | E | L | L, E | R, E | L | R, L, E |

**The pion is never the partner of a lepton doublet.** It can accompany a right-handed electron if the baryon row is the left one of $uds$, that is $u_Ld_Ls_R$. The left row $(Q_1Q_2)\thinspace d^{c\dagger}$ occupies both light doublets and admits no complete doublet without a top.

In left rows the labels refer to a weak basis. If the baryon row is built on the doublet of the $u$ quark, a lepton row on an orthogonal doublet reaches $\bar u_Rd_L$ with a strength of at most $1-|V_{ud}|^2\approx0.05$. For right baryon rows the exclusion has no such exception.

**Proposition 2.** Let the top be absent from the mesons.

1. With one conserved lepton number, the lepton row contains at most four complete meson doublets for the right row of $udd$, and at most two in the other three cases.
2. With three conserved lepton numbers $L_e,L_\mu,L_\tau$, at most two lepton doublets have a complete partner if the baryon row is right-handed, and at most one if it is left-handed.

**Proof.** A complete doublet uses $Q_1$ or $Q_2$. *Part 1.* Rows R and L with the same $Q_a$ have a nonzero bracket $\lbrace Q_L,Q_L\rbrace$, and the eight brackets for two leptons and two spin structures are independent. Each $Q_a$ therefore serves one version. For the right row of $udd$ the choices $j=s,b$ give two doublets for each $a$. For the right row of $uds$ only $j=b$ remains in R and only $i=c$ in L, so each $Q_a$ gives one. For the left rows $Q_1$ is excluded and $Q_2$ gives two. *Part 2.* The argument of §3 splits $Q_L$ into three charges, and Proposition 1 applies to each pair of them. Each lepton doublet needs a $Q_a$ of its own, and a left baryon row occupies $Q_1$. $\square$

**Three lepton doublets.** With three conserved lepton numbers the three doublets need $Q_1$, $Q_2$ and $Q_3$, so the baryon row is a right one. The row with $Q_3$ has a charged meson without a top only in version L, with $c_R$. The other two then need two different fields $d_{jR}$ that are absent from the baryon. This leaves $udd$ and two solutions with definite flavours,

$$
 (\bar u_Ls_R,\ \bar c_Lb_R,\ \bar c_Rb_L)\qquad\hbox{or}\qquad(\bar u_Lb_R,\ \bar c_Ls_R,\ \bar c_Rb_L) .   \tag{9}
$$

The charged partners are $K,B_c,B_c$ or $B,D_s,B_c$, in pseudoscalar and vector states. Rotations of $(Q_1,Q_2)$ and of $(s_R,b_R)$ connect the two. The neutral partner in the third doublet contains the top. If right-handed charged leptons are counted through E, each of the left rows of $udd$ and $uds$ admits four assignments, for instance $D,B_c,B$ for $uds$ through $\bar c_Ld_R$, $\bar c_Rb_L$ and $\bar u_Rb_R$.

**Chains.** When a pair leaves a baryon, the third quark stays in the meson. For $udd$ the spectator has to be $s$ or $b$,

$$
 \Sigma^-(dds)\to K^-,K^{\ast-}\to\ell^-,\qquad
 (uds)\to\bar K^0,\bar K^{\ast0}\to\nu ,                                      \tag{10}
$$

and the same with $b$ in place of $s$. For the right row of $uds$ the spectator has to be $b$. The three chains in the table of [composite-charge.md, §4](https://github.com/arivero/ym-gap/blob/5152442cad49de59240b4810a3a68ae34c0f3690/notes/composite-charge.md) have a $d$ or an $s$ spectator. Their algebra closes on the eight states considered there, and the operator (7) acts outside that block.

**Range of validity.**

* **Other terms of the charge.** The rule concerns the products of three fields. The square of a charge made of them alone is a contact term, so a relativistic charge needs further terms, and these can enter the mixed bracket.
* **Quark masses.** They leave the equal-time brackets unchanged. A charge that is conserved in their presence contains the opposite chirality of each massive quark at relative order $m_q/\Lambda$. Entries of the table that rely on the chirality of a shared flavour then hold to leading order only. The pairs without a common flavour remain. They are $\bar cs$ and $\bar cb$ for $udd$, and $\bar cb$ for $uds$.
* **Electroweak breaking.** Rows with a Higgs field admit other chiralities. On two orthogonal quark doublets a pion made of left-handed quarks is possible with a right baryon row, at the price of a factor $v/\Lambda$. On a single doublet such a row has a nonzero square.
* **Chirality of the spectrum.** Two unbroken supersymmetries with gauge-singlet charges have vectorlike multiplets. The chiral doublets of the Standard Model require that at least one of them is broken.
* **Orbitals.** Products smeared with mutually orthogonal orbitals can evade the rule, as in [the three-doublet construction](https://github.com/arivero/ym-gap/blob/b7aed85413881ba860e6257b6625ef567f0b8580/notes/lepton-frame.md), at the price of a nonlocal current. Of the three meson doublets used there with the left row of $uds$, $(\bar u_RQ_1)$ violates the second condition in (8), $(\bar Q_1b_R)$ violates the first, and $(\bar u_RQ_2)$ is allowed.
* **The lepton is an elementary field.** A composite endpoint with $B=-1$ involves a single row.

**A known relative.** In $SU(5)$ [theories with broken R parity](https://arxiv.org/abs/hep-ph/0406039) the couplings of $Q\thinspace d^c\ell$ and $u^cd^cd^c$ come from one term, $\overline{\mathbf5}\thinspace\overline{\mathbf5}\thinspace\mathbf{10}$, which is the contraction in (7). A common $d^c$ index then gives proton decay at tree level. For any broken R parity [loops constrain all products](https://arxiv.org/abs/hep-ph/9601387), because the Lagrangian violates $B$ and $L$. Here the Hamiltonian conserves both and the rule is a condition on the charge.

### Where the neutron pole can appear

[Issue #11](https://github.com/arivero/piongap/issues/11) writes the divergence of the meson–lepton current as $D(s)=sL(s)-\Delta A(s)$ with $\Delta=m_P^2-m_\ell^2$ and asks how small the residue $F_\ast g$ of a neutron pole can be. The current of $Q_L$ carries $(\Delta B,\Delta L)=(0,1)$. If $B$ is conserved it has no matrix element between the vacuum and a neutron, so

$$
 F_\ast g=0,\qquad D_{\rm reg}(0)=-\Delta A(0) .                                \tag{11}
$$

The limits on $n\to\pi^-e^+$ are then met by a selection rule, with no suppression to calculate. A free chiral multiplet with a soft scalar mass is the simplest example. Its current has $L=0$, constant $A$ and the divergence $-\Delta A$. If the breaking is spontaneous, the divergence vanishes and $L$ has a pole at $s=0$ with $Fg=\Delta A(0)$. This Goldstino carries the lepton number of the current.

The current of $Q_B$ can have a neutron pole, and it acts between a baryon and a meson. The vertex is a strong coupling, for instance $\pi^0nn$, and the same identity reads

$$
 |F_\ast g_{\pi NN}|=\left|(m_n^2-m_\pi^2)\thinspace A(0)-D_{\rm reg}(0)\right| .               \tag{12}
$$

With $A(0)=1$ and $D_{\rm reg}(0)=0$ this defines a reference scale $\sqrt{F_\ast}=0.26$ GeV. In the same reference $F_\ast=m_n^2$ would need $g=0.98$, a factor $13$ below the measured coupling. No small parameter supports the reference. The pole at $m_n^2$ lies next to the $\pi N$ cut, and its continuation to $s=0$ depends on the form of the vertex away from the pole. The overlap itself can be obtained independently. For the charge $\Lambda^{-1}\int J$ it is $F_\ast=\beta/\Lambda$ with the [lattice value](https://arxiv.org/abs/2111.01608) $\beta=0.0127(11)\ {\rm GeV}^3$ of the operator of three quarks of equal chirality.

For this charge the regular part follows from known numbers. Take the matrix element of $J$ between a nucleon of momentum $k$ and a pion, with $q=k-p$ and $s=q^2$. It is $P_\chi[W_0(s)+W_1(s)\thinspace q\!\!\!/m]\gamma_5u(k)$ up to phases, with the form factors of nucleon decay and a chiral projector. The divergence of $\gamma^\mu J$ has $W_0(s)$ as the coefficient of $q\!\!\!/$. The nucleon pole gives both form factors the term $m\thinspace\beta\thinspace g/(m^2-s)$, with $g=\sqrt2\thinspace g_{\pi NN}$ for a charged pion, and its value at $s=0$ is $\beta g/m=0.25\ {\rm GeV}^2$. At leading chiral order $W_0(0)=\beta(1+g_A)/f$ with $f=131$ MeV, and the pole contributes $2\beta g_A/f$. So the regular part at $s=0$ is $-\beta(g_A-1)/f=-0.03\ {\rm GeV}^2$. The lattice calculation gives $\lvert W_0(0)\rvert=0.151(31)$ and $0.159(35)\ {\rm GeV}^2$ for the two chiralities, hence $-0.10(4)$ and $-0.09(4)\ {\rm GeV}^2$. This uses the relative sign of $W_0$ and the pole. It is the one of leading order, and the lattice supports it: the ratio $W_1/W_0$ is $1$ for a pure pole, $1.12$ at leading order, and $0.9(2)$ and $1.1(3)$ in the two lattice channels, in the convention used here (the $W_1$ of the reference has the opposite sign). The pole is the larger term in the divergence of the composite charge at $s=0$.

**One vacuum energy.** The two charges close on the same momentum, so a spontaneous breaking gives both Goldstinos the same constant $F$. The Goldstino of $Q_L$ opens $M^-\to\ell^-\tilde G$. With the coupling $g=(m_M^2-m_\ell^2)/F$ the lifetime of the $B$ meson requires $\sqrt F$ above $3$ to $4$ TeV ([earlier estimate](https://github.com/arivero/physres2/blob/f75655ecc9689277806929ef7c841c974eb07142/results/goldstino-pairs/README.md)). If the kaon is the partner of the electron, the [NA62 measurement](https://arxiv.org/abs/1212.4012) of $R_K$ raises this to about $100$ TeV. A charge between baryons and mesons with a hadronic scale then needs an explicit breaking, or a constant term in the current algebra as in partial breaking.

## 5. When is the charge conserved?

**Dimensions.** A conserved supercurrent has dimension $7/2$, the [unitarity bound for its spin](https://doi.org/10.1007/BF01613145). In an asymptotically free theory it is, at short distance, a gauge-invariant product of free fields with that dimension. One field $T$, $F$ or quark is charged under the centre of the gauge group, and gluons are neutral. With gluons alone every gauge-invariant fermionic operator therefore contains at least three fermions and has dimension $9/2$ or more. These theories have no conserved supercurrent acting on hadrons, whatever the coupling. An approximate symmetry that emerges at long distance is a separate question.

A scalar with the quantum numbers of $H^b$ changes the count. Then $D_\nu H^b\thinspace\sigma^\nu\bar\sigma^\mu F_b$ has dimension $7/2$ and the same $\chi$ as $J$. It is the current of a multiplet that joins the Higgs doublet to a lepton doublet, an [old idea with recent versions](https://arxiv.org/abs/1211.4526).

**Proposition 3.** If $\int d^3x\thinspace J_\alpha$ is independent of time in every inertial frame, $J$ is a free massless field.

**Proof.** Let $q$ be the momentum transfer in a matrix element of $J$. If $q$ is timelike, go to the frame with $\mathbf q=0$. Time independence there requires the matrix element to vanish. Acting on the vacuum, $J$ creates only states with $p^2=0$, and its two-point function is that of a free massless Weyl field. The field $\bar\sigma^\mu\partial_\mu J$ then has a vanishing two-point function. It annihilates the vacuum, and a local field with this property is zero. So $J$ obeys the free Weyl equation. This is the argument of [Jost, Schroer and Pohlmeyer](https://doi.org/10.1007/BF01661574), which is written out for Dirac fields [here](https://arxiv.org/abs/1602.00662). $\square$

An interacting current of this kind is therefore a source with a measurable divergence $\bar\sigma^\mu\partial_\mu J$. At low energy $J$ can approach a free massless spinor, and the charge then becomes its zero mode. This is the case of the next section.

## 6. The massless composite and the number of families

The charge $\chi$ takes the values $1$ on $T$ and $-3$ on $F$. For one family

$$
 \sum\chi=10-15=-5,\qquad \sum\chi^3=10-135=(-5)^3 ,
$$

so a single composite of charge $-5$ matches both anomalies. It is the massless fermion of [Dimopoulos, Raby and Susskind](https://doi.org/10.1016/0550-3213(80)90215-1), and $J$ and $K^\dagger$ are its interpolating fields. By (3) and (4) it is $H^bF_b$, which is the gauge-invariant form of the neutrino when $H$ is an elementary scalar. The operator that removes neutron quantum numbers and turns mesons into leptons is the same one that creates this particle.

With $n$ families we ask whether free massless composites can match the anomalies while the whole flavour group is unbroken. The group is

$$
 SU(n)_T\times SU(n)_F\times U(1)_\chi .
$$

The composites of three fermions are

$$
 N:(\mathbf n;\mathrm{Sym}^2),\qquad S:(\mathbf n;\Lambda^2),\qquad
 K^\dagger:(\overline{\mathrm{Sym}^2};\mathbf n),
$$

all with $\chi=-5$. Let $\ell_N,\ell_S,\ell_K$ count left-handed minus right-handed massless multiplets. The conditions from $SU(n)_T^2\thinspace U(1)$ and from $U(1)$ are

$$
 \tfrac{n(n+1)}2\ell_N+\tfrac{n(n-1)}2\ell_S+n(n+2)\ell_K=-2,\qquad
 \tfrac{n(n+1)}2\ell_N+\tfrac{n(n-1)}2\ell_S+\tfrac{n(n+1)}2\ell_K=1 .
$$

Their difference gives

$$
 \ell_K=-\frac{6}{n(n+3)} .                                                 \tag{13}
$$

This is a fraction for every $n\ge2$. (For $n=2$ the global anomaly of $SU(2)$ would ask in addition for an odd $\ell_K$ and an even $\ell_N+\ell_S$. The gauge theory is asymptotically free for $n\le13$.) The condition from $SU(n)_F^2\thinspace U(1)$,

$$
 n(n+2)\ell_N+n(n-2)\ell_S+\tfrac{n(n+1)}2\ell_K=3,
$$

then fixes $\ell_N$ and $\ell_S$. With these values the $SU(n)_T^3$ condition holds, and for $n\ge3$ the $SU(n)_F^3$ condition fails by $6(n+1)/(n+3)$, so even fractional indices are excluded. For $n=2$ the cubic conditions are empty and the exclusion rests on (13) being a fraction. Unbroken chiral symmetry with massless composites of three fermions is possible for one family only. With more families the flavour symmetry breaks, or composites of five or more fermions are massless. For three families [Bai and Stolarski, Tables 2 and 3](https://arxiv.org/abs/2111.11214) give two solutions with unbroken symmetry, and both contain composites of five and seven fermions.

## 7. Where the current appears in the lattice construction

In the [Hamiltonian lattice formulation of chiral gauge theories](https://arxiv.org/abs/2612.33953) the mirror fermions are paired through a unit vector $X\in S^9$. The pairing is $p(X)=U_aX^a+V^a\bar X_a$, with $V^a$ built from $TF$ and $U_a$ from $TT$ and $s'F$. The field $s'$ is an auxiliary singlet. The average over $X$ gives

$$
 \langle p(X)^2\rangle=\tfrac25\thinspace U_aV^a ,
$$

and this has two terms, $s'J$ and the product $TTTF$. So $J$ is the operator that the auxiliary singlet couples to, and $s'$ has the opposite charge $\chi=+5$. The second term carries the fermion numbers $(3,1)$ that separate $J$ from $K^\dagger$. The coefficients belong to auxiliary fields of the regulator and give no coupling of the light theory. This average is how we came to (1).

## 8. What is known, new and open

| Statement | Judgment |
|:--|:--|
| The singlets (2), the two flavour types, the massless composite of one family | **Known**, references in §§1 and 6 |
| The weights $3:1$ and $1:3$ | **Known numbers** from quark models. Their use for a charge, with both rows tied by $SU(5)$, was not found in the literature |
| Agreement of (1) with the base $(\tfrac12,\tfrac12)$ of the multiplet of two supersymmetries, and the three equal parts | **New within this programme**, a short calculation |
| The relations (6) | **New as a test**, to our knowledge, under exact flavour $SU(3)$ and factorization. They follow from the two-spinor identity |
| The flavour rule and the counting of doublets | **New to our knowledge**, in the settings of §3. The contraction is the one of $R$-parity violation. The rule for a conserved $B$ and $L$ and the exclusion of the pion were not found |
| Proposition 3 | **Application** of a known theorem. No earlier use for a supercurrent was found. Close to it is [Weinberg 2012](https://arxiv.org/abs/1210.3864): in a scale-invariant theory a field of spin $j$ and dimension $j+1$ is free |
| The regular part of the divergence of the composite charge | **Known numbers** for nucleon decay. Their reading as a divergence with a pole and a rest is new within this programme |
| Formula (13) | **Exercise in anomaly matching.** The statement for general $n$ was not found |

The search covered arXiv, INSPIRE and the 1966–1988 literature on hadronic supersymmetry, starting from [Miyazawa](https://doi.org/10.1143/PTP.36.1266) and from [Hwa and Nuyts](https://doi.org/10.1103/PhysRev.151.1215). The latter built odd currents from three quark fields. Several older papers were available as abstracts only. Two other language models recomputed the numbers and criticized the proofs, and their corrections are included. No person has reviewed the note.

**Further sources from the search.** The first three were opened again on 25 December. The others were read by the agent that made the search.

* [Csáki, Murayama and Telem](https://arxiv.org/abs/2104.10171) find the composite of charge $-5$ of §6 in $SU(5)$ with one family also with supersymmetry. It exists there in addition to the Goldstino.
* [Bolognesi, Konishi and Luzio](https://arxiv.org/abs/2110.02104) quote the view that the agreement between the confining and the Higgs description of this theory is a coincidence. This is a caveat for reading the composite as the neutrino of the Higgs phase.
* [Armoni, Shifman and Veneziano](https://arxiv.org/abs/hep-th/0403071) remark after their Eq. 4.4 that a daughter theory with two unitary groups has no colour-singlet supercurrent. This is a special case of the count of dimensions in §5.
* The two types N and S correspond to the two flavour symmetries of the operators of three quarks and a singlet neutrino in effective theories, [Alonso et al.](https://arxiv.org/abs/1405.0486) and [Li et al.](https://arxiv.org/abs/2105.09329), Eqs. 4.17 to 4.26. No relation between their coefficients from $SU(5)$ was found.
* The identity that turns a pair of spin one into a scalar pair for quarks of one chirality is in [Leinweber](https://arxiv.org/abs/nucl-th/9406001), Eq. 2.4, and in [Nagata, Hosaka and Dmitrašinović](https://arxiv.org/abs/0705.1896), Eq. 22. It is another form of the weights $3:1$.
* Kane and Karl, Phys. Rev. D 22, 2808 (1980), Table V, correct the static ratio $3:1$ of nucleon decays into $\pi^0$ and $\rho^0$. With the recoil of the antiquark it becomes $49:41$, and for a relativistic antiquark $32:44$.
* de Wit and Freedman, Phys. Rev. Lett. 35, 827 (1975): the amplitude for a Goldstone neutrino vanishes at zero momentum, against the observed end of the beta spectrum. Every reading of a neutrino as a Goldstino has to meet this.

**Open.**

* The matrix elements between hadrons, where (6) gives tests with one overlap per spin ([qcdstring #13](https://github.com/arivero/qcdstring/issues/13) to [#15](https://github.com/arivero/qcdstring/issues/15)).
* A pair of charges $Q_B,Q_L$ in a theory with a stationary vacuum, with the flavours allowed by the rule ([dualsm #17](https://github.com/arivero/dualsm/issues/17)).
* The regular part of the divergence in (12) for a charge with terms beyond the three quarks, and with it the relation between the neutron mass and the breaking scale ([chatpublic #13](https://github.com/arivero/chatpublic/issues/13)). For the composite charge it is given in §4.

## Checks

[The script](two_currents.py) verifies every number above with integers and fractions. It enumerates the singlets, contracts the currents with normalized pairs, computes the brackets of (8) for 288 pairs of rows with both spin structures and compares them with Proposition 1, tests the linear independence used in the proofs, counts the doublets and the assignments with right-handed leptons, tests the rows with a singlet neutrino, and solves the anomaly equations for general $n$.

~~~sh
python3 two_currents.py
~~~
