---
title: "A one-link meson band at every volume"
subtitle: "Weak hopping in the open staggered SU(3) gauge Hamiltonian"
date: 3 December 2026
---

## Abstract

In the source-free open staggered $SU(3)$ chain with one flavour, mass $m=2$, electric coefficient $K=1$ and sufficiently small nonzero hopping $t$, we prove that the entire neutral excited band below $37/5$ has dimension $N-1$ on every even $N$-site chain. The lowest excitation in the full physical space belongs to this meson band. The forward one-link strings on the interacting vacuum have worst squared projection at least $1-Ct^2$ onto this band, with $C$ and the hopping interval independent of $N$. The full link representation makes the zero-hopping Hamiltonian a sum of independent onsite terms. A vacuum-subtracted spectral stability theorem isolates the band, and a local spectral flow bounds the Gram matrix of the errors in all its translated sources. At each fixed volume the squared overlap loss is $t^2/64+O_N(t^4)$. A two-quark insertion on the same link cancels the leading leakage. The second-order energy shifts are the eigenvalues of $I/8$ plus $3/16$ times the signless Laplacian of the path of bonds.

## 1. Which spatial support suffices?

A correlator of a meson interpolating field measures only states created by that field. Even a list of individually visible levels can have a linear combination almost orthogonal to the span of the sources. A calculation at fixed cell length eight determined the minimum physical radius of bidirectional strings on five successively finer meshes. It gave a common radius $12/5$ and a strictly positive worst overlap. Here we keep the lattice spacing fixed, let the box grow, and seek a norm bound independent of the number of sources. The result holds on the weak-hopping side of the same source-free open-chain Hamiltonian. [Fixed-length radii and independently counted bands](https://github.com/arivero/piongap/blob/97d93c4/papers/hadron-coverage/paper.md)

Strong-coupling meson spectroscopy has earlier precedents. Berruto, Grignani and Sodano computed hadron masses for massless lattice ’t Hooft models using staggered Hamiltonians. Francisco Neto, O’Carroll and Faria da Veiga isolated meson dispersion curves in a three-flavour, four-dimensional Euclidean lattice theory. The observable addressed here is the least squared projection of an entire band onto the original one-link creation fields in a massive, open three-colour chain. [Berruto, Grignani and Sodano](https://doi.org/10.1103/PhysRevD.62.054510) · [Francisco Neto, O’Carroll and Faria da Veiga](https://doi.org/10.1103/PhysRevD.77.054503)

Take $N\ge2$ even, open spatial ends with zero exterior electric flux, one staggered fermion in the fundamental representation, and $\operatorname{tr}(T^aT^b)=\delta^{ab}/2$. On bond $j$ write $F_j$ for the gauge-invariant bilinear that transports a quark from its even endpoint to its odd endpoint. With $n_x$ the quark occupation and $C_{2,j}$ the positive electric Casimir on the link, the Hamiltonian is
$$
 H_N(t)=2\Big[\sum_{x\ \mathrm{even}}(3-n_x)+\sum_{x\ \mathrm{odd}}n_x\Big]
       +\sum_{j=1}^{N-1} C_{2,j}+t\sum_{j=1}^{N-1}(F_j+F_j^*).
$$
The physical space satisfies Gauss's law at every site. In its neutral sector the total quark occupation is $3N/2$. Let $P_0(t)$ be the vacuum projection and $S_N(t)$ the neutral spectral projection for excitation energies in $(0,37/5)$. Write $Y_N(t)$ for the span of $(I-P_0(t))F_j\Omega_N(t)$ for all bonds. For a finite-dimensional band define
$$
 \alpha_N(t)=\inf_{u\in\mathrm{ran}\,S_N(t),\ \|u\|=1}\|P_{Y_N(t)}u\|^2 .
$$

**Theorem.** There are $t_*>0$ and $C<\infty$ independent of $N$ such that, for all even $N\ge2$ and $|t|<t_*$, the vacuum is unique, $\dim S_N(t)=N-1$, and $\alpha_N(t)\ge 1-Ct^2$. The excitation energies in this band lie in $[(16/3)(1-\eta),(16/3)(1+\eta)]$ with $\eta=O(|t|)$ uniformly in $N$. The lowest excitation across all physical baryon sectors lies in this interval. In particular, after reducing $t_*$ if necessary, one forward string per bond gives $\alpha_N(t)\ge 1/2$ at every volume. Its physical endpoint separation is one lattice spacing.

## 2. Isolating the correct band before gauge fixing

Keep the full tensor product of the site Fock spaces and one $L^2(SU(3))$ for each dynamical link. Ordering fermion modes by site expresses the parity-even nearest-neighbour hopping as a bounded operator on the two sites and their intervening link. At fixed link matrix a unitary colour rotation gives $\|F_j\|\le3$, hence $\|F_j+F_j^*\|\le6$. Interleave the site and link factors along a one-dimensional lattice. The hopping has range three factors. Gauss's law and total occupation commute with the Hamiltonian for every $t$. Axial gauge elimination on the physical space gives the sum of prefix-charge Casimirs used in the fixed-volume calculations. Keeping the original link factors is what gives the locality estimates below.

At $t=0$ the unique product vacuum $\Omega$ has full even sites, empty odd sites, and the constant wavefunction on each link. The onsite mass gap is two. On a link the Casimir eigenvalues are
$$
 C_2(p,q)=(p^2+pq+q^2+3p+3q)/3,
$$
with unique constant ground vector and first positive value $4/3$. Thus the entire unconstrained zero-hopping spectrum is contained in $\frac13\mathbb Z_{\ge0}$. On the neutral physical space a configuration with $k$ holes on even sites and $k$ quarks on odd sites has mass energy $4k$. With $k=0$ Gauss's law propagates the trivial exterior representation through the whole chain. With $k=1$ it forces a fundamental or antifundamental representation on each intervening link and the trivial representation elsewhere. The endpoint singlet is unique. An odd separation $d$ costs $4+4d/3$. Configurations with $k\ge2$ cost at least eight. In every physical sector of nonzero baryon number, the total number of particles on odd sites and holes on even sites is at least $3|B|$. The mass term alone costs at least six. Consequently the only neutral excitation below $37/5$ at zero hopping has energy $\Delta=16/3$ and multiplicity $N-1$. Its orthonormal basis is $u_j=F_j\Omega/\sqrt3$. Different bonds have different endpoint occupations and $\|F_j\Omega\|^2=\operatorname{tr}(U_j^*U_j)=3$.

Yarotsky's finite-volume Theorem 1 applies on the full product. It permits unbounded onsite operators with a unique ground state, onsite gap at least one, site-dependent factors, and bounded finite-range perturbations with empty boundary conditions. Only every other translate of a three-factor hopping term is present. If $6|t|<c_1$, its conclusion gives a unique ground energy $E_0(N,t)$ and
$$
 \operatorname{spec}(H_N(t)-E_0(N,t))\subset
 \bigcup_{a\in\operatorname{spec}H_N(0)}[a(1-\eta),a(1+\eta)],
 \qquad \eta=6c_2|t| . \tag{1}
$$
Both constants depend only on the range in the normalized onsite units. The extensive vacuum-energy shift has already been subtracted in (1). [Yarotsky, Theorem 1, pp. 2–3](https://arxiv.org/pdf/math-ph/0411042#page=3)

Choose $t_*$ small enough that $\eta<1/256$ along the path from zero. The cutoff $37/5$ sits between $22/3$ and $23/3$ on the unperturbed grid. Even the widened intervals leave distance greater than $1/32$ to this cutoff. The edges $\Delta\pm1/6$ of an interval about the one-bond level also remain separated from the spectrum, as does a cutoff at $1/2$ isolating the vacuum. These gaps hold on the full tensor product and for either sign of $t$. In a finite box $E_0(N,t)$ is smooth since it is a simple isolated eigenvalue under a bounded analytic perturbation. Translating these windows by this energy gives smooth windows for $H_N(t)$.

Use a common spectral-flow filter with frequency parameter $\gamma=1/64$. Its unitary $U_N(t)$ transports the vacuum window, the cumulative windows below $37/5$ and $\Delta+1/6$, and the window about $\Delta$. The generator is the filtered Heisenberg evolution of $\partial_tH_N$, with the same filter for every isolated window. It commutes with the gauge action and total occupation. Thus the product vacuum is transported to a physical neutral vacuum. Restricted to that sector the two excited projections agree at zero hopping and continue to agree: the one-bond island exhausts the cumulative projection below $37/5$ after vacuum subtraction. On the full physical space the cumulative window below $\Delta+1/6=11/2$ contains just the vacuum and this same island at zero hopping. Transporting it proves that the global physical gap is the bottom of the meson band and is at least $(16/3)(1-\eta)$ uniformly in $N$. [Bachmann, Michalakis, Nachtergaele and Sims, Proposition 2.4](https://arxiv.org/pdf/1102.0842) · [Nachtergaele, Sims and Young, Theorem 6.3](https://arxiv.org/pdf/1810.02428#page=66)

## 3. Controlling all one-link strings together

Write $A_j=F_j/\sqrt3$ and $\beta_t(A)=U_N(t)^* A U_N(t)$. The exactly dressed sources $U_N(t) A_j U_N(t)^*$ on the interacting vacuum give an orthonormal basis for the band. We now compare this basis with the original one-link strings. In the product-vacuum representation the error column is
$$
 w_j=(I-|\Omega\rangle\langle\Omega|) D_j\Omega,
 \qquad D_j=\beta_t(A_j)-A_j.
$$
A separate norm bound on each column would allow a cost growing as $\sqrt N$. The connected Gram matrix has a summable spatial bound.

For every fixed integer $p>0$, there are constants independent of $j,N,t$ and operators $D_{j,r}$ supported within distance $r$ of the original three factors such that
$$
 \|D_j\|\le c|t|,\qquad
 \|D_j-D_{j,r}\|\le c_p |t|(1+r)^{-p}. \tag{2}
$$
Here are the hypotheses and the small-$t$ factor in (2). The underlying physical-time Lieb–Robinson bound holds on a line with bounded finite-range interactions and arbitrary self-adjoint onsite terms. The interaction picture for the onsite evolution preserves local supports and operator norms, including those for the unbounded link Casimir. The derivative of the hopping interaction has a bounded finite-range norm. Together with the uniform isolated windows, these are Assumptions 4.2–4.4 of Bachmann et al. Their Theorem 4.8 gives a spectral-flow generator with interaction norm bounded uniformly in volume and a spatial weight decreasing faster than any power. Integrating the commutator of this generator with the fixed $A_j$ gives the first bound of (2). For disjoint supports the flow's commutator estimate contains $e^{v|t|}-1$, bounded by a constant times $|t|$ on the chosen parameter interval. Sum its spatial weight over the complement of the $r$-neighbourhood and take the conditional expectation over those exterior factors. The norm error is at most twice the uniform exterior commutator bound. This proves (2) also at an open boundary. [Bachmann et al., Theorems 4.5, 4.6 and 4.8](https://arxiv.org/pdf/1102.0842#page=14) · [Nachtergaele, Sims and Young, Theorem 3.3 and Corollary 4.4](https://arxiv.org/pdf/1810.02428)

If the supports of $A_i$ and $A_j$ are far apart, take $r$ to be the integer part of one third of their separation. The connected expectation of $D_{i,r}^*D_{j,r}$ vanishes in the product vacuum. Replacing either truncated insertion by its full value in the connected expectation incurs an error bounded by the product of the two norms, with a factor of two for centering. With the near pairs covered by the first estimate in (2), this gives
$$
 |\langle w_i,w_j\rangle|\le C_p t^2(1+|i-j|)^{-p}.
$$
For $p>1$ the row sums are uniformly bounded. The matrix with columns $w_j$ therefore has operator norm at most $c'|t|$, independently of the number of bonds. Each unit vector of the original band is a combination of the orthonormal $u_j$ with coefficient norm one. The identical combination of the pulled-back, centered one-link sources is within $c'|t|$ of it. Orthogonal projection minimizes that distance, proving $\alpha_N(t)\ge1-(c't)^2$. This argument controls the bare sources themselves at a fixed spatial radius on every finite volume.

## 4. Two second-order predictions

For the following expansions fix $N$ and put $M=N-1$, $T=\partial_t H_N$. At zero hopping $T\Omega=\sqrt3\sum_j u_j$. Nondegenerate perturbation theory gives the extensive shift
$$
 E_0(N,t)=-3Mt^2/\Delta+O_N(t^4)=-9Mt^2/16+O_N(t^4).
$$
Conjugating by the parity of the odd-site occupation reverses $t$. It makes the vacuum energy even.

For two forward insertions set $v_{ij}=F_iF_j\Omega/\sqrt3$. The forward bilinears commute, including when they share an endpoint. This follows from the quark bilinear commutator because every annihilated site is even and every created site odd, with commuting link-coordinate multipliers. The reverse hops acting on $u_i$ contribute only $\sqrt3\Omega$ from bond $i$. Thus $Tu_i=\sqrt3\Omega+\sum_j v_{ij}$. Two distinct bonds each carry fundamental electric energy. If the two insertions use the same bond, Fermi antisymmetry places its link in the conjugate fundamental. The squared norms follow from the colour choices in axial gauge. For two disjoint bonds there are nine choices, for a shared endpoint six, and on the same bond the three unordered pairs each have amplitude two. Dividing by the one-source norm squared gives

| Relation between $i,j$ | $\|v_{ij}\|^2$ | $H_N(0)$ energy |
|:---|---:|:---:|
| Disjoint bonds | 3 | $2\Delta$ |
| Different bonds sharing a site | 2 | $2\Delta$ |
| The same bond | 4 | $28/3$ |

Different unordered multisets of two bonds have different endpoint occupation changes, as can be seen by successively removing the end vertex of the path. Their vectors are orthogonal. Let $A$ be the adjacency matrix and $D$ the degree matrix of the path of $M$ bonds. In second-order degenerate perturbation theory a vacuum intermediate state contributes $3/\Delta$ to every matrix element. For an off-diagonal entry the two-bond intermediate state contributes $-\|v_{ij}\|^2/\Delta$, leaving $1/\Delta$ for neighbours and zero for disjoint bonds. For the diagonal entry at $i$, summing the intermediate states and subtracting the vacuum shift gives $(6+D_{ii})/\Delta-4/(28/3-\Delta)$. Thus the matrix of second-order **excitation** energies is
$$
 B_M=\tfrac18 I+\tfrac3{16}(D+A).
$$
Alternating signs on the bond path conjugate $D+A$ to the ordinary path Laplacian. Indexing the band by $0\le k<M$ gives
$$
 E_k(N,t)-E_0(N,t)=\frac{16}{3}+t^2\left[\frac18+
 \frac38\left(1-\cos\frac{\pi k}{M}\right)\right]+O_N(t^4), \tag{3}
$$
where $E_k$ in (3) labels a meson level. The effective Hamiltonian can be chosen even in $t$ because the odd-site parity acts as a scalar on the unperturbed band. Equivalently, each perturbation changes that parity and odd products have zero compression between the unperturbed band vectors. The lightest level has coefficient $1/8$ for every $N$.

There is a separate prediction for the source overlap. Differentiate the centered source and the meson projection at $t=0$, keeping their components in the upper spectral complement. The derivative of the source contributes $-v_{ij}/\Delta$ for each $j$ from the vacuum correction. The derivative of the meson projection on $u_i$ contributes $-v_{ij}/(E_{ij}-\Delta)$, with $E_{ij}$ as in the table. For every $i\ne j$ these terms cancel in the difference. On bond $i$ alone the remaining derivative is
$$
 \Big(\frac1{28/3-\Delta}-\frac1\Delta\Big)v_{ii}=\frac1{16}v_{ii} .
$$
The centered sources are exactly orthogonal to the moving vacuum. Their upper-complement amplitude starts at zero, so its derivative lies in the upper complement at $t=0$. The error vectors $v_{ii}/16$ are mutually orthogonal and each has norm $1/8$. The unperturbed source Gram matrix is the identity in this normalization. Its normalized upper-complement Gram matrix is even under the odd-site parity and has quadratic coefficient $I/64$. Equal dimensions of source span and band now give
$$
 1-\alpha_N(t)= t^2/64+O_N(t^4). \tag{4}
$$
Using $F_i-(t/16)F_i^2$ on the same link cancels the entire first-order leakage. After centering these corrected columns have worst squared loss $O_N(t^4)$. Their finite-volume expansion uses the same interacting vacuum and retains the original spatial radius. The [reverse-link proof, §3](../reverse-link-meson/paper.md) makes both remainders uniform in volume at the stated single-band parameters.

For a numerical comparison, direct diagonalization in the full eight-site neutral colour-singlet representation gives $(E_{\min}-E_0-16/3)/t^2=0.12502264,0.12500569$ at $t=1/16,1/32$. Equation (3) predicts $0.125$ in the limit. The respective bare losses divided by $t^2$ are $0.01565297,0.01563197$, approaching $1/64=0.015625$. These numbers compare two independent calculations. The uniform inequality of Section 3 and the coefficients in (3)–(4) follow analytically. [Colour-singlet Hamiltonian](https://github.com/arivero/piongap/blob/97d93c4/lattice/staggered-hadrons/gauss_chain.py) · [Physical source implementation](https://github.com/arivero/piongap/blob/97d93c4/lattice/staggered-hadrons/probes.py)

## 5. Scales and limits

The existential hopping interval comes from the constants in the spectral stability and locality estimates. Its size relative to the benchmark $t=1/4$ remains undetermined. The $O_N(t^4)$ remainders in the two perturbative predictions are finite-volume statements. The positive overlap and the isolation of the whole neutral band hold with one choice of constants for every even volume. On the fixed-length continuum trajectory the coefficients instead obey $K=a/2$ and $|t|=1/(2a)$. Reaching that trajectory, or relating four-dimensional QCD operators to its physical low-energy projection, requires estimates in a different coupling regime.
