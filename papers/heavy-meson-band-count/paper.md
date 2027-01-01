---
title: "Counting the complete heavy meson band at every volume"
subtitle: "Vacuum subtraction and a local relative bound in the open staggered SU(3) chain"
date: "3 December 2026 · Quadratic comparison added 1 January 2027"
---

## Abstract

The open staggered $SU(3)$ chain has a regime in which a heavy quark–hole pair moves with kinetic coefficient $t^2/(2m)$ while the electric potential fixes its length bands. We prove that these bands exhaust the low physical spectrum, including states invisible to particular sources. In electric units put $\mu=m/K$ and $\lambda=t^2/(mK)$. For every fixed $\lambda<2/3$, every fixed odd length cutoff, and all sufficiently large $\mu$, the band of length $d$ contains exactly $N-d$ levels in each even $N$-site box admitting that length. All the levels are neutral. The threshold on $\mu$ is independent of $N$. An exact rotation diagonalizes the matter term, then an exponentially local creation-operator expansion subtracts the interacting vacuum energy exactly. In the resulting excitation coordinates the remaining operator is bounded by $O(|t|/m)$ times the sum of the defect number and the electric Casimir. The estimate applies to every vector in the spectral comparison and keeps both zero-pair and multipair states under control. A separate unitary transport of the vacuum gives an operator-norm comparison of the physical Wilson-string Gram matrix with the effective band projection. For $\lambda=1/3$ the limiting worst squared overlap over all volumes is at least $8/9$. At fixed positive $\lambda$ the first correction lowers every ordered energy in a fixed band. Its size in electric units is between $(2-O(r))r^2$ and $(10/3+4\lambda+O(r))r^2$, with $r=|t|/m$. Section 9 gives the correction matrix and a uniform cubic remainder.

## 1. Statement and excitation scales

The chain has one three-colour staggered fermion, open ends, zero exterior flux and $\operatorname{tr}(T^aT^b)=\delta^{ab}/2$. Write $D$ for the number of holes on even sites plus quarks on odd sites and $C=\sum_l\sum_a(E_l^a)^2$ for the electric Casimir. The physical Hamiltonian in units of $K>0$ is $\mu D+C+(t/K)\sum_l(F_l+F_l^*)$, with $F_l$ the parallel-transported hop from the even to the odd endpoint. Set $r=|t|/m=\sqrt{\lambda/\mu}$ and $\kappa=4/3$. A spatial path of odd length $d$ with one quark and one hole has static energy $2\mu+\kappa d$. The heavy two-body limit showed that the position-averaged Wilson-string spectral measure converges uniformly in volume to that of a two-body Hamiltonian and gives a lower count of visibly independent states. An upper count requires control of all other physical states and of the extensive vacuum-energy subtraction. [Heavy two-body limit and visible lower count](https://github.com/arivero/piongap/blob/d3dfc08/papers/heavy-meson-spectral-measure/paper.md)

**Theorem.** Fix $0\le\lambda<2/3$, a positive odd integer $d_*$ and $0<\varepsilon<\kappa-2\lambda$. There is $\mu_*(\lambda,d_*,\varepsilon)$ such that for every $\mu\ge\mu_*$ and every even $N\ge2$ the physical vacuum is unique. In units of $K$ define
$$
 I_d=[2\mu+\kappa d-\varepsilon,\ 2\mu+\kappa d+4\lambda+\varepsilon].
$$
Below and including the upper edge of $I_{d_*}$ the vacuum-subtracted physical spectrum consists of zero and exactly $\max(N-d,0)$ energies in $I_d$ for each odd $d\le d_*$. Multiplicity is included. Each excited state counted there is neutral. In particular the full physical gap is at least $K(2\mu+4/3-\varepsilon)$. At every fixed $\mu\ge\mu_*$ the number of levels in an admitted length band divided by $N$ tends to one as even $N$ tends to infinity. The separation estimates hold before that limit, and then $\mu$ may increase. The mass threshold is existential. The nonzero fixed $\lambda$ paths have $|t|/K=\sqrt{\lambda\mu}\to\infty$.

The proof uses the product-vacuum creation coordinates and connected expansions developed for weakly interacting quantum lattices. Yarotsky's relative spectral theorem for bounded perturbations widens islands in proportion to their original energies. Near $2\mu$ an error of that form with coefficient $r$ exceeds the separations of interest. We derive a relative estimate weighted by $D+C$ after the rest mass and true vacuum energy have been treated separately. [Yarotsky, §§1–2 and equations (7)–(16)](https://arxiv.org/pdf/math-ph/0411042) · [Local many-body Schrieffer–Wolff expansion](https://arxiv.org/abs/1105.0675)

## 2. A rotated Hamiltonian with one electric derivative

Keep the full tensor product of site Fock spaces and one $L^2(SU(3))$ per link until the spectral calculation. Interleave them along a line. Each site factor has its full-even or empty-odd sea vector, and each link has its constant function. Their product is $\Omega_0$. An open gauge orbit permits all spatial links to be set to the identity, leaving the global colour-singlet condition. In particular the physical space in every finite box is finite dimensional. We use the full tensor representation to estimate supports and the physical subspace to count excitations.

Let $A(U)$ be the parallel-transport nearest-neighbour adjacency on one-particle wavefunctions and $J$ the sign $+1$ on odd and $-1$ on even sites. With signed $s=t/m$ the rotation
$$
 R(U)=\exp\{\tfrac12\arctan(sA(U))J\}
$$
conjugates $mJ+tA(U)$ to $J\sqrt{m^2+t^2 A(U)^2}$. Its second quantization acts by smooth unitary multiplication in the link coordinates, commutes with gauge transformations and preserves total occupation. Subtract the free-sea energy after this rotation. In electric units the Hamiltonian becomes
$$
 H=H_0+T+V,\qquad H_0=\mu D+C.                                    \tag{1}
$$
The operator $T$ preserves $D$, annihilates $\Omega_0$ and is positive. Its matrix in the two sublattices is the normally ordered particle and hole kinetic energy $\mu(\sqrt{1+s^2 A(U)^2}-1)$. The gauge-independent free-sea subtraction follows because on a path $A(U)$ is conjugate to the ordinary adjacency $A$.

We record the local estimates used below. Given any prescribed $b<\infty$, for sufficiently small $r$ one may decompose $T=\sum_p T_p$ into normally ordered same-sublattice path bilinears with interval supports $X_p$ satisfying
$$
 \sup_x\sum_{p:X_p\ni x} e^{b |X_p|}\|T_p\|\le c_b\lambda .         \tag{2}
$$
Each term has a distinguished matter endpoint which must be active on its input for a nonzero action. An odd-sublattice hop needs a particle at its annihilation endpoint. On the even sublattice normal ordering writes the hopping in hole operators, requiring a hole at the corresponding endpoint. Diagonal number terms have the same property. Individual terms annihilate the sea. Ordering fermions by site introduces parity factors within the path interval.

Write the transformed electric generator as $E_l^a+B_l^a$. Here $B_l^a$ is second quantization of the bounded one-particle logarithmic derivative of $R(U)$ along link $l$. Using $(E+B)^2=E^2+[E,B]+2BE+B^2$ gives a decomposition
$$
 V=\sum_X V_X^0+\sum_{X,l\in X,a} V^1_{Xla} E_l^a,
\quad \sup_x\sum_{X\ni x} e^{b |X|}
 \left(\|V_X^0\|+\sum_{l\in X,a}\|V^1_{Xla}\|\right)\le c_b r.       \tag{3}
$$
Both bounds follow directly from the one-particle series, independently of the size of the box and link representation. A path of $n$ elementary steps has interval support at most $2n+1$ interleaved factors. The scalar Taylor coefficients of the rotation, its adjoint and the square root have exponential majorants near zero. For the rotation one may expand the exponential and use $JA=-AJ$ to move the signs, with the scalar majorant obtained from the exponential of half the absolute arctangent series. There are at most $(2n+1)2^n$ paths of length $n$ meeting a specified position. A differentiated path has to touch the marked link, and one or two coordinate derivatives cost at most $O(n^2)$ bounded-generator insertions. In $R^*\partial_lR$ the matrix multiplication concatenates paths. In $(B_l^a)^2$ both path intervals touch the same link, so their union is still an interval with length bounded by the summed lengths. The norm of second quantization of one path kernel is bounded by its one-particle trace norm, at most a fixed colour factor. These estimates give convergent weighted majorants for any fixed $b$ by choosing $r$ small. The first kinetic coefficient is $\mu r^2=\lambda$ and every derivative contribution in (3) begins at order $r$. The differential identities hold first on smooth link functions. All components of physical vectors in a finite box involve finite link representations, and the smooth bounded multipliers preserve the domains used here.

## 3. Exact subtraction of the physical vacuum

For a set $I$ of factors write $P_I$ for the projection onto precisely the factors in $I$ being orthogonal to their sea vectors. This means the product of active one-factor projections on $I$ and sea projections on its complement. The $P_I$ are orthogonal, resolve the identity and commute with gauge transformations and total occupation. For $v_I=P_Iv_I$ define its local creation operator $\widehat v_I=|v_I\rangle\langle\Omega_{0,I}|$ on $I$, suppressing the exterior sea in the ket. Distinct such operators commute. If their supports intersect their product vanishes. For $I=\varnothing$ the coefficient is a scalar.

Every nonempty neutral invariant component has $D\ge2$. If all matter sites have their sea occupation, gauge invariance under the endpoint gauge actions propagates the trivial representation through the line. Equivalently a link-only invariant function on an open path is constant. For a fixed $I$ write $q(I)$ for its number of matter sites and $l(I)$ for its number of link factors. On that support $D\ge q(I)$ and $C\ge\kappa l(I)$. In particular nonempty neutral invariant components have $q(I)>0$. For $\mu\ge1$,
$$
\begin{aligned}
 \|v_I\| &\le (2\mu)^{-1}\|H_0 v_I\|,
 &q(I)\|v_I\|&\le\mu^{-1}\|H_0 v_I\|,\\
 |I|\|v_I\|+\sum_{l\in I,a}\|E_l^a v_I\|&\le c\|H_0 v_I\| .
\end{aligned}\tag{4}
$$
The derivative sum is at most $\sqrt{8l(I)}\langle v_I,C v_I\rangle^{1/2}\le\sqrt{8/\kappa}\|C v_I\|$. Positivity and commutation of $D,C$ control both by $H_0$. The estimates with $D+C$ in place of $H_0$ in the second line hold on every active component, including charged ones.

Seek the vacuum in the form $e^S\Omega_0$, $S=\sum_{I\ne\varnothing}\widehat s_I$, with neutral, invariant $s_I$. Use the norm
$$
 g(s)=\sup_x\sum_{I\ni x}e^{\operatorname{diam}I}\|H_0 s_I\|,
$$
where the diameter is in the interleaved line. For an array of output components write $|u|_{\rm loc}=\sup_x\sum_{I\ni x} e^{\operatorname{diam}I}\|u_I\|$, omitting the scalar. Since $H_0$ is a sum of independent onsite terms preserving inactive and active spaces, $[H_0,\widehat s_I]=\widehat{H_0s_I}$. Also $[E_l^a,\widehat s_I]=\widehat{E_l^a s_I}$ if $l\in I$ and is zero otherwise. These commutators are creation operators themselves. Thus the exact vacuum equation is
$$
 H_0 s_I=-P_I e^{-S}(T+V)e^S\Omega_0\qquad(I\ne\varnothing).       \tag{5}
$$
Its scalar component gives the vacuum energy $E$ in the units and shift of (1). We give the contraction estimates to track which terms can act along a long string.

For a bounded term $A_X$ expand $e^{-S}A_Xe^S$ in nested commutators with the usual $1/n!$. All $n$ creation supports can be required to meet $X$, because they commute with one another. Expanding one such commutator gives at most $2^n$ products. In a nonzero product on the sea every touched site outside $X$ is active in the output: two creation operators overlapping outside $X$ instead give zero. Only the factors in $X$ must be split again into active and inactive projections. This costs at most $2^{|X|}$ in summed component norms. The output diameter weight is bounded by $e^{|X|}\prod_j e^{\operatorname{diam}I_j}$ since every $I_j$ touches $X$.

Here are explicit sums for the possible positions of the marked output factor. Put $w_I=e^{\operatorname{diam}I}$ and, with each supremum over $y$, define
$$
\begin{aligned}
 b_0&=\sup_y\sum_{I\ni y}w_I\|s_I\|,\qquad
 b_1=\sup_y\sum_{I\ni y}w_I |I|\,\|s_I\|,\\
 b_m&=\sup_y\sum_{I\ni y}w_I q(I)\|s_I\|,\qquad
 b_E=\sup_y\sum_{I\ni y}w_I\sum_{l\in I,a}\|E_l^a s_I\|.
\end{aligned}
$$
Equation (4) gives $b_0\le g/(2\mu)$, $b_m\le g/\mu$, $b_1\le (1+1/\kappa)g$ and $b_E\le\sqrt{8/\kappa}\,g$. Let $A_b=\sup_y\sum_{X\ni y}e^{b|X|}\|A_X\|$, with $b\ge 4$. For a term of degree $n$ in the bounded-operator expansion the contribution from outputs marked in $X$ is at most $A_b(2b_0)^n$. Indeed the cost at a fixed $X$ is at most $2^{|X|}e^{|X|}\|A_X\|\,(2 |X| b_0)^n/n!$; use $|X|^n/n!\le e^{|X|}$. If the mark is in one of the $n$ creation supports, choose that label $I$ in $n$ ways and sum $X$ through $y\in I$. The same bound with $n-1$ unmarked labels costs at most $2A_b b_1(2b_0)^{n-1}$. These two cases exhaust every nonconstant output, allowing overcounting. In particular the bounded-term tail of order at least two costs $O(A_b g^2)$ for small $g$. Replacing one label in an order-$n$ term by a difference gives the corresponding Lipschitz majorant, with an additional factor $n$ and one power of $g$ replaced by $g(s-s')$. Both series converge on a fixed ball, uniformly in $N$.

For a derivative term, conjugation of the rightmost $E_l^a$ gives $E_l^a+[E_l^a,S]$. Acting on the sea leaves one designated label $K$ with $l\in K$ and vector $E_l^a s_K$. Write $V_b^1=\sup_y\sum_{X\ni y}e^{b|X|}\sum_{l\in X,a}\|V^1_{Xla}\|$. If the output is marked in $X$ or in an ordinary creation support, the pair $(l,a)$ is fixed before summing over $K$, which costs at most $b_E$. If the mark $x$ belongs to $K$, the marked sum for each $n$ is bounded instead by
$$
 (2b_0)^n\!
 \sum_{K\ni x} w_K \sum_{l\in K,a}\|E_l^a s_K\|
                     \sum_{X\ni l} e^{b|X|}\|V^1_{Xla}\|
 \ \le\ (2b_0)^n b_E V_b^1 .
$$
Here the other labels meet $X$, and the designated label meets $X$ at the specified differentiated link. Even when $K$ is a long string there is only one sum over its differentiated links. Including the two ordinary marking cases, summing over $n$ costs at most $V_b^1 b_E(2+2b_1)/(1-2b_0)$ when $2b_0<1$. Together with the bounded $V_X^0$ contribution, (3) gives a bound $c r$ and Lipschitz constant $c r$ on a sufficiently small fixed ball.

The kinetic contribution vanishes at order zero. Its linear term is exactly $T\sum s_I$ because $T\Omega_0=0$. For the estimate marked at an input $I$ a nonzero path must have its distinguished matter endpoint in $I$. Thus (2) costs $q(I)\|s_I\|$, bounded by $\|H_0s_I\|/\mu$ in (4). When the marked site belongs to the path, its distinguished endpoint already fixes a contact with $I$, and $\|s_I\|\le\|H_0s_I\|/(2\mu)$ suffices. Projection back to components costs at most $2^{|X_p|}$ and the diameter weight as above. The linear map has norm $c_b\lambda/\mu$. All higher kinetic terms satisfy the preceding bounded-term estimate starting at degree two, with strength $c_b\lambda$.

Invert $H_0$ in (5) on the nonempty neutral invariant components. This inversion takes the output norm precisely to the graph norm $g$. The value of the map at zero is $O(r)$ and its Lipschitz constant on a small ball of radius $g_0$ is at most $c(r+\lambda/\mu+\lambda g_0)$. For fixed $\lambda$, take $g_0$ a sufficiently large constant times $r$, then $\mu$ sufficiently large. Contraction yields an exact solution with $g(s)\le c_\lambda r$ independently of volume. At $\lambda=0$ it is $S=0$. The finite-box exponential is invertible. This gives a neutral eigenvector and subtracts its exact energy. Its identification as the unique global physical ground follows from the spectral comparison below.

## 4. A relative bound on all excitation columns

Use the finite-box norm $\|u\|_{\Sigma}=\sum_I\|P_Iu\|$ on physical vectors, including the scalar coordinate. It can differ substantially from Hilbert norm as the box grows. Operator invertibility in this norm still determines the exact finite-box spectrum. The spectral estimates here use bounds uniform in this particular norm.

Set $H_{\rm ref}=H_0+T$ and $H^\sharp=e^{-S}(H-E)e^S$. For a single input $u_I=P_Iu_I$ write $H^\sharp=H_{\rm ref}+W$. The vacuum column of $W$ vanishes. For nonempty $I$, commute $H$ with $\widehat u_I$ on $e^S\Omega_0$. The vacuum energy drops out exactly. The $H_0$ commutator is $\widehat{H_0u_I}$ and commutes with $S$. Since $[T,\widehat u_I]\Omega_0=T u_I$, this gives
$$
 W u_I=e^{-S}[V,\widehat u_I]e^S\Omega_0+
       \big(e^{-S}[T,\widehat u_I]e^S-[T,\widehat u_I]\big)\Omega_0.                 \tag{6}
$$
This identity holds on charged inputs as well as neutral ones. We claim the **vacuum-subtracted operator bound**
$$
        \|W u\|_\Sigma\le c_\lambda r\,\|(D+C)u\|_\Sigma                           \tag{7}
$$
for every physical vector. There is no $\mu$ multiplying $D$ and no scalar proportional to the volume in (7).

For a bounded term $A_X$, take $\widehat u_I$ as one marked creation operator in the products of Section 3. It commutes with $A_X$ if $X\cap I$ is empty. Outside $X$, every input and creation factor is forced active or the term vanishes. Thus the sum of output component norms has factor $2^{|X|}$ for the split on $X$ and no factor depending exponentially on $|I|$. Each additional creation label sums through $X$ at cost $|X|\sup_x\sum_{J\ni x}\|s_J\|$. Summing $X$ through $I$ costs at most $c A_b |I|\|u_I\|$. For $V_X^0$ its coefficient is already $O(r)$. For the kinetic difference in (6) at least one additional creation is required. Since $\sup_x\sum_{J\ni x}\|s_J\|\le c_\lambda r/(2\mu)$, (2) bounds the difference by $c_\lambda r |I|\|u_I\|$.

More explicitly, for the marked input the summed norm of all outputs from a bounded commutator at fixed $X$ is at most $2^{|X|+1}\|A_X\|\|u_I\|\exp(2|X|b_0)$ when $X$ meets $I$. If at least one further creation is required, the exponential is replaced by $\exp(2|X|b_0)-1\le2|X|b_0\exp(2|X|b_0)$. Summing through the contacts in $I$ pays $|I|$ and the exponentially weighted path norm; the $T$ difference now has the extra factor $b_0$. This proof compares unnormalized input columns before adding them in $\|\cdot\|_\Sigma$.

For a derivative term use
$$
 [V^1_{Xla} E_l^a,\widehat u_I]=
      [V^1_{Xla},\widehat u_I]E_l^a+V^1_{Xla}\widehat{E_l^a u_I},
$$
where the last marked creation vanishes unless $l\in I$. In the first term conjugating $E_l^a$ leaves the designated label $[E_l^a,S]$ on the sea. Its sum at fixed $l$ is bounded by (4) and $g(s)$. In the second term sum the supports through the specified $l$ and then sum $\|E_l^a u_I\|$ over $l\in I,a$. The result from (3) is at most
$$
 c_\lambda r\left(|I|\|u_I\|+\sum_{l\in I,a}\|E_l^a u_I\|\right)
          \le c'_\lambda r\|(D+C)u_I\|.
$$
Adding the columns proves (7). No estimate of the size of the full similarity or of its inverse is involved. Both may grow with the volume.

## 5. Zero, one and several pairs in the reference resolvent

In the physical space the zero-defect sector has dimension one. Triality excludes $D=1$. At $D=2$ only one particle and one hole are possible, and Gauss's law fixes their string and endpoint singlet uniquely. On global invariants the remaining subspace has $D\ge3$, or $D\ge4$ in the neutral sector. These three sectors reduce $H_{\rm ref}$. Their coordinate projections are contractions in $\|\cdot\|_\Sigma$ since $D$ preserves every $P_I$.

In the single-pair sector there is precisely one nonzero normalized coordinate for each $(o,e)$. Its support has the two endpoints and the intervening links. Here $\|\cdot\|_\Sigma$ is ordinary $\ell^1$ on these pairs, $C$ is multiplication by $\kappa|o-e|$, and in axial gauge
$$
 H_{\rm ref}|_{D=2}=2\mu+G_{N,\mu},\qquad
 G_{N,\mu} b=\kappa |o-e|b+W_{\rm odd}^{\rm kin}b+bW_{\rm even}^{\rm kin},\qquad
 W^{\rm kin}=\mu(\sqrt{I+s^2A^2}-I).                                          \tag{8}
$$
The subscripts on $W^{\rm kin}$ restrict the dimensionless kinetic matrix to the two sublattices. The pair kinetic term is positive and has operator norm at most $4\lambda$. Thus the ordered eigenvalues originating at $\kappa d$ lie in $[\kappa d,\kappa d+4\lambda]$ by min–max. There are exactly $\max(N-d,0)$ of them for each odd $d$ when the intervals are disjoint.

We need the uniform resolvent bound in (7)'s norm. Fix a bounded complex region for $\zeta=z-2\mu$ at distance $\rho>0$ from the reference intervals. The kinetic kernel in (8) has exponentially bounded row and column sums independently of $N,\mu$ by (2). For each source pair $j$, conjugate by $e^{a\,\mathrm{dist}(\cdot,j)}$ on the two-coordinate path, where distance is the sum of endpoint distances. The diagonal commutes with the weight. Choosing $a>0$ small makes the norm change of the kinetic term at most $\rho/2$, by its exponential row and column bounds. The kernel of $(G_{N,\mu}-\zeta)^{-1}$ is then bounded by $(2/\rho)e^{-a\,\mathrm{dist}(i,j)}$. Column sums are finite uniformly in box size because metric balls grow at most quadratically. Multiplying the resolvent by $C$ is harmless: the identity expressing $C$ as $G_{N,\mu}$ minus its bounded kinetic part gives a uniform column-sum bound for $C(G_{N,\mu}-\zeta)^{-1}$ as well. If $\operatorname{Re}\zeta$ is large and negative, the same weighted graph bound follows directly from a Neumann expansion about the positive diagonal $\kappa|o-e|$, using the bounded kinetic column norm. These bounds cover the entire real half-line below the first island down to $-\infty$, at any fixed positive distance from that island.

On the complement $D\ge3$ take $\operatorname{Re}z\le2\mu+B$ for fixed $B$. For sufficiently large $\mu$, the modulus of $\mu D+C-z$ there controls both $\mu D$ and $C$ by uniform constants. In particular $(D+C)(H_0-z)^{-1}$ has uniform $\Sigma$-norm on this complement. The kinetic term obeys
$$
            \|T(H_0-z)^{-1}\|_{\Sigma\to\Sigma}\le c_b\lambda/\mu.                  \tag{9}
$$
Indeed on input $I$ only paths with an active distinguished matter endpoint contribute. The projection cost $2^{|X_p|}$ is covered in (2), and summing paths through all such endpoints costs $c_b\lambda q(I)$. On a $D\ge3$ input, $q(I)\|(H_0-z)^{-1}u_I\|\le c\|u_I\|/\mu$. A Neumann expansion now bounds $(D+C)(H_{\rm ref}-z)^{-1}$ uniformly on the whole multiparticle complement. This explicitly includes all nonzero baryon sectors. On the vacuum the left factor $D+C$ is zero.

Choose a rectangular contour around each reference length island through $d_*$, with real edges at the edges of $I_d$ and imaginary edges at height $\pm\varepsilon$. The hypothesis on $\varepsilon$ separates every contour from the adjacent reference islands, also if that length is absent in a short box. The same resolvent estimates hold on the intervening real intervals outside the interiors of the $I_d$, and on a fixed circle of radius, say, $1/2$ about zero. For large $\mu$, (7)–(9) give on these sets
$$
           \|W(H_{\rm ref}-z)^{-1}\|_{\Sigma\to\Sigma}<1.
$$
The point zero itself is omitted from the real resolvent sets. There is no small-denominator problem as $z$ approaches zero because $W$ annihilates the vacuum column. All estimates are uniform in $N$. The path $H_{\rm ref}+uW$, $0\le u\le1$, has an invertible resolvent on every contour, so the Riesz projections keep their finite ranks. The real resolvent tests exclude every other physical energy up to the stated cutoff, including negative excitation energies. The exact zero eigenvector inside the vacuum contour is simple, which identifies the eigenvalue subtracted in (5) with the physical ground energy. The two similarities preserve the physical spectrum and commute with total occupation. Transport separately within each baryon-number sector and (8) supplies all the asserted counts and their charge assignment.

For a regular thermodynamic ground-state limit, the same open spectral gaps hold in the cyclic physical representation. Indeed take a subsequence of vacuum states converging on the gauge-invariant quasi-local algebra and a fixed bounded local source, centered in each state. At fixed parameters, the original Hamiltonian has fixed self-adjoint onsite terms and bounded finite-range hopping. The Lieb–Robinson comparison of finite-volume dynamics gives the infinite-volume time evolution on each local observable at every fixed time. Thus the centered ground-state time correlations converge along the subsequence. Integrate against the integrable Fourier transform of a smooth energy test supported in any of the excluded open intervals. The finite-box answers vanish and dominated convergence gives zero for the limit. In a representation with strongly continuous implementing time translations, the spectral theorem and local cyclicity then exclude that interval from the excitation spectrum. The finite-volume rank formula describes the number per site; individual infinite-volume energies may form continuous spectrum. [Local dynamics with unbounded onsite terms, §3.3](https://arxiv.org/pdf/1810.02428#page=26)

The counting argument used the excitation-coordinate norm for invertibility. Sections 6–8 transfer the localized Riesz columns to the physical Hilbert space to bound the overlap of every linear combination and compare the individual meson energies.

## 6. Physical source matrices and localized Riesz columns

Fix one of the odd lengths $d\le d_*$ under the hypotheses of Section 1. In every even box $N\ge d+1$ write $M=N-d$ and let $P$ denote the full physical projection onto $I_d$. Write $P_0$ for the physical vacuum projection, $\Omega$ for its unit vector and $Y$ for the matrix of columns $(1-P_0)F_i\Omega/\sqrt3$, where $F_i$ transports a quark along each of the $M$ Wilson strings of exactly length $d$. In the static pair representation use $J_d$ for the isometry embedding those $M$ coordinates, equivalently the matrix of orthonormal columns $u_i=F_i\Omega_0/\sqrt3$. Denote by $P_d^{\rm eff}$ the isolated length-$d$ band of
$$
 (G f)_{oe}=\kappa|o-e| f_{oe}+\tfrac\lambda2[(A^2)_{\rm odd}f+f(A^2)_{\rm even}]_{oe}.
$$
In particular $G$ is in units of $K$ with the rest energy removed. All comparisons are in the same box. Write $G_\mu=G_{N,\mu}$ for (8) and $E_0$ for the physical ground energy in the final energy formulas.

**Physical source theorem.** For fixed $\lambda<2/3$, $d$ and $\varepsilon$ as above there exist $C,\mu_*$ independent of even $N\ge d+1$ such that at $\mu\ge\mu_*$,
$$
 \|Y^*Y-I\|\le Cr,\qquad
 \|Y^*P Y-J_d^*P_d^{\rm eff}J_d\|\le Cr .                          \tag{10}
$$
These are operator norms on the entire coefficient Hilbert space, with $r=\sqrt{\lambda/\mu}$. If $P_Y$ is the orthogonal projection onto the physical source span, the worst squared projection obeys
$$
 \alpha_{N,d}=\inf_{u\in\operatorname{ran}P,\ \|u\|=1}\|P_Yu\|^2
    \ge 1-\left(\frac{\lambda}{4/3-\lambda}\right)^2-C' r .        \tag{11}
$$
Section 8 first gives the $O(r)$ estimate for every ordered energy. Section 9 improves all the errors in (10), (11), (15) and (16) to $O_\lambda(r^2)$ and computes the leading corrections for fixed $\lambda>0$. The constants are independent of the number and spacing of individual levels.

Let $U$ implement the matter rotation of Section 2. On the full tensor product its skew-adjoint generator is the second quantization of $\arctan((t/m)A(U_{\rm links}))J/2$ and has bounded exponentially weighted interaction strength $O(r)$ by the path argument of (2)–(3). Write $\Omega_S=e^S\Omega_0/\|e^S\Omega_0\|$. From Section 3 and the mass cost on nonempty neutral invariant components,
$$
 \sigma:=\sup_x\sum_{I\ni x}e^{\operatorname{diam}I}\|s_I\|\le c_\lambda r/(2\mu).
$$
For each coordinate vector $v=\sum_I v_I$ write $\widehat v=\sum_I\widehat v_I$, with the scalar component represented by the identity. Its norm is at most $\|v\|_\Sigma$ and $\widehat v\Omega_0=v$.

For an initial string $i$, take $X_i$ to be its full interval in the interleaved path. Define
$$
 h_i(I)=\max_{x\in I}\operatorname{dist}(x,X_i),\quad h_i(\varnothing)=0,
 \qquad \|v\|_{i,a}=\sum_I e^{a h_i(I)}\|v_I\|.
$$
For sufficiently small fixed $a>0$, the same argument gives the anchored estimate
$$
             \|W v\|_{i,a}\le C r\,\|(D+C)v\|_{i,a}.
$$
The support bookkeeping needed here is as follows. In a nonzero commutator on an input $I$ its interaction interval $X$ meets $I$. Every additional vacuum creation support $L_j$ meets $X$, including the derivative label at its specified link. An output $J$ is contained in $I\cup X\cup\bigcup_j L_j$. Hence $h_i(J)-h_i(I)\le\operatorname{diam}X+\sum_j\operatorname{diam}L_j$. The extra exponential for $X$ is paid by the path-interaction bound, whose rate can be any prescribed fixed constant for small $r$. Those for the creation labels are paid by the graph norm of Section 3. For ordinary labels the contact sum costs $|L_j|\|s_{L_j}\|$. For a label differentiated on the marked link use $\sum_{l\in L_j,b}\|E_l^b s_{L_j}\|\le c\|C s_{L_j}\|$, using $C\ge\kappa$ per active link. Both bounds also hold with the exponential weights of the vacuum expansion in Section 3. The marked input cost remains $|I|\|v_I\|+\sum_{l\in I,b}\|E_l^b v_I\|\le c\|(D+C)v_I\|$. Only the factors in $X$ have to be split again into active and inactive projections, at cost $2^{|X|}$. Summing output component norms proves the anchored inequality with one constant for every source centre.

Let $\Pi^\sharp$ and $\Pi_{\rm ref}$ be the Riesz projections of $H^\sharp$ and $H_{\rm ref}$ about the chosen island. The rectangular contour from Section 5 has bounded length, independent of $N,\mu$, with vertical edges at the stated energy cutoffs and horizontal edges at imaginary part $\pm\varepsilon$. On the multipair complement the reference resolvent expansion has ratio $C\lambda/\mu$ even in the anchored norm. Its number-preserving hopping paths must touch an active matter endpoint, and the added weight costs at most $e^{a\operatorname{diam}X}$ per path. On the single-pair subspace the resolvent kernel decays exponentially in the sum of endpoint distances, uniformly on the contour. Moving either endpoint by one original lattice spacing changes $h_i$ by at most two interleaved factors. Thus choosing $a$ less than half the kernel decay rate leaves a finite exponential column sum. The potential-weighted resolvent also has a bounded column sum by the identity $C=G_\mu-\text{kinetic term}$ on this subspace. The vacuum column of $W$ is zero. This proves uniform bounds for $(H_{\rm ref}-z)^{-1}$ and $(D+C)(H_{\rm ref}-z)^{-1}$ in $\|\cdot\|_{i,a}$ on the contour. For $u_i=F_i\Omega_0/\sqrt3$, integration of the resolvent identity with this anchored bound gives
$$
 \|\Pi_{\rm ref}u_i\|_{i,a}\le C,\qquad
 \|(\Pi^\sharp-\Pi_{\rm ref})u_i\|_{i,a}\le C r.                   \tag{12}
$$
At this stage (12) controls individual columns. We next transfer it to a physical Hilbert-space operator estimate.

## 7. A gapped auxiliary Hamiltonian for the vacuum

Let $q_x$ project the single factor at $x$ onto the orthogonal complement of its sea vector. Define $B_x=\sum_{I\ni x}\widehat s_I$ and, for $0\le\tau\le1$, set
$$
 b_x(\tau)=e^{\tau S}q_xe^{-\tau S}=q_x-\tau B_x,\qquad
 H_{\rm aux}(\tau)=\sum_x b_x(\tau)^*b_x(\tau).
$$
The commutator series stops at one because $[q_x,\widehat s_I]=\widehat s_I$ for $x\in I$ and creations commute. The joint kernel of all $b_x(\tau)$ is the line $e^{\tau S}\Omega_0$, also on the full unconstrained product. The Hamiltonian is positive. We verify its gap directly before using spectral transport.

Conjugating back gives
$$
 e^{-\tau S}H_{\rm aux}(\tau)e^{\tau S}
   =\sum_x\left[q_x+\tau B_x-\tau e^{-\tau S}B_x^*e^{\tau S}\right]q_x .
$$
For an input $P_Jv$, the rightmost $q_x$ restricts the sum to $x\in J$. In fact $B_xq_x=0$. Fix one adjoint term $\widehat s_I^*$, $I\ni x$. All creation labels in its nested commutators meet $I$, so their summed norm at order $n$ is at most $(2|I|\sigma)^n/n!$ times $\|s_I\|$. Outside $I$ the input and additional creation labels are forced active wherever touched in a nonzero term. Splitting output components therefore costs at most $2^{|I|}$. The sum at fixed $x$ is bounded by
$$
 \sum_{I\ni x}2^{|I|}e^{2|I|\sigma}\|s_I\|\le C\sigma,
$$
using $|I|\le1+\operatorname{diam}I$ and $\log 2+2\sigma<1$. Summing $x\in J$ and then the inputs gives the relative bound $C\sigma\|(\sum_x q_x)v\|_\Sigma$ on every vector. The spectrum of $\sum_x q_x$ consists of nonnegative integers. For $0<z<1/2$ the ratio $j/|j-z|\le2$ for every positive integer $j$, and the scalar column of the error vanishes. A Neumann inverse excludes this interval for all sufficiently large $\mu$. In a fixed finite box the component norm is equivalent to Hilbert norm even for the infinite-dimensional links. Thus $H_{\rm aux}(\tau)$ has simple ground energy zero and gap at least $1/2$, uniformly in $\tau,N,\mu$.

The interactions of $H_{\rm aux}$ have uniformly bounded exponential norm, and their $\tau$ derivatives have exponential norm $O(\sigma)$. Each term in $B_x$ meets $x$. Two terms in $B_x^*B_x$ also meet $x$, so their combined diameter is at most the sum of their diameters. To pass from membership $z\in I$ to a marked site in its interval hull, sum the left endpoint $y\in I$; the loss of a fixed fraction of the exponential weight sums $e^{-c|y-z|}$. The multiplicity $|I|$ from the common $x$ is absorbed by another fixed fraction. The exponential bound on the creation amplitudes then gives the claimed bounds, with the quadratic part $O(\sigma^2)$.

Choose a spectral-flow filter of frequency less than $1/2$. It yields a unitary $V$ mapping $\Omega_0$ to $\Omega_S$ up to phase. The generator is linear in $\partial_\tau H_{\rm aux}$ and has a rapidly decreasing spatial interaction bound of strength $C_p\sigma$ for each fixed polynomial decay order $p$. One can see this by localizing the filtered physical-time evolution of each derivative term using the exponential Lieb–Robinson bound and the finite moments of the filter. All physical-time velocities in this auxiliary construction are bounded independently of $\mu$. Integrating the resulting commutator equation gives, for a local $A$ on $X$, $\|V^*AV-A\|\le C\sigma |X|\|A\|$. Its commutator with exterior operators has the usual summable spatial weight times $e^{C\sigma}-1$. Local conditional expectation then approximates this difference on the $R$-neighbourhood of $X$ with error at most $C_p\sigma |X|\|A\|(1+R)^{-p}$. These finite-volume estimates allow infinite-dimensional onsite Hilbert spaces. The same statements hold with strength $Cr$ for conjugation by the matter rotation $U$, using its own bounded exponentially local generator. [Bachmann et al., §§2 and 4](https://arxiv.org/pdf/1102.0842) · [Nachtergaele, Sims and Young, §§4 and 6](https://arxiv.org/pdf/1810.02428)

## 8. Physical principal overlaps and ordered energies

If $v_i$ is any family with $\|v_i\|_{i,a}\le u$, then $\|\widehat v_i\|\le u$ and its restriction to the terms with $I$ contained in the $R$-neighbourhood of $X_i$ has error at most $u e^{-aR}$. This is an operator-norm statement: every creation has norm $\|v_{i,I}\|$, and a deleted component has $h_i(I)>R$. It also applies if $v_i$ contains a vacuum scalar. The observable $V^*\widehat v_i V-\widehat v_i$ has norm at most $C\sigma u$ and has approximants in the $R$-neighbourhood with errors $C_p\sigma u(1+R)^{-p}$. To check the dependence on support size, decompose $\widehat v_i$ into successive radius increments. The $n$th has norm bounded by $C_a u e^{-an}$ and support size $O_d(1+n)$. For $n\le R/2$ apply the local flow estimate with at least $R/2$ room for truncation and sum $(1+n)e^{-an}$. For $n>R/2$ use the full difference norm with its factor $\sigma$ and sum the exponential tail. In particular $V^*\widehat v_iV$ itself has rapidly decaying tails of strength $C u$. The same argument applies to a fixed local observable under the consecutive small flows for $U$ and $V$.

We use the following elementary Hilbert-space consequence. Let a family $A_i$ indexed by the initial strings have norm at most $Cu$ and local approximants at radius $R$ with errors $C_pu(1+R)^{-p}$ for every fixed $p$. Set $Q_0=1-|\Omega_0\rangle\langle\Omega_0|$. The matrix with columns $Q_0 A_i\Omega_0$ has operator norm at most $C' u$ uniformly in $M$. Indeed its Gram entries are connected product-vacuum expectations. Truncate two distant observables at one third of the separation of their intervals. The connected expectation of the truncated operators vanishes, and replacing either factor costs $C_p u^2(1+\operatorname{dist}(X_i,X_j))^{-p}$. There are at most $O(d)$ overlapping source intervals in each row and a bounded number at every larger distance. Summing with $p>1$ and applying the Schur row bound proves the assertion. This argument will be applied to differences of columns, with their small factors retained.

Let $U V$ carry $\Omega_0$ to the physical vacuum, fixing the irrelevant phase. Besides $Y$ introduce a comparison matrix $Y_c$ with columns $(1-P_0)U\widehat u_i U^*\Omega$. These auxiliary creations will be eliminated. Use the same notation $J_d$ for the static columns in the physical single-pair sector. In the representation pulled back by $UV$ the centered bare columns are $Q_0(UV)^*(F_i/\sqrt3)(UV)\Omega_0$. Since $(F_i/\sqrt3)\Omega_0=u_i$, the small-flow and connected Gram estimates give
$$
 \|(UV)^*Y-J_d\|\le Cr .                                               \tag{13}
$$
For $Y_c$ the pulled-back columns are $Q_0V^*\widehat u_i V\Omega_0$. Thus $\|(UV)^*Y_c-J_d\|\le C\sigma$ as well, and $\|Y-Y_c\|\le Cr$. These are norms of maps from the full coefficient Hilbert space. In general $F_i/\sqrt3$ and $\widehat u_i$ need only agree on the static vacuum.

The true band projector is $P=Ue^S\Pi^\sharp e^{-S}U^*$. Applying it to the comparison columns cancels the undressed vacuum factors exactly:
$$
 (UV)^*P (Y_c)_i
   = V^*e^S\Pi^\sharp u_i/\|e^S\Omega_0\|
   = V^*\widehat{\Pi^\sharp u_i}\,V\Omega_0 .                        \tag{14}
$$
The second equality uses $e^S v=\widehat v e^S\Omega_0$ for every coordinate vector $v$, which follows from commutation of all creations. The physical band is orthogonal to the physical vacuum, so $Q_0$ can be inserted on the right of (14) as a projection on the **resulting vector**, immediately to the left of $V^*$. No bound on a global overlap or on $\|e^{\pm S}\|$ appears in (14).

Subtract $\Pi_{\rm ref}u_i=Q_0\widehat{\Pi_{\rm ref}u_i}\Omega_0$. The centered operator difference is the sum of
$$
 V^*\widehat{(\Pi^\sharp-\Pi_{\rm ref})u_i}\,V,
 \qquad V^*\widehat{\Pi_{\rm ref}u_i}\,V-\widehat{\Pi_{\rm ref}u_i}.
$$
By (12) and the localized-operator estimates just proved, their rapidly decaying tails have strengths $Cr$ and $C\sigma$, respectively. Applying the connected Gram bound gives $\|(UV)^*P Y_c-\Pi_{\rm ref}J_d\|\le Cr$. The orthogonal physical projection is a contraction. By (13) the same result holds for the original strings:
$$
             \|(UV)^*P Y-\Pi_{\rm ref}J_d\|\le Cr.                    \tag{15}
$$
The nonunitary projection $\Pi^\sharp$ was used only on localized coordinate columns. The projections and singular values in (10), (11) and (15) are in physical Hilbert norm.

Take Grams in (13) and (15). Since $J_d$ is isometric and $\Pi_{\rm ref}$ is an orthogonal projection, these estimates give the first part of (10) and $\|Y^*P Y-J_d^*\Pi_{\rm ref}J_d\|\le Cr$. In the single-pair sector, $J_d^*\Pi_{\rm ref}J_d$ equals the length-$d$ coordinate compression of the isolated $G_\mu$ band. The two-body Hilbert operator difference $\|G_\mu-G\|\le C_\lambda r^2$ follows from the square-root expansion and $\|A\|\le2$. The resolvent identity on the same uniformly separated contour bounds the difference of the two band projections by $C_{d,\lambda,\varepsilon}r^2$. This proves (10).

For large $\mu$, $Y^*Y$ is invertible. The operator $Y(Y^*Y)^{-1/2}$ is an isometry onto the source span. Thus the squared principal overlaps are the eigenvalues of
$$
 (Y^*Y)^{-1/2}Y^*P Y(Y^*Y)^{-1/2}.
$$
Its difference from $J_d^*P_d^{\rm eff}J_d$ is $O(r)$ in operator norm by (10). The source span and the full physical band both have dimension $M$, so the least eigenvalue gives the least squared projection in either direction. In particular the difference between $\alpha_{N,d}$ and the effective least eigenvalue tends uniformly to zero over all even $N\ge d+1$.

For a unit pair wavefunction at exactly length $d$, the residual under $G$ about $\kappa d+2\lambda$ is at most $2\lambda$, since the kinetic spectrum is contained in $[0,4\lambda]$. Every other band is at distance at least $2\kappa-2\lambda$ from that centre. The effective squared projection is therefore at least $1-[\lambda/(\kappa-\lambda)]^2$, which proves (11). For $\lambda=1/3$ the result reads
$$
 \liminf_{\mu\to\infty}\ \inf_{N\ge d+1,\ N\ \mathrm{even}}\alpha_{N,d}\ge 8/9.
$$
Let $L=(H_{\rm phys}-E_0)/K-2\mu$ in physical Hilbert space, and put $Z=PY$ and $Z_{\rm eff}=P_d^{\rm eff}J_d$. The fixed contour used for (12) also compares the energy-weighted Riesz columns. Multiply its resolvent integrand by $z-2\mu$, which is uniformly bounded there. Its reference columns are $(H_{\rm ref}-2\mu)\Pi_{\rm ref}u_i$, and its true similarity columns obey the same anchored norm and $O(r)$ difference as in (12). They are again orthogonal to the physical vacuum after undoing the similarity. Applying (14) and the connected Gram argument gives the counterpart of (15) for $L P Y_c$. Since $\|LP\|\le\kappa d+4\lambda+\varepsilon$, replacing $Y_c$ by the bare $Y$ continues to cost only $O(r)$. Replacing $G_\mu$ by $G$ on both contour integrals costs $O(r^2)$. Under the static pair-space embedding this proves
$$
 \|(UV)^*Z-Z_{\rm eff}\|\le Cr,\qquad
 \|(UV)^*LZ-GZ_{\rm eff}\|\le Cr .
$$
Consequently $Z^*LZ$ and $Z_{\rm eff}^*GZ_{\rm eff}$ differ by $O(r)$. The two Grams also differ by $O(r)$ and, by (11) and (10), their least eigenvalues are bounded away from zero. On such matrices the inverse square root is operator-Lipschitz with a constant depending on that lower bound, as follows by integrating the resolvent identity for positive matrices. Normalizing each pair of Grams therefore gives
$$
 \left\|(Z^*Z)^{-1/2} Z^*LZ (Z^*Z)^{-1/2}
 -(Z_{\rm eff}^*Z_{\rm eff})^{-1/2} Z_{\rm eff}^*GZ_{\rm eff}
       (Z_{\rm eff}^*Z_{\rm eff})^{-1/2}\right\|\le C r .
$$
Each matrix represents the corresponding Hamiltonian on its **whole** band in an orthonormal basis. If the physical excitation energies $E_{N,d,k}-E_0$ and effective energies $g_{N,d,k}$ are put in nondecreasing order with multiplicity, the min–max principle yields
$$
 \max_{1\le k\le N-d}\left|\frac{E_{N,d,k}-E_0-2m}{K}-g_{N,d,k}\right|\le C r .                         \tag{16}
$$
This comparison includes closely spaced levels without assuming a lower bound on their individual spacings. In particular it applies if the volume is taken large before the mass is increased. The physical source radius is exactly $d$ lattice links. At fixed $m$ the isotropic continuum refinement has $\lambda=1/(2ma^3)$ outside the heavy regime used here.

## 9. The first correction lowers every energy in the band

Fix $0<\lambda<2/3$, the length cutoff and the separation margin of Section 1. We now take $\mu=\lambda/r^2$ with $r=|t|/m\downarrow0$. The constants can depend on these fixed parameters. At $\lambda=0$ the static answer is exact. The key distinction is between a signed change of a vector and a change of its component in the physical band. The linear electric perturbation changes the number of defects. Its virtual return has a large denominator.

In the one-pair space use the orthonormal coordinates $(o,e)$ of Section 5 with sites numbered $1,\ldots,N$. Let $b(o,e)$ count the endpoints of the pair lying on either wall, sites $1,N$. Let $L_1$ have unit entries between consecutive **length-one strings** and zero elsewhere. It is the adjacency matrix of the open path of $N-1$ bonds, extended by zero to all other strings. With left and right multiplication on the two coordinates define
$$
 \begin{split}
 B_{\rm el}&=\kappa\left[-2I+\tfrac14\operatorname{diag} b-\tfrac14 L_1\right],\\
 Bf&=B_{\rm el} f-\tfrac{\lambda}{8}
       \left[(A^4)_{\rm odd} f+ f(A^4)_{\rm even}\right],\qquad
 G_r=G+r^2 B .
 \end{split}                                                     \tag{17}
$$

**Quadratic comparison.** Let $g_{N,d,k}(r)$ be the ordered levels of $G_r$ in the length-$d$ island. For all sufficiently small $r$, uniformly in the even box,
$$
 \max_k\left|\frac{E_{N,d,k}-E_0-2m}{K}-g_{N,d,k}(r)\right|
 \le C_\lambda r^3 .                                              \tag{18}
$$
In particular, writing $g_{N,d,k}=g_{N,d,k}(0)$,
$$
 (2-C_\lambda r)r^2
 \le g_{N,d,k}-\frac{E_{N,d,k}-E_0-2m}{K}
 \le (10/3+4\lambda+C_\lambda r)r^2 .                             \tag{19}
$$
Indeed, the sum of the boundary count and the degree in $L_1$ is at most two on every row, including $N=2$. Thus the electric term lies between $-5\kappa I/2$ and $-3\kappa I/2$. The kinetic term lies between $-4\lambda I$ and zero. Apply min–max to the ordered spectrum using the fixed gaps between islands. At fixed $N$ the individual quadratic coefficients are the eigenvalues of $B$ compressed to each eigenspace of $G$, sorted within each degeneracy. Formula (18) retains the full matrix near crossings. It makes no uniform Taylor expansion in inverse level spacings.

### Deriving the coefficient

Let $P_2$ project onto the whole one-pair space. The sign of $s=t/m$ is reversed by odd-site occupation parity, which acts by $-1$ on this space. In the rotated frame $T$ is even. Its one-pair term has the expansion in (8) with fourth-power correction from (17) and remainder $O_\lambda(r^4)$ by the square-root series. For the electric operator put
$$
 X=d\Gamma(AJ/2),\qquad
 V=s V_1+s^2 V_2+O(r^3),\quad
 V_1=[C,X],\qquad V_2=\tfrac12[[C,X],X].
$$
Here $A$ includes parallel transport before axial gauge fixing. The rotation generator has no quadratic term. The remainder is in the coefficient norms of (3), by the same differentiated path majorants. In particular $V_1$ changes $D$ by exactly two up or down. We first compute
$$
 P_2 V_2 P_2-\langle\Omega_0,V_2\Omega_0\rangle P_2=B_{\rm el}.    \tag{20}
$$

In axial gauge the electric energy on cut $l$ is the square summed over colours of the charge on its left. Write $p_i=1_{i\le l}$ and $M=R^*\operatorname{diag}(p)R$ on sites. Let $D_o,D_e$ denote its diagonal sublattice blocks and $F$ its odd-even block. Rotating the charge and subtracting the sea scalar, the one-pair compression on this cut divided by $C_F=\kappa$ is
$$
 (D_o-2FF^*)f+f(D_e-2F^*F)-2D_o fD_e .                           \tag{21}
$$
To see this, the number-preserving square gives $D_o^2 f+f D_e^2-2D_o fD_e$ on a singlet since the hole has the opposite transposed generator. Pair annihilation on the singlet vanishes by tracelessness. Commuting the pair annihilator through the creator subtracts $FF^* f+f F^*F$ from the vacuum scalar contribution. Use $M^2=M$ and real symmetric site matrices. Compare the [pair compression in the fixed-box sweep](../fixed-box-continuum/unit-coupling-box-sweep.md#trial-energies). Subtraction on each cut matters. The uncompressed quadratic sea coefficient is $3\kappa(N-1)/4$.

The coefficient of $s$ in $F$ is supported on the bond through the cut with modulus $1/2$. For sites $i,j$ on the same sublattice the quadratic coefficient in the diagonal block is
$$
 \frac18\sum_{v\sim i,\,v\sim j}(2p_v-p_i-p_j).
$$
This follows by expanding the two rotations of the step projection. For $i=j$ and the other endpoint $k$, the bond toward $k$ contributes $-1/4$ after multiplying by $1-2p_k$, and a bond away contributes $+1/4$. The $F$ products further subtract $1/2$ per incident bond. Hence one endpoint contributes $-1$ in the interior and $-3/4$ on a wall. For $|i-j|=2$, the two intervening cuts give opposite eighths before multiplication by $1-2p_k$. They cancel unless $k$ is the intermediate site, when the sum is $-1/4$. No other off-diagonal entry occurs. This proves (20) and explains the nearest-bond mixing in (17).

### Separating odd and even paths in the resolvent

Write $\mathcal W_j u_I=[V_j,\widehat u_I]\Omega_0$, extended by summing components. In any sufficiently weak anchored norm of Section 6, (6) improves to
$$
 W=s\mathcal W_1+s^2\mathcal W_2+\mathcal R,\qquad
 \|\mathcal R v\|_{i,a}\le C_\lambda r^3\|(D+C)v\|_{i,a}.          \tag{22}
$$
Here are the additional estimates. Ordinary vacuum labels on an interaction support cost $\sigma=O_\lambda(r/\mu)=O_\lambda(r^3)$. This handles even the $T$ commutator in (6). A differentiated label has a weaker but sufficient estimate. Since $H_0\ge 2\mu+C$ on each nonempty neutral invariant component,
$$
 \sum_{l\in I,b}\|E_l^b s_I\|
 \le\sqrt{8|I|}\,\|C^{1/2}s_I\|
 \le c\sqrt{|I|/\mu}\,\|H_0s_I\|.
$$
Use $|I|\le1+\operatorname{diam} I$ and reserve part of the exponential in $g(s)$ for this square root. In the anchored sums this label costs $O(r/\sqrt\mu)=O_\lambda(r^2)$ and is always multiplied by a derivative coefficient of order $r$. The higher bare paths already carry $r^3$. All other sums have the majorants of Sections 3, 4 and 6. This proves (22) without a volume bound on the similarity.

The $P_2$ compression of $\mathcal W_1$ is zero, and $\mathcal W_1 P_2$ lands in $D=0,4$. A creation for a one-pair input raises $D$ by two whenever its product is nonzero. Thus in $P_2\widehat u_I V_2\Omega_0$ only the sea component survives, giving (20) for $P_2\mathcal W_2 P_2$ as well.

Use $R_z=(z-H_{\rm ref})^{-1}$ and $Q=1-P_2$ on the contour of Section 6. Besides the bounds there, $\|Q R_z\|_{i,a}\le c/\mu$ by the large rest-energy denominators, including the vacuum. Moving to a smaller exponent $0<a'<a$, on the sectors $D=0,4$,
$$
 \|(D+C)v\|_{i,a'}\le c_{d,a-a'}\|v\|_{i,a}.
$$
Indeed a cut representation in an open physical chain with at most four defects lies in a product of at most four fundamental or conjugate representations, by Gauss's law from the trivial end. Its Casimir is bounded. The number of active links of a component is at most $1+\operatorname{diam} X_i+2h_i(I)$. The exponential reserve absorbs this linear factor. This is the step needed before applying a second unbounded electric perturbation.

Expand the resolvent of $H^\sharp$ on $u_i$ to two insertions using (22). The tail from three or more insertions costs $O_\lambda(r^3)$ by (7) in the anchored norm. The linear term $s R_z\mathcal W_1 R_z u_i$ costs $O(r/\mu)$ because the left resolvent acts on $Q$. The double linear term costs $O(r^2/\mu)$ by the preceding loss of exponent at the middle resolvent. For the single quadratic term the left $Q$ output costs $O(r^2/\mu)$ and the surviving compression is $B_{\rm el}$. The one-pair resolvent with this insertion and the kinetic expansion therefore agrees with $(z-2\mu-G_r)^{-1}$ up to $O_\lambda(r^3)$ on each anchored column. All comparisons use the same fixed contour. The bounded finite-range matrix in (17) preserves the weighted resolvent estimates. Integration, also with the bounded factor $z-2\mu$, proves the improved version of (12) with target the band of $G_r$. The argument applies to any fixed finite shift of the initial endpoints inside a bounded neighbourhood.

### The source correction and the physical spectrum

Set $J_r=J_d+r^2J_2$ with
$$
 J_2 c=-\tfrac18\big[(A^2)_{\rm odd}(J_dc)+(J_dc)(A^2)_{\rm even}\big].
$$
For an oriented hop from the filled to the empty sublattice, the pair-creation block of $U^*F_i U$ has a diagonal rotation block on each endpoint. Each such block is $I-s^2 A^2/8+O(r^4)$. On $\Omega_0$ all remaining blocks vanish or are a vacuum scalar. In particular the linear change is killed by centering. The path expansion gives localized tails at the stated orders. The auxiliary unitary $V$ costs only $O_\lambda(r^3)$ in the local estimates of Sections 7–8. By the connected Gram bound these statements hold in coefficient-to-Hilbert operator norm.

Use the columns of $J_r$ in place of $u_i$ in the comparison creation of (14). They differ from the pulled-back physical source by $O_\lambda(r^3)$ by the preceding argument. Let $\Pi_r$ be the band projection of $G_r$. Applying the improved contour comparison in (14) and then the connected Gram bound gives, in the same norm,
$$
 \begin{split}
 (UV)^*Y&=J_r+O_\lambda(r^3),\\
 (UV)^*PY&=\Pi_rJ_r+O_\lambda(r^3),\\
 (UV)^*LPY&=G_r\Pi_rJ_r+O_\lambda(r^3).
 \end{split}                                                     \tag{23}
$$
For the last replacement use the uniform bound on $LP$. This proves the claimed quadratic improvement of (15) even for the pulled-back columns. The three Grams $Y^*Y,Y^*PY,Y^*LPY$ have corresponding approximants $J_r^*J_r,J_r^*\Pi_rJ_r,J_r^*G_r\Pi_rJ_r$. Hence (10)–(11) hold with errors $O_\lambda(r^2)$. The quadratic coefficient of the band Gram is
$$
 J_2^*\Pi J_d+J_d^*\Pi J_2+
 J_d^*\left(\frac1{2\pi i}\oint (z-G)^{-1} B(z-G)^{-1}dz\right)J_d ,
$$
where $\Pi=P_d^{\rm eff}$ and the positive contour surrounds the unshifted band. For the normalized Gram subtract half the anticommutator of $J_d^*J_2+J_2^*J_d$ with $J_d^*\Pi J_d$. The smallest projection can be taken directly from the corrected matrix without resolving individual singular vectors. The Gram lower bound in Section 8 persists for small $r$. Its inverse-square-root comparison therefore applies with remainder $O_\lambda(r^3)$ in (23), proving (18).

As a normalization check take $N=2$. The single bond has two wall endpoints and no neighbour in $L_1$, and $A^2=I$. Formula (17) gives $-2-\lambda/4$. Directly, the singlet chain of pair occupations $k=0,1,2,3$ has electric values $0,\kappa,\kappa,0$ and hop matrix elements $\sqrt{(3-k)(k+1)}$. In the quadratic rotation the vacuum gains $3\kappa/4$ and the one-pair state loses $3\kappa/4$ because its two-pair neighbour has the same electric energy. The kinetic expansion supplies $-\lambda/4$. The same coefficient follows without the volume estimates.

### Independent check in the unrotated Fock basis

Run `node papers/heavy-meson-band-count/check-quadratic.js` from the repository root. The [integer test](check-quadratic.js) uses fermionic bit states without imposing the two-body matrix rule. It acts with $2X$ and the left colour charge square $6C$ on the unnormalized singlets and the vacuum. It checks every matrix element of the vacuum-subtracted double commutator and the source rotation at $N=2,4,6,8$. The four boxes give 354 entries of each type. These finite checks test the coefficients, while the anchored estimates control the volume dependence.
