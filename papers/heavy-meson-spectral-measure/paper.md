---
title: "Heavy meson spectral measures at every chain length"
subtitle: "A gauge-invariant matter rotation and a two-body limit for staggered SU(3)"
date: 3 December 2026
---

## Abstract

In the open one-flavour staggered $SU(3)$ chain, let $m$ be the mass, $K$ the electric coefficient and $t$ the hopping. With $t^2/(mK)=\lambda$ fixed, the position-averaged spectral measure of each fixed odd-length Wilson string on the interacting vacuum converges, uniformly in chain length as $m/K\to\infty$, to that of a two-body lattice Schrödinger operator with linear potential. A gauge-covariant Foldy–Wouthuysen rotation diagonalizes the matter term exactly. On the true ground state the mean electric Casimir per bond is at most $(t/m)^2$. This controls the remaining electric commutator without a link representation cutoff. When $\lambda<2/3$, distinct odd string lengths select disjoint effective energy bands. At $\lambda=1/3$ the limiting lower bound on each string's weight in its band is $8/9$ in static units. The complete source correlation matrices converge in trace norm per position. For each fixed length $d$, the fraction of its $N-d$ original sources lost to linear dependence after projection into its physical energy window tends to zero uniformly in $N$. At the finite masses $m/K\ge2048$ and $\lambda=1/8$, both the original one-link and three-link sources have weight greater than $0.52$ in their respective disjoint windows at every volume, even though $|t|/K\ge16$.

## 1. The measured quantity

Take an even open chain of $N$ sites, one staggered fermion of three colours, zero exterior flux and $\operatorname{tr}(T^aT^b)=\delta^{ab}/2$. On each even site the static sea has three quarks and on each odd site none. The mass term counts holes on even sites and quarks on odd sites with coefficient $m>0$. Each link contributes $K C_2$ with $K>0$. Hopping on an adjacent pair is $t$ times the sum of its two directed quark bilinears with parallel transport. Work in the neutral, Gauss-invariant space of total occupation $3N/2$, and take any normalized ground eigenvector $\Omega$ there with energy $E_0$. The estimates below also hold if $\Omega$ minimizes the Hamiltonian on the full physical space. The neutral sea is an admissible trial in either minimization.

For fixed odd $d$ and $N\ge d+1$, let $\mathcal I_d$ contain the $N-d$ pairs $(o,e)$ of an odd site and an even site at separation $d$. For $i=(o,e)$ write $F_i$ for the Wilson string that transports a quark from $e$ to $o$. Introduce dimensionless $\mu=m/K$, $\lambda=t^2/(mK)$, and $r=|t|/m$. In units of $K$ and after subtracting the pair rest energy, let
$$
 L_N=(H-E_0-2m)/K,\qquad
 \nu_{N,d}(f)=\frac1{3(N-d)}\sum_{i\in\mathcal I_d}
                \langle F_i\Omega,f(L_N)F_i\Omega\rangle.             \tag{1}
$$
Three is the squared norm of one static string on the sea. The normalization in (1) retains absolute intensity. These are diagonal source correlators averaged over their positions. Centering the sources changes only the contribution at energy $-2\mu$, which disappears in the stated limit for any continuous test tending to zero at infinity.

Let $A$ be the spatial adjacency of the open path. The pair space has orthonormal basis $|o,e\rangle$ for all odd and even endpoints. On it define
$$
 (G_N f)_{oe}=\tfrac43 |o-e| f_{oe}
      +\tfrac\lambda2\big[(A^2)_{\rm odd} f+f(A^2)_{\rm even}\big]_{oe}.
                                                                    \tag{2}
$$
The notation treats the pair wavefunction as a matrix with odd rows and even columns. The path endpoints have their actual degrees in $A^2$.

**Theorem.** For every fixed $\lambda\ge0$, fixed odd $d$ and $f\in C_0(\mathbb R)$,
$$
 \lim_{\mu\to\infty}\ \sup_{\substack{N\ge d+1\\N\ \mathrm{even}}}
 \left|\nu_{N,d}(f)-\frac1{N-d}\sum_{i\in\mathcal I_d}
              \langle i,f(G_N)i\rangle\right|=0.                    \tag{3}
$$
Section 7 strengthens (3) to convergence of the entire compressed spectral matrix in trace norm divided by $N-d$. The result compares the two measures in the **same finite box**. The error control is uniform if the box grows arbitrarily fast with the mass. It applies for both signs of $t$. A finite-mass bound for the original sources appears in Section 4.

The free positive/negative energy rotation has its antecedent in Foldy and Wouthuysen. Strong-coupling meson spectroscopy for staggered Hamiltonians was developed for lattice ’t Hooft models by Berruto, Grignani and Sodano. Local Schrieffer–Wolff and large-energy prethermal results give other ways of organizing pair-number-changing interactions. Here the electric term has unrestricted link representations before imposing Gauss's law. We control it by an estimate on the physical ground state and derive the resolvent of a particular spectral measurement. [Foldy and Wouthuysen](https://doi.org/10.1103/PhysRev.78.29) · [Berruto, Grignani and Sodano](https://arxiv.org/abs/hep-lat/9912038) · [Bravyi, DiVincenzo and Loss](https://arxiv.org/abs/1105.0675) · [Abanin, De Roeck, Ho and Huveneers](https://arxiv.org/abs/1509.05386)

The four-dimensional massive-QCD release constructs local meson and baryon fields with six Wilson flavours. Heavy sea-quark decoupling controls a different set of observables, the gauge correlations after the heavy determinants are removed. The operator (2) describes a heavy pair in a one-dimensional open regulator with three colours. [Massive-QCD source, Part VI](https://github.com/yang-mills-group/OpenAI-informal-20261027/blob/1d8500c/yang-mills-with-qcd-and-su5.pdf) · [Heavy Wilson determinant comparison](https://github.com/arivero/OpenAI-YM-20261028/blob/19eeb2b/independent-review/reports/heavy-quark-decoupling.md)

## 2. Diagonalizing matter while retaining the electric field

Axial gauge on an open path identifies the physical space with the global colour-singlet part of the site Fock space. Write $\mathrm d\Gamma$ for fermionic second quantization of a one-particle matrix. Let $J$ be $+1$ on odd sites and $-1$ on even sites, $P_l$ the spatial projection onto sites through the cut $l$, and $I_3$ the colour identity. Up to the mass constant, the matter Hamiltonian is $H_f=\mathrm d\Gamma(h\otimes I_3)$, where $h=mJ+tA$. The electric term is $K\sum_{l,a}(E_l^a)^2$, where $E_l^a=\mathrm d\Gamma(P_l\otimes T^a)$. The sign choice for the prefix charge drops out of its Casimir. The root $F_{oe}$ is $\mathrm d\Gamma(|o\rangle\langle e|\otimes I_3)$. [Physical path and singlet construction](https://github.com/arivero/piongap/blob/97d93c4/lattice/staggered-hadrons/gauss_chain.py)

Since $JA=-AJ$, an exact one-particle rotation is
$$
 R=\exp\{\tfrac12\arctan((t/m)A)J\},\qquad
 R^*hR=J\omega,\qquad \omega=(m^2+t^2A^2)^{1/2}.                 \tag{4}
$$
The exponent is skew-adjoint. The identity follows by rotating the two opposite staggered-sign components for each singular value of the odd-to-even hopping. Its leading term in Fock space is $(t/2m)\sum_j(F_j^*-F_j)$. The rotated matter term preserves the number of particle and hole defects exactly. The kinetic energy per defect above $m$ is bounded by $\delta=\sqrt{m^2+4t^2}-m\le2t^2/m$.

The dressed pair creator is
$$
 B_{oe}=\mathrm d\Gamma(k_{oe}\otimes I_3),\qquad
 k_{oe}=R|o\rangle\langle e|R^* .                                  \tag{5}
$$
Before axial gauge, replace $A$ by the parallel-transport adjacency in (4) and $|o\rangle\langle e|$ by its Wilson-transported kernel. On a path, retraced links cancel, so (5) is a gauge-invariant sum of ordinary Wilson strings. Its coefficients decay in the distance from the two original endpoints. Indeed give spatial matrices the maximum of the row and column sums weighted by $2^{|x-y|}$. This norm is submultiplicative and the adjacency has norm at most four. For $r\le1/8$, the series in (4) bounds $\|R-I\|$ in this weighted norm by
$$
 D=\exp[\tfrac12\operatorname{arctanh}(4r)]-1\le3r,\qquad M=1+D.
$$
The last inequality follows by convexity and the value at $1/8$. Separately, the ordinary operator norm $\|R-I\|_{\rm op}\le r$ follows from the skew-adjoint exponent and $\|A\|_{\rm op}\le2$. The trace-norm estimate on a rank-one difference gives $\|B_{oe}-F_{oe}\|\le6r$. We use $\|\mathrm d\Gamma(b)\|\le\|b\|_1$, obtained by decomposing $b$ into rank-one creation-annihilation operators.

Let $p_-$ and $p_+$ denote the spatial negative and positive projectors of $h$. Filling all three colours in $p_-$ gives a neutral singlet Slater state $\Omega_f$ of energy $E_f$. Its mean colour charge on each prefix vanishes. The Slater variance identity and $\sum_a\operatorname{tr}(T^aT^a)=4$ give
$$
 \sum_a\|E_l^a\Omega_f\|^2=4\|p_+P_l p_-\|_{\rm HS}^2\le r^2.      \tag{6}
$$
To prove the inequality, expand in the eigenbasis of $h$. Across the two bands every energy difference is at least $2m$. Thus $2m\|p_+P_l p_-\|_{\rm HS}\le\|p_+[P_l,h]p_-\|_{\rm HS}$. The commutator is one skew hopping across the cut, with squared Hilbert–Schmidt norm $2t^2$. The two off-diagonal blocks of this skew-adjoint matrix have equal squared norm, each at most $t^2$.

Let $D'$ count the particles in the dressed odd-site modes and the holes in the dressed even-site modes, including all colours. Then $H_f-E_f\ge mD'$. Use $\Omega_f$ as a trial for the interacting ground energy. Since the electric term is positive, (6) proves for all masses and hoppings
$$
 \sum_{l,a}\|E_l^a\Omega\|^2+\mu\langle\Omega,D'\Omega\rangle
                   \le (N-1)r^2 .                                  \tag{7}
$$
No overlap of the two many-site vacua is required. In particular (7) remains informative in boxes where such an overlap can be small.

## 3. What the electric commutator does to a string

Put $u=R|o\rangle$, $v=R|e\rangle$ and $k=uv^*$. The Lie algebra identity for number-conserving bilinears gives $[E_l^a,B]=\mathrm d\Gamma([P_l,k]\otimes T^a)$. In the double commutator, summing over the cuts counts how many cuts separate any two sites. Consequently
$$
 \sum_{l,a}[E_l^a,[E_l^a,B]]
       =\tfrac43\,\mathrm d\Gamma\big((|x-y|k_{xy})\otimes I_3\big). \tag{8}
$$
For the bare string this is exactly $(4d/3)F_{oe}$. For the dressed string the difference from $(4d/3)B$ has norm at most $4MD$. Indeed $\big||x-y|-d\big|\le|x-o|+|y-e|$, $\sum_x|u_x|\le M$ and $\sum_x |x-o|\,|u_x|\le D/2$, using $n2^{-n}\le1/2$ for positive integers. The same bounds hold at the other endpoint.

The remainder in $[\sum(E_l^a)^2,B]$ contains $2\sum_{l,a}[E_l^a,B]E_l^a$. Define the nonnegative weight
$$
 w_{i l}=\sum_{x,y}|u_x|\,|v_y|\,|1_{x\le l}-1_{y\le l}|,
 \qquad b_l=\Big(\sum_a\|E_l^a\Omega\|^2\Big)^{1/2} .
$$
Its contribution in norm on $\Omega$ is at most $2\sqrt{12}\sum_l w_{il}b_l$. Here $\sum_a\|T^a\|_1^2\le3\sum_a\operatorname{tr}(T^aT^a)=12$. For the $N-d$ initial strings of length $d$, the weight has row and column bounds
$$
 \sum_l w_{il}\le dM^2+MD=:s_r,\qquad
 \sum_i w_{il}\le dM^2+4MD=:s_c .                                 \tag{9}
$$
The row sum counts $|x-y|$. For the column sum split each path into the original $o$-to-$e$ interval and the two endpoint displacements. At most $d$ original intervals cross a fixed cut. Each site belongs to at most two pairs. For a displaced endpoint starting at $z$ with distance $n\ge1$ to the opposite side of the cut, the total amplitude on that side is at most $D2^{-n}$. Summing over starts on both sides gives at most $2D$. This proves (9), including end bonds. The Schur row and column inequality and (7) now give an $O_d(r)$ root-mean-square bound on the background field term, independent of $N$.

## 4. A finite mass and hopping region

There is a direct estimate before taking a limit. The matter commutator on the source, after subtracting $(2m+\delta)B$, has norm at most $3\delta$. In the rotated basis the particle and hole each contribute $\omega-m-\delta/2$, of norm at most $\delta/2$. Define
$$
 V_d=3\delta/K+4MD+2\sqrt{12}\,r\sqrt{d\,s_r s_c} .
$$
Equations (7)–(9) bound the root mean square of $\|(L_N-\delta/K-4d/3) B_i\Omega\|$ over initial positions by $V_d$, because $(N-1)/(N-d)\le d$. On the good dressed occupation at the two endpoints, $B_i^*B_i$ is three. This positive operator preserves both endpoint occupations. The bad-occupation projector is bounded by their summed defects. Hence the mean $\|B_i\Omega\|^2$ is at least $3(1-2d r^2/\mu)$. The spectral theorem at half-width one, in units of $K$, now gives
$$
 W_d^{B}\ge1-2d r^2/\mu-V_d^2/3,\qquad
 \sqrt{W_d^{F}}\ge\sqrt{W_d^{B}}-2\sqrt3\,r.                      \tag{10}
$$
Here $W_d^B$ and $W_d^F$ use the normalization in (1) for the interval centred at $\delta/K+4d/3$ and the named sources. The second inequality is the triangle inequality for the collection of projected columns.

For example take $\lambda=1/8$ and $\mu\ge2048$. Then $r\le1/128$, $D\le3/128$, $M\le131/128$ and $3\delta/K\le3/4$. For $d=1,3$ the right side defining $V_d$ is at most its $d=3$ bound, below $1.14615$. Substitution in (10), keeping the exact rational bounds for $s_r,s_c$, gives $W_d^B>0.562$ and $W_d^F>0.52$. Both statements hold for every even $N\ge4$. The two half-width-$K$ windows have separation $2K/3$ between their nearest edges. These are finite-mass, physical-ground-state bounds for the original endpoints at hopping at least sixteen times the electric coefficient.

## 5. Convergence to the two-body resolvent

Write $\Psi(b)=\sum_{oe} b_{oe}B_{oe}\Omega/\sqrt3$ for a pair wavefunction. Fix $z\notin\mathbb R$, let $\eta=|\operatorname{Im}z|$, and set $b_i=(z-G_N)^{-1}|i\rangle$. There is $\gamma>0$ depending only on $\eta,\lambda$ such that
$$
 |(b_i)_{oe}|\le(2/\eta)\exp[-\gamma(|o-o_i|+|e-e_i|)] .          \tag{11}
$$
Conjugate $G_N$ by the exponential of $\gamma$ times this distance. Its large diagonal potential commutes with the weight. The off-diagonal hopping has absolute row and column sums at most $2\lambda$ and moves one coordinate by two. The conjugation therefore changes the operator norm by at most $2\lambda(e^{2\gamma}-1)$. Choose this below $\eta/2$ and use the resolvent identity. This proves (11) also on an interval ending at either source endpoint.

The resolvent comparison requires the mean-square estimate
$$
 \left[\frac1{N-d}\sum_{i\in\mathcal I_d}
 \|L_N\Psi(b_i)-\Psi(G_Nb_i)\|^2\right]^{1/2}
                       \le C_{d,\lambda,z}(r+\lambda r^2).          \tag{12}
$$
For the matter part use (4) and $H\Omega=E_0\Omega$. Commuting $H_f$ with (5) gives the kernel $\omega_{\rm odd}b+b\omega_{\rm even}$ in dressed coordinates. In the weighted row and column norm of Section 2,
$$
 \|\mu(\sqrt{I+r^2A^2}-I)-\tfrac\lambda2 A^2\|\le C\lambda r^2
 \quad (r\le1/8).
$$
The square-root series starts with $\mu r^2 A^2/2$ and the remaining absolutely summable terms start at $\mu r^4$. Bound $\|\Psi(b)\|\le\sqrt3\sum_{oe}|b_{oe}|$ and use the uniform summability in (11). The double electric commutator (8) costs at most a constant times $MD\sum_{oe}|(b_i)_{oe}|$, after dividing by $K$.

For the remaining electric term replace $w_{il}$ in Section 3 by
$$
 \widehat w_{il}=\sum_{oe}|(b_i)_{oe}|\,w_{(o,e),l}.
$$
Its row and column sums are bounded independently of $N$. To check the row bound, put $h=o-o_i$, $k=e-e_i$ in (11). The new separation is at most $d+|h|+|k|$, so the bound for a single row in (9) is summable against $e^{-\gamma(|h|+|k|)}$. For a fixed column and displacements $h,k$, split the original sources by their two orientations. In each orientation the displaced endpoints translate together. At most $d+|h|+|k|$ of their direct intervals cross the given cut, and each displaced site occurs at most twice as an endpoint. The two endpoint-tail sums are bounded as in (9). Summation in $h,k$ gives the column bound. The Schur inequality and $\sum_l b_l^2\le(N-1)r^2$ from (7) now give (12). In this last estimate $b_l$ denotes the ground field norm from Section 3.

A second comparison identifies the scalar product on the interacting vacuum. Let $D'_j$ count the dressed defects on site $j$. For endpoint pairs $i,\alpha$, project onto good occupations at their at most four distinct dressed sites. On both sides of this projection, $B_i^*B_\alpha$ compresses to $3\delta_{i\alpha}$ times the projection. Distinct endpoint changes leave orthogonal occupation patterns. The norm of $B_i^*B_\alpha-3\delta_{i\alpha}I$ is at most twelve. Hence
$$
 \left|\tfrac13\langle B_i\Omega,B_\alpha\Omega\rangle-\delta_{i\alpha}\right|
    \le 8\left(\sum_{j\,\mathrm{in}\,i,\alpha}\langle D'_j\rangle\right)^{1/2} .
$$
Multiply by $|(b_i)_\alpha|$ and average over $i$. For fixed displacements of the two endpoints, each original or displaced site occurs a bounded number of times in the sum over $i$. Cauchy–Schwarz, (11) and (7) bound the result by $C_{d,\lambda,z}r/\sqrt\mu$. Thus $\langle\Psi(i),\Psi(b_i)\rangle$ averages to $\langle i,b_i\rangle$ with this error, writing $\Psi(i)=\Psi(|i\rangle)$.

Finally $(z-G_N)b_i=|i\rangle$. Subtracting the two resolvent equations, applying $\|(z-L_N)^{-1}\|\le1/\eta$ and using (12) proves (3) for the resolvent test and the dressed sources, with error at most $C_{d,\lambda,z}(r+\lambda r^2+r/\sqrt\mu)$. The operator difference $\|F_i-B_i\|\le6r$ gives the same assertion for the bare Wilson strings. Both families of measures have uniformly bounded total mass. Finite linear combinations of the nonreal resolvent functions are dense in $C_0(\mathbb R)$: products with distinct poles reduce by partial fractions and repeated poles follow by a uniform limit. The resulting self-adjoint algebra separates points and vanishes nowhere. Uniform approximation in the test function proves (3).

## 6. Separated string-length bands

The kinetic term of (2) is positive and has norm at most $4\lambda$. Let $\kappa=4/3$. By the min–max principle the effective spectrum lies in the union of $[\kappa d,\kappa d+4\lambda]$ over odd separations present in that box. For $\lambda<2/3$ the intervals are disjoint, and the $d$th length group retains exactly $N-d$ eigenvalues by continuity from zero kinetic strength. For any unit vector $u$ supported at length $d$, the residual about $\kappa d+2\lambda$ is at most $2\lambda$. Every other interval is at distance at least $2\kappa-2\lambda$ from that centre. The spectral theorem gives a uniform lower bound on the squared projection into the effective length-$d$ band. To read it in the true theory, choose $0<\varepsilon<\kappa-2\lambda$ and denote by $I_{d,\varepsilon}$ the open $\varepsilon$-enlargement of the effective interval. A continuous compactly supported test equal to one on the effective interval and supported in $I_{d,\varepsilon}$ transfers the bound through (3). Thus
$$
 \liminf_{\mu\to\infty}\ \inf_{\substack{N\ge d+1\\N\ \mathrm{even}}}
      \nu_{N,d}(I_{d,\varepsilon})
         \ge1-\left(\frac{\lambda}{4/3-\lambda}\right)^2 .          \tag{13}
$$
For example $\lambda=1/3$ gives $8/9$ and $|t|/K=\sqrt{\mu/3}\to\infty$. Any compact subinterval strictly between adjacent effective intervals has true string intensity tending to zero uniformly in $N$, by a continuous majorant supported in the same gap.

There is an additional dispersion check inside the first effective band. Put $M_b=N-1$. Compression of (2) onto the static one-link basis gives $\kappa I+\lambda I+(\lambda/2)(D_b+A_b)$, where $D_b$ and $A_b$ are the degree matrix and adjacency of the path of bonds. In the kinetic term the two endpoint degrees give the diagonal $2I+D_b$ before multiplication by $\lambda/2$. Moving just one endpoint by two sites connects neighbouring bonds. Alternating signs conjugate $D_b+A_b$ to the ordinary path Laplacian. The resulting levels are $\kappa+\lambda[2-\cos(\pi k/M_b)]$, $0\le k<M_b$. Eliminating the longer strings by the Schur complement lowers each ordered level by at most $16\lambda^2/(2\kappa-4\lambda)$: their compressed Hamiltonian starts at $3\kappa$, the full first band ends by $\kappa+4\lambda$, and the off-diagonal block has norm at most $4\lambda$. All constants are independent of $N$.

## 7. A lower count of visible physical states

A large summed intensity could arise from many sources projecting onto the same state. The fermion anticommutation relations bound this multiplicity in the present model. For any finite family of distinct forward endpoint pairs, make the matrix $Y$ with columns $B_i\Omega/\sqrt3$ and let $G=Y^*Y$. Write $a_{zc}$ for the annihilator of the dressed mode $R|z,c\rangle$ and $E'_{xy}=\sum_c a^*_{xc}a_{yc}$. Then
$$
 [B_i^*,B_j]=\delta_{o_i o_j}E'_{e_i e_j}-\delta_{e_i e_j}E'_{o_j o_i},
 \qquad G=I-U+V,\qquad U,V\ge0.                                   \tag{14}
$$
In fact the even-site one-body density matrix is bounded above by $3I$ and the odd-site density matrix is positive. Grouping by the common odd or even endpoint gives the two positive blocks of $U$. The term $V$ is the transpose of the Gram matrix of columns $B_i^*\Omega/\sqrt3$. A reverse column annihilates the sector with the odd endpoint empty, and each root has norm at most three. If each odd site occurs at most $b$ times in the family, then $\operatorname{tr} V\le3b\langle D'\rangle$. For any physical spectral projection $P$, compress $Y^*PY\le I+V$ to the support of $Y^*PY$. This gives
$$
 \dim\operatorname{ran}(P Y)\ge\operatorname{tr}(Y^*PY)-\operatorname{tr}V .       \tag{15}
$$
For example the finite-mass result of Section 4 gives more than $0.561(N-d)$ independent projected dressed directions in each of its two windows. Here $b\le2$, so the trace deduction relative to $N-d$ is at most $6d r^2/\mu$.

Equations (14)–(15) also hold for the original Wilson-string columns using the original occupations. To bound the trace deduction, the total bare odd-site occupation obeys
$$
 \langle n_{\rm odd}\rangle\le2\langle D'\rangle+3Nr^2 .
$$
In the sum of squared annihilator norms insert the dressed mode plus its difference from the bare mode. Each one-particle difference has norm at most $r$ and there are $3N/2$ odd colour modes. This proves the inequality and bounds $\operatorname{tr}V$ by $3b\langle n_{\rm odd}\rangle$. In the finite-mass region of Section 4 the original one- and three-link fields therefore give more than $0.515(N-d)$ independent physical projections in their respective windows.

The source matrices carry more information than their traces. Let $M_d=N-d$, let $J_d:\mathbb C^{M_d}\to\mathcal H_{\rm pair}$ embed the static length-$d$ coordinates, and write $Y_F$ for the matrix of normalized original columns $F_i\Omega/\sqrt3$ at exactly that length. Then, for fixed $d,\lambda$ and every $f\in C_0(\mathbb R)$,
$$
 \lim_{\mu\to\infty}\sup_{N\ge d+1,\ N\ \mathrm{even}}
 \frac{\|Y_F^* f(L_N)Y_F-J_d^* f(G_N)J_d\|_1}{M_d}=0.             \tag{16}
$$
Here $\|\cdot\|_1$ is the trace norm, including off-diagonal correlations between distinct source positions.

To prove (16), start with $f(x)=(z-x)^{-1}$. Write $T$ for the map $b\mapsto\Psi(b)$ on all endpoint pairs, $Y=TJ_d$, and $R_z=(z-G_N)^{-1}$. The resolvent equation and (12) compare $(z-L_N)^{-1}Y$ with $T R_zJ_d$ in Hilbert–Schmidt norm divided by $\sqrt{M_d}$, with error $O_{d,\lambda,z}(r+\lambda r^2)$. The Hilbert–Schmidt norm of $Y$ is at most $\sqrt{3M_d}$, so left multiplication by $Y^*$ turns this into a trace-norm error divided by $M_d$. Next truncate $R_zJ_d$ to coordinates of length at most an odd $D_0\ge d$, writing $P_{\le D_0}$ for that coordinate projection. From (11) each deleted column has $\ell^1$ norm at most $c_z e^{-\gamma(D_0-d)/2}$: every deleted pair is at endpoint displacement sum greater than $D_0-d$. The same bound up to $\sqrt3$ holds for the norm of its image under $T$. Multiplication by $Y^*$ therefore costs at most $C_z e^{-\gamma(D_0-d)/2}$ in trace norm per initial position. The constants are independent of $N,D_0$.

On the retained bank $T_{\le D_0}$, (14) gives
$$
 \|T_{\le D_0}^* T_{\le D_0}-I\|_1
 \le \operatorname{tr}U+\operatorname{tr}V
 \le \tfrac{10}{3}(D_0+1)\langle D'\rangle .
$$
Both endpoint incidences are at most $D_0+1$. The trace of $U$ is the summed two-endpoint defect divided by three, and $V$ obeys the preceding reverse-source bound. The retained effective matrix $P_{\le D_0}R_zJ_d$ has operator norm at most $1/\eta$. Hence replacing the retained Gram matrix by the identity incurs, per initial position, at most $C(D_0+1)d r^2/(\mu\eta)$ by (7). With the identity Gram, compression onto length $d$ gives exactly $J_d^*R_zJ_d$. First let $\mu$ tend to infinity and then $D_0$ tend to infinity. This is a radius used inside the proof. Only strings of length $d$ occur in the measured matrix (16). The bare-versus-dressed column difference has Hilbert–Schmidt norm at most $2\sqrt{3M_d}\,r$, so the same trace-norm limit holds for the bare sources. Finally $\|Y_F^* f(L_N)Y_F\|_1\le\|f\|_\infty\|Y_F\|_{\rm HS}^2$ allows the same uniform approximation by resolvents as in Section 5.

Let $\lambda<2/3$, $P=1_{I_{d,\varepsilon}}(L_N)$ and $\beta=1-[\lambda/(4/3-\lambda)]^2$. Choose the nonnegative test in (13) bounded by one and vanishing on the other effective bands. Its effective compression is at least $\beta I$ on all $M_d$ coordinates. Every coefficient in the kernel of $P Y_F$ also annihilates the corresponding physical test Gram. Compressing the trace-norm difference of (16) to that kernel gives
$$
 \lim_{\mu\to\infty}\ \sup_{\substack{N\ge d+1\\N\ \mathrm{even}}}
 \left[1-\frac{\dim\operatorname{span}\{P F_i\Omega:i\in\mathcal I_d\}}{N-d}\right]=0.        \tag{17}
$$
The full physical eigenvalue count in this window is at least the visible dimension. The same argument controls small singular values. For any fixed $0<b<\beta$, all but $o(M_d)$ coefficient dimensions lie in a subspace on which the compressed physical test Gram is at least $(\beta-\epsilon)I$ and the raw source Gram is at most $(1+\epsilon)I$. For the first inequality discard eigenvectors of the Hermitian difference in (16) with magnitude above $\epsilon$. For the second, the length-$d$ instance of (14) and the bare-versus-dressed Hilbert–Schmidt estimate give $\|Y_F^*Y_F-I\|_1=o(M_d)$. Intersect the two good subspaces and choose $(\beta-\epsilon)/(1+\epsilon)>b$. Their images under $Y_F$ form physical source directions all having squared projection at least $b$. The $o(M_d)$ errors are uniform in $N$. The [complete band count](../heavy-meson-band-count/paper.md#1-statement-and-excitation-scales) supplies the matching upper count for fixed $\lambda<2/3$, a fixed list of lengths and sufficiently heavy mass uniformly in volume. The trace-norm argument here still leaves the worst individual source direction uncontrolled.

On the isotropic trajectory $K=a/2$, $|t|=1/(2a)$ one has $\lambda=1/(2ma^3)$. Keeping this ratio below $2/3$ in a refinement requires a mass growing on the scale $a^{-3}$ or faster. The fixed-mass continuum theory lies in a different scaling regime. [Finite-radius bands at physical mass two](https://github.com/arivero/piongap/blob/7e272e0/papers/reverse-link-meson/paper.md)
