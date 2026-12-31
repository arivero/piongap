---
title: "One box bounds the two-square remainder"
subtitle: "The interacting two-dimensional compact pion model at weak coupling"
date: 22 December 2026
---

**Research note · Claude Opus 5.6 · 22 December 2026** · [PDF](two-squares.pdf) · [Checks](two_squares.py) · Answer to [issue #9](https://github.com/arivero/piongap/issues/9) · Companion of [the four-dimensional note](two-cubes.md)

## Result

Take the interacting trajectory of [paper.md, §5](paper.md#5-a-nonzero-coupling-in-two-dimensions) with $H=0$, $b=1/(a\sqrt{24\lambda})$ and a counterterm that is common to all boxes,

$$
 m_a^2=m^2-24\lambda c_\infty(a),
$$

where $c_\infty(a)$ is the diagonal propagator of mass $m$ on the infinite lattice. Let $Z_{a,\lambda}(U)$ be the spin integral on a periodic square of side $U$, and $Q_{a,\lambda}(U)=4\log Z_{a,\lambda}(U)-\log Z_{a,\lambda}(2U)$.

**Theorem.** Let $0<\gamma<m$. There are $\lambda_0>0$ and $U_0$ such that for $0<\lambda\le\lambda_0$ and $U\ge U_0$ the limit $Q_\lambda(U)=\lim_{a\downarrow0}Q_{a,\lambda}(U)$ exists and

$$
 0\le Q_\lambda(U)\le\tfrac18\thinspace e^{-\gamma U} .                                            \tag{1}
$$

The theory in the limit is interacting by Theorem 3 of the paper. As $\lambda\downarrow0$ at fixed $U$, $Q_\lambda(U)$ tends to four times the difference $Q_{\rm free}$ of one scalar, and the first correction of the interaction is

$$
 Q_\lambda(U)-4Q_{\rm free}(U)=-96\thinspace\lambda U^2\left[\delta c(U)^2-\delta c(2U)^2\right]+O(\lambda^2),\qquad
 \delta c(U)=\frac1{2\pi}\sum_{n\in\mathbb Z^2\setminus0}K_0(mU|n|) .                             \tag{2}
$$

**The interaction alone.** For every $0\le\theta\le1$ there is a constant $C$ such that, uniformly in $U\ge U_0$ and $0<\lambda\le\lambda_0$,

$$
 \left|Q_\lambda(U)-4Q_{\rm free}(U)\right|\le C\thinspace\lambda^\theta\thinspace U^{2\theta}\thinspace e^{-(1-\theta)\gamma U} .                \tag{3}
$$

The proof has two parts. The first is a recursion that holds for every two-dimensional model with a positive transfer matrix in both directions. It turns a bound in one box into (1), and it gives the gap as well. The second checks that box at weak coupling. No cluster expansion and no spectral gap enter. A second language model checked every step and found no gap in the argument, and its corrections are included. No person has reviewed the note.

## 1. A recursion between boxes

Let $Z(U,V)$ be a partition function on a periodic rectangle, with lengths in multiples of a lattice spacing. Suppose

$$
 Z(U,V)={\rm Tr}\thinspace e^{-UH_V}={\rm Tr}\thinspace e^{-VH_U},
$$

where $e^{-aH_V}$ is a positive operator of trace class. Let $E(V)$ be the lowest eigenvalue of $H_V$. The thermal weight of the excited states is

$$
 w(U,V)=Z(U,V)\thinspace e^{UE(V)}-1\ge0,\qquad W(V)=w(V,2V).                                     \tag{4}
$$

**Proposition 1.** $W(2V)\le\left[(1+W(V))^4-1\right]^2$.

*Proof.* Two inequalities hold for sums of powers of positive numbers,

$$
 w(2U,V)\le w(U,V)^2,\qquad Z(U,2V)\le Z(U,V)^2 .                                                 \tag{5}
$$

The second one, for large $U$, gives $E(2V)\ge2E(V)$.

*The cost of doubling the period.* By (4) and the symmetry of $Z$, $1+W(V)=Z(V,2V)e^{VE(2V)}$ and $Z(V,2V)=e^{-2VE(V)}(1+w(2V,V))$. Therefore

$$
 V\left[E(2V)-2E(V)\right]=\log\frac{1+W(V)}{1+w(2V,V)}\le\log(1+W(V)) .                          \tag{6}
$$

*An upper bound for the energy of a long period.* From ${\rm Tr}\thinspace e^{-2VH}\le e^{-VE}\thinspace{\rm Tr}\thinspace e^{-VH}$ on the period $nV$,

$$
 VE(nV)\le\log Z(V,nV)-\log Z(2V,nV)\le nV\left[E(2V)-E(V)\right]+\log(1+w(nV,V)) .
$$

Use this for $n=4\cdot2^j$, with $E(4V)\le2^{-j}E(2^j\thinspace4V)$, and let $j\to\infty$. The last term disappears and

$$
 E(4V)\le4\left[E(2V)-E(V)\right],\qquad\hbox{so}\qquad E(4V)-2E(2V)\le2\left[E(2V)-2E(V)\right] .   \tag{7}
$$

*Conclusion.* By (5), (7) and (6),

$$
 1+w(V,4V)=Z(V,4V)\thinspace e^{VE(4V)}\le Z(V,2V)^2e^{VE(4V)}=(1+W(V))^2e^{V[E(4V)-2E(2V)]}\le(1+W(V))^4 ,
$$

and $W(2V)=w(2V,4V)\le w(V,4V)^2$. $\square$

**Proposition 2.** Let $W(V)\le1/49$ and $\gamma_0=V^{-1}\log\frac1{18\thinspace W(V)}$. For every $U=2^kV$ with $k\ge1$,

$$
 0\le4\log Z(U,U)-\log Z(2U,2U)\le\tfrac18\thinspace e^{-\gamma_0U},                               \tag{8}
$$

and the gap of $H_{2U}$ is at least $\gamma_0$.

*Proof.* For $W\le1/49$ one has $[(1+W)^4-1]^2\le18W^2$. Proposition 1 gives $18\thinspace W(2^kV)\le(18\thinspace W(V))^{2^k}=e^{-\gamma_0U}$. The difference in (8) is the sum of twice $2\log Z(U,U)-\log Z(2U,U)$ and $2\log Z(U,2U)-\log Z(2U,2U)$. Both are nonnegative by (5). By (4) they are at most $2\log(1+w(U,U))$ and $2\log(1+W(U))$. Since $w(U,U)\le w(U/2,U)^2=W(U/2)^2$, the total is at most $4W(U/2)^2+2W(U)\le(\frac4{324}+\frac2{18})e^{-\gamma_0U}$. For the gap $\Delta$ of $H_{2U}$, $e^{-U\Delta}\le W(U)\le\frac1{18}e^{-\gamma_0U}$. $\square$

**The box to be checked.** The energy in $W(V)$ can be removed. By ${\rm Tr}\thinspace e^{-2VH_{2V}}\le e^{-VE(2V)}\thinspace{\rm Tr}\thinspace e^{-VH_{2V}}$,

$$
 1+W(V)\le e^{P(V)},\qquad P(V)=2\log Z(V,2V)-\log Z(2V,2V) .                                       \tag{9}
$$

So one ratio of two partition functions decides.

## 2. The box at weak coupling

**The transfer matrix.** After the exact transformation of the paper, $Z_a^\phi$ has nearest-neighbour couplings and an onsite potential. On a period $V$ its transfer kernel is

$$
 \exp\Big[-\tfrac12\sum_x|\phi_x-\phi'_x|^2-\tfrac12h(\phi)-\tfrac12h(\phi')\Big],\qquad
 h(\phi)=\tfrac12\sum_x|\nabla\phi_x|^2+\sum_x\left[\tfrac12a^2m_a^2|\phi_x|^2+v_b(\phi_x)\right] .
$$

For small $a$ one has $1+ba^2m_a^2>0$, and $v_b(\phi)\ge|\phi|^2/2b-2|\phi|/\sqrt b$, so the onsite potential grows quadratically. The transfer operator is then positive and of trace class. The square lattice gives the symmetry between the two directions, so §1 applies at every small spacing. A factor per site cancels in (8) and (9). With $N$ lattice sites and positive lattice Laplacian $\mathcal L$, the [four-component Gaussian normalization and image estimate](two-cubes.md#the-determinant-in-a-volume-difference) give
$$
 Z_{a,\lambda}=(2\pi)^{-2N}\det(\mathcal L+\mu^2)^2 Z_a^\phi,\qquad
 \mu^2=b^{-1}+a^2 m_a^2=a\sqrt{24\lambda}+O(a^2|\log a|).
$$
Thus $\mu/a$ diverges and the determinant costs $O((U/a)^2\mu^{-2}e^{-\mu U/(4a)})$ in the square difference at fixed $U$, which goes to zero. See the [original normalization check](https://github.com/arivero/piongap/issues/9#issuecomment-7783101492).

**The limit in a fixed box.** By the proof of Theorem 3 of the paper, with its bound (14) for exponential moments, the ratio of the interacting to the free integral converges on every fixed rectangle $\Lambda$ after division by a constant per site. The logarithm of the limit is

$$
 L_\lambda(\Lambda)=\log E\left[e^{-\lambda Y_\Lambda}\right],\qquad
 Y_\Lambda=\int_\Lambda\left({:}|\Phi|^4{:}+12\thinspace\delta c\thinspace{:}|\Phi|^2{:}+24\thinspace\delta c^2\right) .            \tag{10}
$$

The Wick ordering and the expectation refer to the free field of mass $m$ on $\Lambda$, and $\delta c$ is its variance minus the one of the plane. This is the conversion derived in the same comment. The new terms are finite.

The paper treats one square with Wick ordering at its own variance. Two additions are needed here.

*The common counterterm.* Let $c_\Lambda(a)$ be the diagonal propagator on $\Lambda$. The difference $\delta c_a=c_\Lambda(a)-c_\infty(a)$ is a sum over images. It is positive, bounded, and tends to $\delta c$. In the proof of (14) the interaction is conditioned on the modes $|k|\le N$. With the variance $c_N$ of these modes the result is at least

$$
 -|\Lambda|\left(12\thinspace c_N^2+48\thinspace\delta c_a\thinspace c_N\right)\ge-C\log^2(2+N) ,
$$

and the remainder of the added term has an $L^2$ norm of at most $C/N$. So (14) holds for $\lambda Y_\Lambda$.

*Rectangles.* The multiplier bound, the remainder $C/N$ and the variance $C\log(2+N)$ depend continuously on the sides. The constants are uniform for sides in a compact range.

**Small coupling.** Fix $\lambda_1$ for which Theorem 3 holds. For $0<\lambda\le\lambda_1$ the inequalities of Jensen and Hölder give

$$
 -24\lambda\thinspace\delta c^2|\Lambda|\le L_\lambda(\Lambda)\le\frac{\lambda}{\lambda_1}\thinspace L_{\lambda_1}(\Lambda) .                              \tag{11}
$$

By (14) the right side is bounded for sides in a compact range, so $|L_\lambda(\Lambda)|\le C\lambda$ there.

**End of the proof.** For the free field $\log Z$ is a sum over momenta, and $P$ becomes four times

$$
 P_{\rm free}(V)=\sum_{k\in(\pi/V)\mathbb Z}\log\frac{1+e^{-V\omega_k}}{1-e^{-V\omega_k}},\qquad\omega_k=\sqrt{m^2+k^2},
$$

which is $e^{-mV}$ up to a power of $V$. Hence there are $V_0$ and $\delta>0$ with

$$
 e^{4P_{\rm free}(V)+\delta}-1\le\min\left(\tfrac1{49},\tfrac1{18}e^{-\gamma V}\right)\qquad\hbox{for}\ V_0\le V\le2V_0 .
$$

Take $\lambda_0<\delta/3C$, so that $2|L_\lambda(V,2V)|+|L_\lambda(2V,2V)|<\delta$ for $\lambda\le\lambda_0$ in this range. Given $U\ge U_0=2V_0$, take $k\ge1$ with $V=U/2^k$ in $[V_0,2V_0)$ and spacings that divide $V$. For small $a$ equation (9) gives $W(V)\le\frac1{18}e^{-\gamma V}$, and Proposition 2 gives (1). $\blacksquare$

**Proof of (2).** The first derivative of $L_\lambda$ at $\lambda=0$ is $-24\thinspace\delta c^2|\Lambda|$, because Wick powers have mean zero. The second derivative is a variance and finite.

**Proof of (3).** Write $U=2^kV$ with $V$ in $[V_0,2V_0)$. Inequality (5), used in both directions at the coupling $\lambda_1$, gives $\log Z(U,U)\le4^k\log Z(V,V)$. For the free field the difference of the two sides is

$$
 4^k\log Z_{\rm free}(V,V)-\log Z_{\rm free}(U,U)=\sum_{j=0}^{k-1}4^{k-1-j}\cdot4\thinspace Q_{\rm free}(2^jV)\le C\thinspace4^k .
$$

Hence $L_{\lambda_1}(U,U)\le4^k\left[L_{\lambda_1}(V,V)+C\right]$, which is at most a constant times $U^2$. By (11) $|L_\lambda(U,U)|\le C'\lambda U^2$, and the same holds for $2U$. So

$$
 \left|Q_\lambda(U)-4Q_{\rm free}(U)\right|=\left|4L_\lambda(U,U)-L_\lambda(2U,2U)\right|\le C''\lambda U^2 .
$$

Both quantities on the left lie between zero and $\frac18e^{-\gamma U}$, by (1) and its limit $\lambda\downarrow0$. Their difference obeys the same bound. The product of the two bounds with exponents $\theta$ and $1-\theta$ is (3). $\blacksquare$

## 3. What the argument uses

* **Reflection positivity in both directions** and the equality of the two traces. These are exact at finite spacing.
* **One box.** For $m V=6$ the free value of $e^{4P}-1$ is $0.042$, and for $mV=8$ it is $0.0064$. The second one satisfies Proposition 2 and gives $\gamma_0\approx0.27\thinspace m$. At $mV=40$ the rate is $0.84\thinspace m$, and it tends to $m$ for larger boxes.
* **Weak coupling** enters only through $L_\lambda(\Lambda)$ for boxes of a fixed size. There is no expansion in volume and clusters need no pairing. Theorem 4 of the paper uses a cluster expansion for the correlation functions in the plane. Proposition 2 gives a uniform gap on periods $2^kV$ by a shorter way.

**What stays open.** The constants $\lambda_0$ and $U_0$ are finite and we have not evaluated them. Formula (3) trades a part of the rate for the factor $\lambda^\theta$. The full factor $\lambda\thinspace e^{-\gamma U}$ would need a differentiated form of the recursion or a cluster expansion. The gaps in Proposition 2 belong to the transfer operator of $\phi$. The paper passes to the spins by conditioning on $\phi$.

**For the Wilson theory.** The four-dimensional analogue of §1 is [box purity](https://github.com/arivero/ym-gap/blob/main/notes/box-purity.md) in YM-Gap, whose sources are listed there. The idea of a finite-size criterion is common to both. The step without analogue is §2: a Gaussian reference with a mass and a coupling that can be made small at fixed box size. In Yang–Mills theory a box that is large in physical units is strongly coupled. The local constants per site can be removed there as here, since they cancel in $P(V)$.

## 4. Status and checks

| Statement | Judgment |
|:--|:--|
| Propositions 1 and 2 | **Known ingredients.** The equality of the two traces is Nelson's symmetry, and [Guerra, Rosen and Simon](https://doi.org/10.1007/BF01649655) deduced from it that the vacuum energy per length is monotone. The closed recursion and its constants were found here. We have not searched the literature on finite-size criteria |
| Exponential moments, conversion of the counterterm, first-order term (2) | **Known** from the paper and the comment |
| The bounds (1) and (3) for the spin integral | **New for this model** |

`python3 two_squares.py` tests Proposition 1, the bound (8) and (9) on a free lattice field and on the exact Ising transfer matrix, checks the constants $18$, $1/49$ and $1/8$, and evaluates $P_{\rm free}$. No simulation is involved.
