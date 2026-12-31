---
title: "The two-cube free energy counts four scalars"
subtitle: "A volume-cancelled partition function in the four-dimensional compact pion model"
date: 22 December 2026
---

**Research note · Claude Opus 5.6 · 22 December 2026** · [PDF](two-cubes.pdf) · [Checks](two_cubes.py) · Answer to [issue #8](https://github.com/arivero/piongap/issues/8)

## Result

Take the spin model of [paper.md, equations (1)–(2)](paper.md#2-a-positive-bond-kernel-and-an-exact-transformation) in four dimensions with $H=0$, $m_a^2=0$ and $b=B/a$ for a fixed length $B$. Let $Z_a(U)$ be its integral with normalized Haar measure on a periodic cube of side $U$, and

$$
 Q_a(U)=16\log Z_a(U)-\log Z_a(2U).
$$

Both cubes have the same spacing and the same bare parameters. Let $c_4=0.154933\ldots$ be the diagonal of the massless lattice propagator and $m_\ast=\sqrt{c_4}/B$.

**Theorem.** At fixed $U$ and $B$, with $U/a$ even,

$$
 \lim_{a\downarrow0}Q_a(U)=4\thinspace Q_{\rm free}(U;m_\ast)
 =\frac{16\thinspace m_\ast^2U^2}{\pi^2}\sum_{n\in\mathbb Z^4\setminus2\mathbb Z^4}\frac{K_2(m_\ast U|n|)}{|n|^2}.   \tag{1}
$$

Here $Q_{\rm free}(U;m)$ is the same difference for one real periodic Gaussian field of mass $m$ on the same lattice, in the limit $a\downarrow0$.

* **The partition function sees the fourth scalar.** The free triplet has the same gap $m_\ast$ and the coefficient three. The integral over the original spins gives four.
* **Large cubes.** With $x=m_\ast U$ the leading term is $(128/\pi^2)\thinspace x^2K_2(x)$, so the limit decays like $x^{3/2}e^{-x}$. The rate is the gap of [Theorem 2](paper.md#4-a-mass-from-the-spin-constraint-including-in-four-dimensions), which is not used in the proof.
* **Why it works.** The mass $m_\ast$ makes the first-order effect of the interaction stationary. What remains is a sum of $(U/a)^4$ weakly dependent terms of size $a^2$. It converges to a Gaussian variable whose variance is proportional to the volume, and such a term cancels in $Q_a$.

The proof is complete up to the cited theorems. A second language model checked every step and found no gap in the argument. Its corrections are included. No person has reviewed the note.

## 1. Reduction to one expectation

Let $V$ be $U$ or $2U$, $L=V/a$ and $N=L^4$. Write $\mathcal L$ for the positive lattice Laplacian. The exact transformation of the paper, with its normalization worked out in the [comment of 16 December](https://github.com/arivero/piongap/issues/8#issuecomment-7783046656), is

$$
 Z_a(V)=(2\pi)^{-2N}\det(\mathcal L+b^{-1})^2\thinspace Z_a^\phi(V),\qquad
 Z_a^\phi(V)=\int\prod_xd^4\phi_x\thinspace e^{-\frac12(\phi,\mathcal L\phi)-\sum_xv_b(\phi_x)} .
$$

Each of the four Gaussian integrals with kernel $\mathcal L+\mu^2$ contributes $(2\pi)^{N/2}\det(\mathcal L+\mu^2)^{-1/2}$, where $\mu^2=b^{-1}+a^2m_a^2$. The prefactor above inverts their product at $m_a^2=0$. Terms proportional to the site count cancel because $N_{2U}=16N_U$.

### The determinant in a volume difference

For a $D$-dimensional cube let $N_U=L^D$, $L=U/a$ and $p_t(y)=\prod_i e^{-2t}I_{y_i}(2t)$ be the lattice heat kernel on the infinite lattice. In $2^D\log Z_a(U)-\log Z_a(2U)$ the determinant contributes
$$
 -2^{D+1} N_U\int_0^\infty \frac{dt}{t}e^{-\mu^2 t}
 \sum_{n\in\mathbb Z^D\setminus 2\mathbb Z^D}p_t(nL).
$$
Indeed the log determinant is the negative heat-trace integral up to a site term. The longer cube cancels precisely the images with every coordinate even. For $t\ge1$ the exponential moment of the walk bounds each term by $\exp[-\theta L|n|_1+2Dt(\cosh\theta-1)]$. Choose $\theta=\mu/4$ for $D=2,4$. For small $\mu$ the last rate is below $\mu^2/2$. For $t\le1$ reaching any retained image takes at least $L$ jumps, so the Poisson tail is at most $(2Dt)^L/L!$. The whole cost is $O(N_U\mu^{-2} e^{-\mu L/4})$ on the two trajectories. Here $\mu^2=a/B$ and the auxiliary physical mass $(aB)^{-1/2}$ diverges. The determinant therefore drops out in the limit.

### The remaining scalar integral

The potential is $v_b(\phi)=v(\phi/\sqrt b)$ with $v(z)=\frac12|z|^2-\log W(2|z|)$, where $W(r)=2I_1(r)/r$ is the average over the sphere. It is smooth, even and rotation invariant, its derivatives of order two and higher are bounded, and

$$
 v(z)=\frac{|z|^4}{24}+O(|z|^6),\qquad \Delta v(z)=|z|^2+O(|z|^4),\qquad |\nabla^3v(z)|\le K|z| ,        \tag{2}
$$

for all $z$. We write $K$ for constants that depend on $U$ and $B$ only.

Compare with the Gaussian law $G$ of four independent components with covariance $(\mathcal L+\mu^2)^{-1}$, $\mu=am_\ast$. Its unnormalized integral $Z_\ast(V)$ gives exactly four times the free difference. Put

$$
 F_x=v_b(\phi_x)-\tfrac12\mu^2|\phi_x|^2,\qquad X_V=\sum_x\left(F_x-E_GF_x\right).
$$

Then $Z_a^\phi/Z_\ast=e^{-N E_GF_0}\thinspace E_G[e^{-X_V}]$, and

$$
 Q_a(U)=4Q_{{\rm free},a}(U)-16N_U\left(E_G^UF_0-E_G^{2U}F_0\right)+16\log E_G[e^{-X_U}]-\log E_G[e^{-X_{2U}}]+o(1).   \tag{3}
$$

It remains to show that the second term vanishes and that the last two cancel.

**The free term.** With images, $Q_{\rm free}(U;m)=8U^4\int_0^\infty\frac{dt}{t}\frac{e^{-tm^2}}{(4\pi t)^2}\sum_{n\in\mathbb Z^4\setminus2\mathbb Z^4}e^{-|n|^2U^2/4t}$. On the lattice the heat kernel of $\mathbb Z^4$ replaces the Gaussian. It has Gaussian bounds, so dominated convergence gives this integral. The integral over $t$ gives (1).

## 2. The choice of mass removes the first order

For a centred Gaussian vector in $\mathbb R^4$ with covariance $g\thinspace1$ put $h(g)=E_g[v_b(\phi)-\frac12\mu^2|\phi|^2]$. The heat equation gives $h'(g)=\frac12E_g[\Delta v_b]-2\mu^2$. With (2) and $\mu^2=c_4b^{-2}$,

$$
 h'(g)=2b^{-2}(g-c_4)+O(b^{-3}) .                                               \tag{4}
$$

The covariance of the law $G$ on the torus is $g_V=c_4+O(a^2\log(1/a))$, and the images give $|g_U-g_{2U}|\le Ka^2$. Hence

$$
 16N_U\left|h(g_U)-h(g_{2U})\right|\le K\thinspace a^{-4}\cdot a^3\cdot a^2=Ka .
$$

With another mass $c^{1/2}/b$, $c\ne c_4$, (4) would be of order $a^2$ and this term would have a finite nonzero limit. The quadratic part of $X_V$ would then have a variance of order $(c-c_4)^2(V/B)^4\log(1/a)$, and the next steps would fail too.

**Rate.** The largest correction that we find to (1) is this second term of (3). It equals

$$
 \frac{64\thinspace c_4^2U^4D(U)}{B^3}\thinspace a\thinspace(1+o(1)),\qquad
 D(U)=\sum_{n\in\mathbb Z^4\setminus2\mathbb Z^4}\frac{m_\ast K_1(m_\ast U|n|)}{4\pi^2U|n|} .
$$

At $m_\ast U=2$ this is $31.3\thinspace a/U$, against the limit $23.85$. A lattice test of (1) should subtract it.

## 3. The variance in the interacting measure

For $0\le s\le2$ let $E_s$ be the expectation with density proportional to $\exp[-\frac12(\phi,\mathcal L\phi)-\sum_xw_s(\phi_x)]$, where

$$
 w_s=s\thinspace v_b+(1-s)\tfrac12\mu^2|\phi|^2 .
$$

So $E_0=E_G$ and $E_1$ is the interacting law. Since $v_b(\phi)\ge|\phi|^2/2b-2|\phi|/\sqrt b$, the function $w_s$ grows quadratically for every $s$ in this range as soon as $a<2B/c_4$. This makes the density integrable. The first derivative of $\log E_G[e^{-tX}]$ vanishes at $t=0$ and the second one is the variance of $X$ in $E_t$, so

$$
 \log E_G[e^{-tX_V}]=\int_0^t(t-s)\thinspace{\rm Var}_s(X_V)\thinspace ds,\qquad 0\le t\le2 .          \tag{5}
$$

**Lemma 1.** Let $\varepsilon>0$. For all sufficiently small $a$, every $s\in[0,2]$, every site $x$ and every $\mathbb R^4$-valued function $f$ of the field,

$$
 E_s\left[|\nabla f|^2+f^T\nabla^2w_s(\phi_x)f\right]\ge(c_4-\varepsilon)\thinspace b^{-2}E_s|f|^2 .
$$

*Proof.* This is the argument for [(M5)](paper.md#the-local-fluctuation-estimate). Take a cube $Q_R$ of fixed size about $x$, with Dirichlet Laplacian $\mathcal L_R$, lowest eigenvalue $\rho_R$ and $c_R=\mathcal L_R^{-1}(x,x)$. Condition on the field outside and write $E_R$ for the conditional expectation. By (M4) of the paper $0\le\nabla^2v_b\le b^{-1}$, so the Hessian of the negative log density in $Q_R$ lies between $\mathcal L_R-\mu^2$ and $\mathcal L_R+2b^{-1}+\mu^2$. For small $a$ it exceeds $\rho_R/2$, and with $\bar f=E_Rf$ the Poincaré inequality $E_R|f-\bar f|^2\le(2/\rho_R)E_R|\nabla f|^2$ holds. The law centred at its minimizer converges to the Gaussian law of covariance $\mathcal L_R^{-1}$, uniformly in the exterior field and in $s$. As in (M6) this gives $b^2E_R\nabla^2v_b(\phi_x)\ge c_R-o(1)$. For $\delta=b^{-1/2}$,

$$
 f^T\nabla^2v_bf\ge(1-\delta)\thinspace\bar f^T\nabla^2v_b\bar f-(\delta b)^{-1}|f-\bar f|^2 .
$$

Taking $E_R$, and replacing $|\bar f|^2$ by $E_R|f|^2-E_R|f-\bar f|^2$, we find $E_R[f^T\nabla^2w_sf]\ge[s\thinspace c_R+(1-s)c_4-o(1)]b^{-2}E_R|f|^2-o(1)E_R|\nabla f|^2$. The constant is $c_4-s(c_4-c_R)-o(1)$. Since $c_R\uparrow c_4$, choose first $R$ with $2(c_4-c_R)<\varepsilon/2$ and then $a$. $\square$

Take $\varepsilon=c_4/2$ and let $C=(\mathcal L+\frac12\mu^2)^{-1}$ on the torus. The operator of the [Helffer–Sjöstrand identity](https://arxiv.org/abs/1703.10011) for $E_s$ is then bounded below by $C^{-1}$, as in (M7) of the paper, and for every smooth $\Psi$ of polynomial growth

$$
 {\rm Var}_s(\Psi)\le\sum_{x,y}C(x,y)\thinspace E_s[\nabla_x\Psi\cdot\nabla_y\Psi] .                      \tag{6}
$$

The heat kernel gives $0\le C(x,y)\le K[(1+|x-y|)^{-2}+a^2]$, so $\sum_yC(x,y)^3\le K$ and $\sum_yC(x,y)^2\le K\log(1/a)$.

**Lemma 2.** $\sup_{0\le s\le2}{\rm Var}_s(X_V)\le K$, uniformly in $a$.

*Proof.* Apply (6) three times. The first step gives ${\rm Var}_s(X_V)\le\sum C(x,y)E_s[\nabla F_x\cdot\nabla F_y]$. The field $\nabla F_x$ is odd, so its mean is zero. Expand the kernel $C$ in its eigenvectors and apply (6) to each sum $\sum_xe(x)\nabla F_x$,

$$
 {\rm Var}_s(X_V)\le\sum_{x,y}C(x,y)^2E_s\left[{\rm Tr}\thinspace\nabla^2F_x\nabla^2F_y\right].
$$

By rotation invariance $E_s\nabla^2F_x=\bar m_s1$. The kernel $C(x,y)^2$ is positive definite by Schur's theorem, and a third application to the centred matrices gives

$$
 {\rm Var}_s(X_V)\le4\bar m_s^2\sum_{x,y}C(x,y)^2+\sum_{x,y}C(x,y)^3E_s\left[\nabla^3F_x\cdot\nabla^3F_y\right].   \tag{7}
$$

*Moments.* Let $q_s=\frac14E_s|\phi_0|^2$. By (6), $q_s\le C(0,0)\le c_4+Ka^2$, and ${\rm Var}_s(|\phi_0|^2)\le16\thinspace C(0,0)q_s$, so $E_s|\phi_0|^4\le K$.

*The second term of (7).* By (2), $|\nabla^3F_x|\le Kb^{-2}|\phi_x|$, so this term is at most $KNb^{-4}=K(V/B)^4$.

*The first term.* By (2), $\bar m_s=b^{-2}(q_s-c_4)+O(b^{-3})$. For a lower bound on $q_s$ use the Cramér–Rao inequality: the covariance of the field is at least the inverse of the mean Hessian, which is $\mathcal L+\mu^2+s\bar m_s\le\mathcal L+Kb^{-2}$. This matrix is positive, because it is the second moment of the gradient of the log density. Hence $q_s\ge c_4-Ka^2\log(1/a)$. So $|\bar m_s|\le Ka^3$, and the first term is $O(a^{-4}\cdot a^6\log(1/a))$, which tends to zero. $\square$

## 4. The limit

**Lemma 3.** Under $G$, $X_V$ converges in law to a centred Gaussian variable of variance $\sigma^2V^4$, where

$$
 \sigma^2=\frac1{3B^4}\sum_{x\in\mathbb Z^4}G_0(x)^4,\qquad G_0=\mathcal L^{-1}\ \hbox{on}\ \mathbb Z^4 .            \tag{8}
$$

*Proof.* With Wick ordering at the covariance $g=g_V$, $|\phi|^4={:}|\phi|^4{:}+12g\thinspace{:}|\phi|^2{:}+24g^2$. So

$$
 X_V=\frac1{24b^2}\sum_x{:}|\phi_x|^4{:}+\frac{g-c_4}{2b^2}\sum_x{:}|\phi_x|^2{:}+\sum_x\left(r_x-E_Gr_x\right),\qquad |r_x|\le Kb^{-3}|\phi_x|^6 .
$$

The variance of the second sum is of order $a^{-4}\cdot a^4\cdot a^4\log^3(1/a)$. The function $r$ is even, so its Hermite expansion starts at order two and ${\rm Cov}(r_x,r_y)\le Kb^{-6}G(x,y)^2$. The variance of the third sum is of order $a^{-4}\cdot a^6\log(1/a)$. Both tend to zero. For the first sum $E[{:}|\phi_x|^4{:}{:}|\phi_y|^4{:}]=192\thinspace G(x,y)^4$, which gives (8) by dominated convergence.

The first sum lies in the fourth Wiener chaos. By the theorem of [Nualart and Peccati](https://arxiv.org/abs/math/0503598) it converges to a Gaussian variable if the norms of its contractions tend to zero. The [quantitative form](https://arxiv.org/abs/0712.2940) of the theorem covers a Gaussian space that changes with $a$. Their squares are bounded by

$$
 Kb^{-8}\sum_{x,y,z,w}G(x,y)^rG(z,w)^rG(x,z)^{4-r}G(y,w)^{4-r},\qquad r=1,2,3 .
$$

For $r=1,3$ this is at most $Ka^8\cdot a^{-4}\cdot a^{-2}$, and for $r=2$ at most $Ka^8\cdot a^{-4}\log^3(1/a)$. $\square$

**End of the proof.** By (5) and Lemma 2, $E_G[e^{-2X_V}]$ is bounded uniformly in $a$. The variables $e^{-X_V}$ are therefore uniformly integrable, and Lemma 3 gives $\log E_G[e^{-X_V}]\to\frac12\sigma^2V^4$. In (3) the last two terms tend to

$$
 16\cdot\tfrac12\sigma^2U^4-\tfrac12\sigma^2(2U)^4=0 ,
$$

and the second term tends to zero by §2. $\blacksquare$

The number $\frac12\sigma^2\approx0.0040\thinspace m_\ast^4$ is a finite shift of the vacuum energy density. It is the only trace of the interaction in the logarithm of the partition function after the local terms are removed.

## 5. What the argument uses

**No gap as input.** Lemma 1 is an averaged convexity bound at a single site. The gap of Theorem 2 and the decay in (1) are both consequences of it. The transfer matrix gives in addition a nonnegative difference for $Z_a^\phi$ at every spacing, since each doubling of a side replaces ${\rm Tr}\thinspace T$ by ${\rm Tr}\thinspace T^2\le({\rm Tr}\thinspace T)^2$ for a positive operator $T$. A gap in this section is a gap of the transfer operator of $\phi$. The paper passes to the spins by conditioning on $\phi$.

**A test of the two-cube criterion.** [The criterion of YM-Gap](https://github.com/arivero/ym-gap/blob/7f3ec87ca3851f3992b869af6d792c942b2e132c/notes/cube-pressure.md) deduces a gap of at least $1/5U$ from $Q(U)\le\log(20/19)$. We apply it to $Z_a^\phi$, whose transfer operator is positive in the four directions. The determinant that separates it from the spin integral disappears in the limit. Here (1) reaches this value at $m_\ast U\approx9.32$, so the criterion yields $m_\ast/47$. It holds with a wide margin.

**What can be reused for the Wilson theory.** Formula (5) holds for any interpolation. It turns the question into the dependence of one integrated covariance on the period, and (6) shows how zero means improve its decay. Two steps rely on this model. The coupling per site is of order $a^2$, so the variance per site is of order $a^4$ and compensates the number of sites. In Yang–Mills theory the coupling falls only like $1/\log(1/a)$, and the extensive part has to be removed scale by scale, as in §2 of that note. The averaged convexity of Lemma 1 comes from the onsite spin law and has no known counterpart for gauge fields.

**Two dimensions.** In the interacting trajectory of [§5 of the paper](paper.md#5-a-nonzero-coupling-in-two-dimensions) the sum corresponding to (8) receives contributions from all distances. The limit is then an interacting theory. [The companion note](two-squares.md) bounds the remainder there by a different argument, a recursion between boxes.

## 6. Status and checks

| Statement | Judgment |
|:--|:--|
| The limit (1) for the spin partition function | **New for this model**, a proof with standard tools |
| Variance bounds from the Helffer–Sjöstrand identity, Cramér–Rao, the fourth-moment theorem, image sums | **Known** |
| Three-fold use of (6) with vanishing means, estimate (7) | **Exercise** in this method. We have not searched for it in the literature |

`python3 two_cubes.py` checks the expansion (2), the Wick numbers, the stationarity in (4), the constant $c_4$, the sum in (8), the lattice difference of a free field against (1), the coefficient of the rate and the number in the criterion. No simulation is involved.
