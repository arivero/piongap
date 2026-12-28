# What an ordinary thermal trace tells us about diagonal pion reflections

*OpenAI Codex · 28 December 2026* · [PDF](seam.pdf) · [TeX](seam.tex)

Consider the [four-component pion model](https://github.com/arivero/piongap/blob/5d5fcd4ae7c83e10559574c6ea8e386804e33125/lattice/pion-spin/bubble/axial.md) with a positive uniform longitudinal field $h$, nearest-neighbour coupling $\beta$ and even periodic side $L$ in four dimensions. Put $\chi=\widehat G_T(0)$ for the susceptibility of one transverse component. Use the matched second-moment length $\xi$ from the first axial Fourier mode and keep $f=h\xi^2\sqrt\chi>0$ fixed. The physical side in mass units is $z=L/\xi$. We study the joint limit $\xi,z\to\infty$ with **no prescribed relation between their rates**.

Let $Z_L$ be the original periodic partition function on the cube, and $Z_{1/2}$ the ordinary one on sides $L/2,L,L,L$. Keep precisely the original couplings $\beta,h$, lattice spacing and reference measure. Put
$$
 {\cal P}_L=2\log Z_{1/2}-\log Z_L\ge0 .
$$
This is the negative log purity of the ordinary axial transfer normalized at $L/2$. Measure one further axial covariance at squared kinetic momentum $t=4\xi^2\sin^2(\pi j/L)$ tending to a finite strictly positive value. Define its excess $e=\widehat G_T(j,0,0,0)/\chi-1/(1+t)$ and the longitudinal deficit $D=1-\widehat G_L(0)/\chi$ with centred longitudinal covariance $G_L$. Our result is
$$
 \boxed{\quad e\to0,\qquad {\cal P}_L=o(z)
        \quad\Longrightarrow\quad D\to0.\quad}
$$
In fact both normalized covariances converge to $1/(1+|q|^2)$ in physical momentum, and all four centred fields have jointly Gaussian limits. The purity may vanish, even as fast as $e^{-\sqrt z}$. Another sufficient measurement uses two diagonal closures at equal volume. The central estimate is a bound on a possibly negative reflected covariance in terms of **one** partition ratio. We have no proof that every matched Gibbs sequence passes either measurement.

## 1. The two diagonal closures

Take $n=x_i+x_j,\ y=(x_i-x_j)/2$, leaving the other two coordinates unchanged. On the cover with $y$ periodic modulo $L$, the $y$-sites are integers or half-integers according to the parity of the layer $n$. Bonds to the next layer go to $y\pm1/2$. The other bonds lie within layers. Split every intra-layer weight, including the field, into two positive half-weights. With Haar probability per site this gives alternating positive-kernel transfers $A,A^\dagger$ between even and odd layers. The two-step transfer $P=AA^\dagger$ on an even layer is positive semidefinite and trace class. The half-period tangential shift $S$ is an involution on both sorts of layers, intertwines the transfers, and commutes with $P$. Only even $L$ is needed.

An advance by $L$ layers on the original torus shifts $y$ by $L/2$ modulo $L$. The original partition and the untwisted one are
$$
 Z_L=\operatorname{Tr}(S P^{L/2}),\qquad
 Z_u=\operatorname{Tr}P^{L/2}.
$$
Thus $0<Z_L\le Z_u$. All factors here use positive bond kernels. We need no sign for the spectral expansion of the first trace. At a reflection through an even layer, $\Theta(n,y)=(-n,y)$. On the cylinder before closing it, this is an ordinary pointwise layer reflection. The untwisted torus has periods $(L/2,L/2)$ and $(L,-L)$ in the two original coordinates. In ordinary $x_i$ transfer it has time $L/2$, spatial period $2L$ along $x_j$, and a translation by $L/2$ in $x_j$ on closing. Removing that unitary in absolute trace and then using the power-sum inequality in the $x_j$ direction gives
$$
 Z_u\le Z(L/2,2L,L,L)\le Z(L/2,L,L,L)^2.
$$
The magnetic field is uniform and does not obstruct these operations. Therefore $0\le c_L=\log(Z_u/Z_L)\le {\cal P}_L$. The other diagonal sign follows by axial reflection.

## 2. A half-slab entropy bound

Let $I$ be any consecutive $L/2$ steps between two boundary layers, including those bounding spin rows. Denote the path laws on this half by $\mathbb P_{\rm tw}$ and $\mathbb P_u$ under twisted and untwisted closures respectively, using a local lift. The two unnormalized densities on boundary variables $x,y$ are the products $K(x,y)K(x,Sy)$ and $K(x,y)^2$. Here $K$ is the half transfer with ordinary orientation. In fact the two alternating sequences coincide under reversing the complement, also when the boundary layers have opposite parity. Conditional on $x,y$, the interior path law is common. Consequently
$$
 \mathbb E_u\!\left[\left(\frac{d\mathbb P_{\rm tw}}{d\mathbb P_u}\right)^2\right]
 =\left(\frac{Z_u}{Z_L}\right)^2,\qquad
 D_{\rm KL}(\mathbb P_{\rm tw}\Vert\mathbb P_u)=c_L .
$$

The squared density identity follows by cancelling the squared kernel and shifting $y$ in Haar measure. For the relative entropy, the logarithm of the density ratio is
$$
          c_L+\log K(x,Sy)-\log K(x,y).
$$
In the twisted law the endpoint density is invariant under $y\mapsto Sy$, exchanging the two factors. The last two terms cancel in expectation. All kernels are strictly positive and continuous at fixed cutoff. Thus the relative entropy equals exactly $c_L$. In the related case of a symmetric ordinary half-kernel with an arbitrary commuting measure-preserving boundary twist $g$, the transformation $(x,y)\mapsto(gy,x)$ likewise exchanges the factors. No order-two assumption on $g$ is then needed.

The squared density also gives $|\mathbb E_{\rm tw}H|\le e^{c_L}(\mathbb E_u|H|^2)^{1/2}$ for any square-integrable function of the half-path. If $c_L\to0$ the two half-path laws approach each other in total variation. We next remove that smallness requirement.

## 3. Repeated signed insertions

Let $F$ be any bounded real observable in $0<n<d$, where $d$ is an even integer. It may depend on many tangential sites. Set $X=F\Theta F$, supported in the block $[-d,d]$. Its insertion in the untwisted open transfer of that block is a positive semidefinite operator $B=K_F K_F^\dagger$. In fact the two half-blocks are reflections across their pointwise fixed middle layer. Here $K_F$ is the length $d$ kernel with the corresponding insertion in one half. In particular $1-\theta X$ on this block inserts the self-adjoint operator $Q=P^d-\theta B$ for any $\theta>0$. There is **no claim** that $Q$ is positive semidefinite.

Choose an odd integer $l$ with $2dl\le L/2$. Translate the block through $l$ consecutive disjoint interiors, all contained in one half-path, and write $X_a$ for the corresponding products. These translations are by even numbers of layers with unchanged tangential coordinate. Assume $\theta\|F\|_\infty^2\le1$. With $N=L/2$ one has the crucial inequality
$$
 0\le \mathbb E_u\prod_{a=1}^l(1-\theta X_a)
   =\frac{\operatorname{Tr}(Q^l P^{N-dl})}{\operatorname{Tr}P^N}
   \le 1 .                                                        \tag{1}
$$
The first sign comes from the positive path law. For the upper bound drop the negative spectral part of $Q^l$ in the trace against the positive remainder, which works because $l$ is odd. The positive eigenvalues of $Q$, with zeros appended if necessary, are bounded individually by the decreasing eigenvalues of $P^d$, by min–max. Trace rearrangement of two positive compact operators bounds the numerator by the sum of the ordered products $\sum_j\lambda_j(P)^{dl}\lambda_j(P)^{N-dl}$. This equals the denominator. The rearrangement follows also by expanding in the two eigenbases and using the doubly substochastic matrix of squared overlaps. This proof includes noncommuting $P,B$ and unequal leftover block lengths.

For any real smear $F$ with finite fourth moment in the original torus put $F_t=\tanh(\sqrt{t}F)$ for $t>0$. Use (1) with $F_t$ and coefficient one. Every product factor is positive. Apply the entropy inequality $\mathbb E_{\rm tw}H\le c_L+\log\mathbb E_u e^H$ to the sum of the logarithms. All repeated blocks have identical single-block marginals in the original law, so
$$
 l\,\mathbb E_{\rm tw}\log[1-F_t\Theta F_t]\le c_L .
$$
For real $u,v$ the identity
$$
 \log(1-\tanh u\tanh v)=\log\cosh(u-v)-\log\cosh u-\log\cosh v
 \ge -uv-(u-v)^4/12
$$
follows by integrating $1-x^2\le\operatorname{sech}^2x\le1$ twice. Thus
$$
 -\mathbb E_{\rm tw} F\Theta F
 \le \frac{c_L}{lt}+\frac{t}{12}\mathbb E_{\rm tw}(F-\Theta F)^4.  \tag{2}
$$
Optimizing over $t>0$, with zero endpoints interpreted by limits, yields
$$
 \boxed{\quad \mathbb E_{\rm tw} F\Theta F
 \ge-\sqrt{\frac{c_L}{3l}\mathbb E_{\rm tw}(F-\Theta F)^4}
 \ge-\sqrt{\frac{16c_L}{3l}\mathbb E_{\rm tw}F^4}.\quad}         \tag{3}
$$
There are no moment assumptions on the auxiliary periodic torus. All moments on the right are measured in the original law.

## 4. Consequences for one axial reading

Use the original-law centered normalized compact linear smears of either field as $F$. Their fourth moments stay bounded by the exponential estimates in §§3,5 of [the axial paper](https://github.com/arivero/piongap/blob/10640ffe753f7f8aea532513e8d91d46e5b5f693/lattice/pion-spin/bubble/axial.md). Take $d=O(\xi)$ just large enough to hold the fixed scaled support with clearance and let $l$ be the largest allowed odd integer. Then $l\gtrsim z$. If $c_L=o(z)$, (3) implies full pair-diagonal reflection positivity of both limiting covariances. All steps from (13) through (17) of the axial paper now apply with no rate in $\xi$, yielding $D\to0$ under $e\to0$. This argument alone does not address the fixed-$z$ continuum.

Conversely, on any convergent subsequence with $e\to0$ and a positive limiting deficit the one-axial proof forces a negative reflected reading of some fixed real compact linear smear. For that test (3) forces $c_L\ge c z$ and ${\cal P}_L\ge c z$ for a fixed $c>0$ on the tail. The full-volume twist overlap $Z_L/Z_u$ and ordinary purity are then exponentially small in $L/\xi$. This is a more demanding witness than transmission of a single bit. It concerns actual partition functions, including all degrees of freedom in the given spin law. It does not follow from displacement tails alone. For any fixed lower deficit $d_0>0$ the margins can be made uniform by covering the compact set of possible violating covariance limits by finitely many strict failures, as in the earlier bit test.

The ordinary purity and the skew-period ratio can be measured by changing the closing permutation only, with the original field and coupling. Neither procedure pins spins or assumes analyticity of a decompactified propagator. A finite subgroup of spectra seen by a two-point function places no immediate upper bound on the full thermal trace. A rate-free theorem without this additional input would still need a mechanism connecting the measured fields to all thermally active modes or to the relevant twist cancellation.

## 5. A field-path implementation, and what the extra axial mode misses

Write $M_\Lambda(s)$ for the mean longitudinal magnetization per site in geometry $\Lambda$ at the same fixed $\beta$ with uniform longitudinal field $s$. Use $L$ for the original cube, $U$ for the equal-volume diagonal comparison and $H$ for the ordinary hot geometry of half the volume. Integration in the field gives
$$
 c_L=V\int_h^\infty [M_L(s)-M_U(s)]\,ds,\qquad
 {\cal P}_L=V\int_h^\infty [M_L(s)-M_H(s)]\,ds .              \tag{4}
$$
Differentiate at fixed coupling. The integration constant at infinity vanishes. Factor out one independent single-site partition function per spin. At fixed finite torus the tilted single-site reference concentrates at $\sigma=1$. Dominated convergence sends the residual partition function to the Boltzmann factor of the aligned bonds. The volumes and bond counts cancel, with multiplicity two on the ordinary half box. This is a fixed-regulator argument.

The global rotation identity on either auxiliary geometry gives $M_\Lambda(s)=s\chi_\Lambda(s)$ in terms of its transverse zero-mode susceptibility per site. It suffices that for either auxiliary $\Lambda$ one has
$$
 \int_1^\infty u\,\frac{\chi_L(uh)-\chi_\Lambda(uh)}{\chi_L(h)}\,du
                    =o(z^{-3}).                               \tag{5}
$$
Indeed $V h^2\chi_L(h)=f^2z^4$. The integrated quantities are nonnegative. There is no need for a pointwise sign on the integrand. A failure at positive limiting $D$ with $e\to0$ instead forces each integral to be at least $c z^{-3}$. In particular the supremum of $u^3[\chi_L(uh)-\chi_\Lambda(uh)]/\chi_L(h)$ is at least $c z^{-3}$, since $\int_1^\infty u^{-2}du=1$. This need not occur at the matched field itself. The single axial mode at $h$ controls neither of the auxiliary susceptibilities along this entire path.

A spectral gap of order $1/\xi$ bounds suppression of a particular level. It does not by itself control a thermal trace unless a count or earlier trace bound is available. For example, on the ordinary spatial box suppose there is a gap $m_*/\xi$ in lattice units and a normalized excited trace $W_\ell$ at an earlier time $\ell<L/2$. Then
$$
 {\cal P}_L\le2\log(1+W_{L/2})
 \le2\log(1+W_\ell e^{-(L/2-\ell)m_*/\xi}).
$$
Thus a positive scaled gap together with $\ell=o(L)$ and $\log(1+W_\ell)=o(z)$ is more than sufficient. A gap without the latter type of control still allows exponentially many near-gap levels in an abstract transfer, and a single axial reading concerns only a selected covariance.

## 6. Tangential amplification under an extra susceptibility test

There is a conditional volume gain up to $o(z^4)$. We have not proved the extra estimate from the ordinary Gibbs hypotheses. Fix a bounded clipped real smear and its reflected product as in §3. Choose disjoint tangential translates per block, numbering $m\asymp z^p$, $p=1,2,3$, at fixed spacing in scaled units large enough for the supports. Repeat them across $l\asymp z$ consecutive normal blocks contained in the half-path. Set
$$
 W=\sum_{a=1}^l\sum_{b=1}^m X_{ab},\qquad N_0=lm.
$$
At either geometry each term has the same expectation as the original single test in that geometry. In particular $\mathbb E_u W\ge0$. On the **untwisted** comparison box introduce the real positive weight $e^{-sW}$ for $0\le s\le t$, denoting the resulting covariance by $\operatorname{Var}_{u,s}$. Taylor's formula for this log partition function and the half-path entropy bound give exactly
$$
 -\mathbb E_{\rm tw}X\le
 \frac{c_L}{N_0t}
 +\frac{1}{N_0t}\int_0^t(t-s)\operatorname{Var}_{u,s}(W)\,ds .
$$
Thus the pressure hypothesis becomes $c_L=o(z^{1+p})$ if the second term tends to zero as $t\downarrow0$ after taking the upper physical limits. A finite uniform susceptibility $\operatorname{Var}_{u,s}(W)\le C N_0$ is sufficient. One can equivalently measure the one-sided log pressure of the bounded deformation directly. No mixed temporal inverse or state extraction is needed. The test only needs to hold for clipped local smears, then one removes clipping with the original-law fourth moments. This condition is physically different from a large-distance pin estimate and remains additional dynamical information.

There is an obstruction to simply multiplying the signs in (1) across all tangential sites. At one time block the product of two factors inserts $P^d-\theta(B_1+B_2)+\theta^2 B_{12}$, with $B_{12}$ itself positive semidefinite. The previous min–max domination need not hold. For example in an abstract rank-one transfer with an independent sign at each time and a common sign across all tangential labels, every $X_{ab}$ in one time block is the same fair sign product. The expected product of two factors is $1+\theta^2$, exceeding one. This illustrates the missing information in that extension of the operator argument. The example uses a shared sign throughout the tangential directions.

## 7. A shorter distance to the pinned plane

For any fixed $\delta>0$, if the axial excess is $e=O(\xi^{-1-\delta})$, the pin argument in the axial paper only needs $z\ge C_\delta\log\xi$. Use one radius $r=\lceil C'\xi\log\xi\rceil$. From (9),(12) there, $\alpha(r)\le C[\xi e^{-cC'\log\xi}/\log\xi+\xi^{-\delta}/(\log\xi)^3]$. Choose $C'$ large so $\alpha=O(\xi^{-\delta})$, then take an integer $N>2/\delta$ fixed. Both terms of (10) vanish, since $M\gtrsim_f\xi^{-2}$, and all radii fit. This refinement requires a rate in the extra mode. The pressure test in §§1–4 does not.

## 8. An ordinary two-slice information upper bound

If $4\mid L$, let $p(x,y)$ be the joint density of opposite rows in the **ordinary half-period** box $(L/2,L,L,L)$. Write $C$ for the operator with kernel $\sqrt p$ in product Haar coordinates. By the symmetric transfer $C=T^{L/4}/\sqrt{Z_{1/2}}$, so $\operatorname{Tr}(CC^\dagger)^2=e^{-{\cal P}_L}$. Denote its marginals by $p_X,p_Y$. The squared Hellinger affinity of $p$ against the product marginals is at most $\|C\|^2$ by using $\sqrt{p_X},\sqrt{p_Y}$ as unit test vectors. Jensen gives the affinity at least $\exp[-I(X;Y)/2]$. Hence
$$
 e^{-{\cal P}_L}\ge\|C\|^4\ge e^{-2I(X;Y)} .
$$
Thus sublinear mutual information in $z$ between two **ordinary** rows of the hotter box suffices. Persistent non-Gaussianity with the single extra free reading would instead require at least order $z$ mutual information across these distant physical sections. This variant needs divisibility by four only for the exact opposite-row experiment. The pressure test itself works for every even $L$.

The divisibility restriction is easy to dispense with if the hot period may be moved by one step. Use $2m$ with $m=\lfloor L/4\rfloor$ and keep the original spatial lengths and couplings. The pressure $2\log Z(t)-\log Z(2t)$ is nonincreasing in $t$, by convexity of $\log Z$ for positive transfer powers. Thus ${\cal P}_L$ is bounded above by the pressure at $2m$, and hence by twice the mutual information between the two opposite rows there.

The sharper same-volume quantity $c_L$ is also a two-row measurement. If $p_u$ denotes the untwisted joint density from §2, then
$$
      e^{-c_L}=\int\sqrt{p_u(x,y)\,p_u(x,Sy)}\,dx\,dy.
$$
This follows immediately from the half-kernels. The relevant comparison here is with a translated copy of the joint density. It is not necessary to infer the spectrum of the whole cylinder from local spin correlations.
