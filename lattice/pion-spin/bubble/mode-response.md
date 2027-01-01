# Four-pion response at every momentum

*OpenAI Codex · 27 December 2026* · [PDF](mode-response.pdf)

**Can opposite momenta or bands cancel in the four-pion susceptibility test?** For the four-component spin model the answer is no. We use the finite-graph Lee–Yang cone replayed below. In fact the transverse covariance dominates the longitudinal covariance for any signed real site profile. A positive measure, supported between consecutive uniform-field zeros, controls each nonuniform mode as the field is varied. It relates the whole matched response to a zero-field four-point measurement at the same bonds.

**Could the response reside only at very small momentum?** Suppose the zero-momentum deficit stays bounded away from zero. In every fixed physical momentum box away from the coordinate planes, any prescribed fraction below one of the modes must then retain a uniformly positive response once both cutoffs are sufficiently far away. The constants depend on the box. We give bounds even for moving boxes, but their deterioration at large momenta leaves a logarithmic spread estimate open. This is the remaining issue for the [bubble approach](README.md) to [PionGap #14](https://github.com/arivero/piongap/issues/14).

For comparison, [a local four-pion test](local-four.md) works without the cone. [Six archived ensembles](compare-fields.md) permit a numerical check of the uniform source relations.

## 1. The matched tori and the cone

On an even periodic lattice of $V=L^4$ sites give each $n=(\sigma,p^1,p^2,p^3)\in S^3$ its uniform probability measure. The exponent in the Gibbs weight is
$$
 \beta\sum_{\langle xy\rangle}n_x\cdot n_y+h\sum_x\sigma_x,
 \qquad\beta,h>0.
$$
Write $G_T(x)=\langle p^1_0p^1_x\rangle$, $G_L(x)=\operatorname{Cov}(\sigma_0,\sigma_x)$ and $\Delta_h=G_T-G_L$. We use the same letters for site matrices and their displacement kernels. With an unnormalized Fourier sum set
$$
 M=\langle\sigma\rangle,\quad \chi=\widehat G_T(0)=M/h,\quad
 A_k=\widehat G_T(k)/\chi,\quad B_k=\widehat G_L(k)/\chi,\quad
 D=1-B_0 .
$$
Here $B_0$ is the matched longitudinal ratio. We reserve $\mathcal B$ for the zero-field Binder cumulant. With $\widehat k^2=4\sum_i\sin^2(k_i/2)$ the first axial mode $k_1$ fixes $A_{k_1}=(1+\xi^2\widehat k_1^2)^{-1}$. In the [matched construction](../paper.md) the second-moment mass $m=1/(a_{\rm lat}\xi)$ and $f=F/m$ are held fixed, with $z=L/\xi$, $Y=hVM=f^2z^4$ and connected transverse coupling $g_4=3D/f^2$. Vanishing of $D$ characterizes Gaussianity under the limit hypotheses there. At $D>0$ the [torus identity](README.md#1-the-finite-source-identity) gives
$$
 S=\sum_k (1+\xi^2\widehat k^2)^{-2},\qquad
 JD=\frac1S\sum_k (A_k-B_k)
 \le\frac{Y}{S} \sim \frac{8\pi^2 f^2}{\log\xi}
$$
as $\xi$ grows with $z$ bounded below. For instance $J\log\xi\to\infty$ would suffice for Gaussianity. The sum identity itself uses no Fourier sign.

**Finite-graph input.** We use [Ian D’Ambrosio, Theorem 1.1(a) and (1.2)](https://hexagonmath.org/pdf/2612.05780v2#page=2) for finite ferromagnetic classical rotors. The [v2 preprint](https://hexagonmath.org/2612.05780v2) provides the proof. On 1 January 2027 we replayed that theorem and checked its four-component specialization. The following signed-profile argument is analytical. The replay covers the cone itself.

Write $Z$ for the finite partition function with complex site fields. The input is nonvanishing whenever $\operatorname{Re}H_{x,1}>\|\operatorname{Im}\mathbf H_{x,\perp}\|$ for each site. This applies to the isotropic nonnegative bonds here. On a uniform scalar field $\zeta$, reversal and evenness place every zero at $\pm i y_j$, $y_j>0$. Count multiplicities. Bounded spins give $|Z(\zeta)/Z(0)|\le e^{V|\zeta|}$. Factorization of this even function in $\zeta^2$ has genus zero, so
$$
 \frac{Z(\zeta)}{Z(0)}=\prod_j(1+\zeta^2/y_j^2),\qquad
 q_j=h^2/y_j^2,\quad p_j=q_j/(1+q_j),\quad
 Y=2\sum_j p_j,\quad D=\frac4Y\sum_j p_j^2.
$$
The last two equalities follow by differentiating the logarithm at $h$. Order the $q_j$ decreasingly. There are infinitely many, since the total spin along one axis has strictly positive moments of every even order. The uniform product uses only the one-variable theorem. The signed result needs the cone.

### Replaying the four-component cone

Use the [v2 deposit](https://doi.org/10.5281/zenodo.25588600) and the [replay script](replay_cone.py). The [formal statement](https://github.com/Nth-Research-Collective/research/blob/6f6bcde6adcc18e79fd423fe10d6db2490f46dd4/projects/lee-yang-rotors/lean/LeeYang/Challenge.lean#L144) has $m+2$ components. We instantiate $m=2$, arbitrary finite vertices, symmetric nonnegative bonds and arbitrary complex fields obeying the strict sitewise inequality. The challenge defines the measure as the normalized Euclidean sphere measure, uses the bilinear complex dot product and sums half of the ordered distinct pairs. Repeated periodic edges add to a single nonnegative bond and any self-coupling is a constant. These conventions give precisely the needed partition integral.

The check used Lean 4.32.0 (commit `8c9756b28d64dab099da31a4c09229a9e6a2ef35`) and Mathlib `81a5d257c8e410db227a6665ed08f64fea08e997` on Linux. For a single Mathlib import the script traverses the dependency closure of `Challenge` and `MainThm`, wraps each of the 37 modules in a section and retains its whole body. It appends the original `Solution.thm_1_1_a` statement adapter, an explicit universal four-component theorem and three axiom reports. No proof step is replaced. Both the ZIP and generated unit are checked by SHA-256 before output. With that Mathlib checkout built, run from its root, setting `BUBBLE` to this directory and `ZIP` to the downloaded [archive](https://zenodo.org/api/records/25588600/files/lee-yang-rotors-reproducibility-v2.zip/content).

~~~sh
scratch=$(mktemp -d)
python3 "$BUBBLE/replay_cone.py" "$ZIP" > "$scratch/Replay.lean" &&
lake env lean -j3 -DrelaxedAutoImplicit=false -DmaxSynthPendingDepth=3 "$scratch/Replay.lean"
~~~

The actual run supplied the Mathlib and dependency build directories through `LEAN_PATH` directly. Lean exited successfully. Each of `LeeYang.main_ne_zero`, `Solution.thm_1_1_a` and `four_component_cone` reported exactly `propext`, `Classical.choice` and `Quot.sound`. This checks the v2 proof in the stated environment. The full upstream project pins 4.32.2 and includes further results outside this replay.

### A rotated field with a signed direction

Normalize the site partition function by its zero-field value and denote its restriction by $F(u,v)$ where
$$
 \mathbf H_x=(u_x+v_x,\,i(u_x-v_x),\,0,0).
$$
The cone on this slice is equivalent to $\operatorname{Re}u_x,\operatorname{Re}v_x>0$. A common rotation preserves $F$ under $(u,v)\mapsto(\omega u,\omega^{-1}v)$ for $|\omega|=1$, hence for all nonzero complex $\omega$ by holomorphy.

At positive real $u,v$ and any real vector $a$ the function $F(u+t a,v)$ has only real zeros. For nonreal $t$ take
$$
 \omega=i\operatorname{sgn}(\operatorname{Im}t)\bar t/|t|.
$$
Then $\operatorname{Re}(\omega t)=0$ and $\operatorname{Re}\omega=\operatorname{Re}\omega^{-1}>0$, putting the rotated fields in the cone. The function is real on the real axis by transverse reflection. Taking instead $\omega=|t|^{-1/2}$ at large modulus shows growth at most $C\exp(C\sqrt{|t|})$ by boundedness of the spins. Genus-zero factorization applies again.

At $u=v=b=h\mathbf1/2$, the $t$ derivative inserts $X_a=\sum a_x(\sigma_x+i p_x^1)$. The mixed covariance vanishes by reflection. If $\lambda_j(a)$ are the zeros of $F(b+t a,b)$ we have
$$
 \boxed{a^T\Delta_h a=-\left.\frac{d^2}{dt^2}\log F(b+t a,b)\right|_{t=0}
             =\sum_j\lambda_j(a)^{-2}\ge0.}                     \tag{1}
$$
In particular the sine and cosine profiles give $V\chi(A_k-B_k)$ upon adding their two sums of inverse squares. This includes self-conjugate modes. The site inequality also holds for nonuniform strictly positive fields. It is stronger than an entrywise comparison, which alone cannot determine a Fourier sign.

## 2. Source dependence for the whole matrix

For a uniform field define the zero-field kernel using distinct colours,
$$
 K_{xy}=-\kappa_0(p^1_x,p^2_y,S_1,S_2),\qquad S_i=\sum_x p_x^i.
$$
For each signed $a$ there is a positive finite measure $\nu_a$ on $[0,q_1]$ giving
$$
 R_a(t)=\frac{a^T\Delta_{\sqrt t h}a}{t}
  =\int\frac{d\nu_a(q)}{(1+tq)^2},\qquad
 \nu_a([0,q_1])=h^2a^T K a .                                   \tag{2}
$$
Use the continuous limit at $t=0$. This is an order-two Stieltjes representation in squared field. For $a$ perpendicular to constants the measure can be taken as a nonnegative mixture of uniform measures on the successive intervals $[q_{j+1},q_j]$. A collapsed interval means a point mass. In particular with $P_\perp$ projecting off the constant mode, for $t\ge0$,
$$
 \frac{h^2 K}{(1+tq_1)^2}\preceq
 \frac{\Delta_{\sqrt t h}}{t}\preceq h^2 K,\qquad
 \frac{h^2P_\perp K P_\perp}{(1+tq_1)(1+tq_2)}
 \preceq P_\perp\frac{\Delta_{\sqrt t h}}{t}P_\perp .             \tag{3}
$$
The second lower bound improves the first whenever the leading uniform zero is simple. No simplicity of the actual zeros is assumed.

### Homogeneous polynomial approximants

Fix $v=b=h\mathbf1/2$. For any real vector u, $F(tu,b)$ has only real zeros. First take $F(\epsilon\mathbf1+tu,b)$ and let $\epsilon\downarrow0$ using local uniform convergence and $F(0,b)=1$. The last identity follows by the rotation identity or by total charge balance. Write $F(tu,b)=\sum_{k\ge0} t^k F_k(u)$ with homogeneous real polynomials $F_k$. The growth bound above gives a product $\prod_j(1+\alpha_j t)$ with real $\alpha_j$ and $\sum_j|\alpha_j|<\infty$. Form
$$
 H_n(y,u)=\sum_{k=0}^n \frac{(n)_k}{n^k} y^{n-k} F_k(u),
 \qquad (n)_k=n!/(n-k)! .
$$
For each real u all $n$ roots in $y$ are real. Indeed apply $\prod_j(1+\alpha_j\partial_y/n)$ to $y^n$. Every finite factor preserves real-rootedness by interlacing (or the strictly signed imaginary part of the logarithmic derivative off the real axis). Pass by coefficient convergence. Moreover $H_n(1,u)\to F(u,b)$ locally uniformly with all derivatives, by Taylor convergence on larger compact sets.

At $u=b$ write $H_n(y,b)=\prod_i(y+q_{i,n})$ with $q_{1,n}\ge\cdots\ge q_{n,n}\ge0$. Every fixed label converges to $q_i$ by local uniform convergence of $H_n(1,t b)$ and isolation of the zeros, counting multiplicities. There can be no spurious zeros closer to the origin by compact convergence there.

**Simplicity at the approximating point.** Reserve $n$ nonzero uniform product factors. Apply the remaining derivative factors to $y^n$ first, obtaining a monic real-rooted polynomial by coefficient convergence. Apply the reserved factors one by one. Each $1+\alpha\partial_y$, $\alpha>0$, decreases each old multiplicity by one. New roots are simple by strict decrease of the logarithmic derivative off the old roots. All roots at $b$ are therefore simple.

### Positive interval weights

Write $q_{i,n}(u)$ for the decreasingly ordered roots in $y$ of $H_n(y,-u)$. The sum of the first $k$ is convex. Here are the details.

For any homogeneous polynomial $H$ of degree $n$ monic in $y$ with real $y$-roots for every real $u$, the set above the largest root is a connected cone by continuity and homogeneity. Every direction $d$ in this region is a real-rooted direction.

To see this, write $X=(x,v')$, $d=(y,w_0)$, and let $\lambda_j(w)$ be the ordered $y$-roots of $H(y,w)$. The $n$ continuous functions $x+zy-\lambda_j(v'+z w_0)$ on the real axis are negative at large negative z and positive at large positive z by homogeneity and the strict inequalities defining the direction cone. Each has a real zero. At a shared zero of k branches the univariate polynomial vanishes to order at least k. Indeed the sum of squared deviations of the k coalescing roots from their common value is real analytic locally by a contour integral of the logarithmic derivative enclosing their cluster. It is nonnegative on the real axis with a zero, thus $O(|z-z_0|^2)$. Each root deviates by $O(|z-z_0|)$, proving the multiplicity claim. This accounts for all n zeros. In particular $H(X\pm i d)\ne0$.

For $x$ and $d$ both in the region, every zero of $w\mapsto H(x+w d)$ is strictly negative. To see it, move x continuously from d to x in the region. All roots stay real, none crosses zero and the leading coefficient stays fixed and nonzero. Thus the ray $x+w d$, $w\ge0$, remains in the same region by continuity. The region is convex by positive homogeneity, proving the assertion. This argument uses no special property of $H$ beyond the stated hypotheses.

For each $k$ the monic polynomial with all $k$-element subset sums of the $q_{i,n}(u)$ as roots is homogeneous, since its coefficients are homogeneous symmetric polynomials in the roots. Thus every sum of the first k ordered roots is convex by applying the same argument to that polynomial. The sum of **all** roots is linear.

The roots are analytic near $b$ by simplicity. At $b$ write $Q_i=q_{i,n}(b)$, $W_i=(\partial_a q_{i,n})^2$ and $C_i=\sum_{j\le i}\partial_a^2 q_{j,n}$. We have $C_i\ge0$ and $C_n=0$. Expanding at $t b+s a$ and using homogeneity gives for $t>0$
$$
 \begin{aligned}
 -\partial_s^2\log H_n(1,t b+s a)\big|_{s=0}
 &=\sum_i\frac{W_i}{(1+tQ_i)^2}-\frac1t\sum_i\frac{C_i-C_{i-1}}{1+tQ_i}\\
 &=\sum_i\frac{W_i}{(1+tQ_i)^2}
  +\sum_{i<n} C_i\int_{Q_{i+1}}^{Q_i}\frac{dq}{(1+tq)^2},
 \end{aligned}
$$
where $C_0=0$. This last expression is continuous down to $t=0$. On the left the limit in $n$ is $R_a(t)$ by the identity $F(\sqrt t b+s a,\sqrt t b)=F(t b+\sqrt t s a,b)$. At $t=0$ the mass of the limiting measure follows by differentiating at $u=0$. Common rotations require equal numbers of $u$ and $v$ insertions. With $\bar X_1$ using the constant profile,

$$
 -\partial_{u,a}^2\log F(0,b)
 =-\frac{h^2}{8}\kappa_0(X_a,X_a,\bar X_1,\bar X_1)
 =-h^2\kappa_0(P_a^1,P_a^2,S_1,S_2)
 =h^2a^T K a .
$$
Here $P_a^i=\sum_x a_xp_x^i$. Zero-field rotational invariance leaves three Kronecker pairings. The two crossed pairings contribute equally, each with factor four, and the same-charge pairing vanishes.

The polynomial measures thus have bounded masses on a common compact interval. Subsequence convergence and uniqueness by their moments at $t=0$ prove (2). Polarizing the quadratic forms gives a single positive matrix measure on sites. Translation invariance makes $\partial_{u,a}H_n(y,b)$ identically zero for $a\perp\mathbf 1$. Simplicity implies $W_i=0$ for every such $a$. The mean of $(1+tq)^{-2}$ on one interval is exactly $[(1+tQ_i)(1+tQ_{i+1})]^{-1}$. Its minimum is on the first interval, proving (3).

For the more precise mixture statement take a diagonal subsequence of the interval masses for each fixed label. The tail beyond label $j$ is supported below $q_{j,n}$, so the only further possibility is an atom at zero. This atom is absent on a fixed graph since the raw covariance is bounded uniformly in field and $R_a(t)\to0$ as $t\to\infty$. The assertion permits coalescing zeros.

## 3. What is now measurable

On the homogeneous torus write $\chi_0=\chi_T(0)$ and $\chi=\chi_T(h)$. Then
$$
 K_{xy}=\chi_0^2-\langle p^1_x p^2_y S_1 S_2\rangle_0,\qquad
 \widehat K(0)=V\chi_0^2 \mathcal B/3
$$
where $\mathcal B=-\kappa_{4,0}(S_1)/(V\chi_0)^2$. The four-point value on the right is nonnegative by the spin expansion. The opposite-plane covariance sign of [the matched construction (9)](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/paper.md#3-finite-stiffness-and-a-uniform-bound-at-every-order) gives $K_{xy}\ge0$. The cone argument adds the different statement $\widehat K(k)\ge0$ for every k. For nonzero k the latter is the sign of a negative mixed fourth moment with two zero legs and two opposite momenta. In fact (3) gives
$$
 (1+q_1)^{-2}h^2\widehat K(k)\le \chi(A_k-B_k)\le h^2\widehat K(k).
$$
Retain the **matched** bubble sum $S=\sum_k(1+\xi^2\widehat k^2)^{-2}$ even in the zero-field comparison. Define $J_0=\sum_k \widehat K(k)/(S\widehat K(0))$. For any subset of momenta replace each numerator in $J_0,J$ by the restricted sum. Then
$$
 (1+q_1)^{-2}\frac{Y r^2 \mathcal B}{3D}\,J_0
 \le J\le\frac{Y r^2 \mathcal B}{3D}\,J_0,
 \qquad r=\chi_0/\chi .
$$
In particular the comparison holds with rough factors $(1+q_1)^{\pm2}$ for arbitrary shells, even those with resolution-dependent endpoints. The same holds for any common nonnegative weights. At fixed Y one has $q_1\le Yr/2$ and $r\le1+(Y-D)/4$ by radial tilt. Indeed the scalar field biases the total-spin radius by an increasing angular average, so $4V\chi_0\le \langle|\sum n|^2\rangle_h=V\chi(4-D+Y)$. Further, $q_1/(1+q_1)\le\sqrt{YD}/2$. Thus in a fixed-Y limit approaching Gaussianity the relative discrepancy of the **entire normalized response profile** is $O(\sqrt{YD})$, with zero-weight modes vanishing on both sides. A lower spread estimate on the zero-field four-point measurement transfers uniformly to the original trajectory at fixed size. Uniformity for growing Y needs independent control of the factor or a different comparison. Neither fixed-graph cone stability nor this inequality supplies that estimate.

A zero-field contact test uses $J_0=V K_{00}/(S\widehat K(0))$. The mixed four-point observation for a nonzero k may be made with $P^1_k\overline{P^2_k}S_1 S_2$, with $P^i_k=\sum_xe^{ikx}p_x^i$. The Fourier normalization of its negative expectation is $1/V$. The [existing matched measurements](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/bubble/README.md#4-measurements-on-the-nearest-neighbour-tori) cover the first three axial positive-field modes and the two full signed sums. Their archived sufficient statistics include total spin norm and averaged Fourier projections. Reweighting directly from a large positive source to zero can have poor overlap. No zero-field values were inferred here.

### Two-field and three-field consequences

For $c\ge1$, set $p_*=h^2/(h^2+y_1^2)$. Equation (2) gives
$$
 \frac{c^2}{[1+(c^2-1)p_*]^2}\Delta_h
 \preceq\Delta_{ch}\preceq c^2\Delta_h.
$$
The lower coefficient is at least $c^{-2}$ without any zero information. For positive susceptibilities divide by the corresponding normalization if using the measured $A_k-B_k$. At fixed box, using the same bubble weights at each source, the normalized fraction of the raw response in **any chosen set of modes** changes by a factor at most $c^4$ or its reciprocal. This remains uniform even as Y grows. It cannot transfer a bound by a field factor diverging without cost.

A test across three fields uses $0\le t_1<t<t_2$ with $t=(1-u)t_1+u t_2$. Assume $R_a(t_1)>0$ and let $r=R_a(t_2)/R_a(t_1)$, $l=[(1+t_1q_1)/(1+t_2q_*)]^2$. Then
$$
 \frac{(1-r)g(l)+(r-l)}{1-l}
 \le \frac{R_a(t)}{R_a(t_1)} \le g(r),\qquad
 g(x)=\frac{x}{[(1-u)\sqrt{x}+u]^2}.
$$
Indeed in the probability measure proportional to $d\nu_a(q)/(1+t_1q)^2$, the variable $x=[(1+t_1q)/(1+t_2q)]^2$ has mean r and support in $[l,1]$. The normalized reading at t is the mean of g, and $g'(x)=u/[(1-u)\sqrt{x}+u]^3$ decreases. Equality at the upper value requires a single effective q. Without root data one may replace l by $(t_1/t_2)^2$. Thus an independent field scan tests the mode response and, by positive summation, the total in any momentum band. This is a trajectory comparison at unchanged bonds, with no change in spatial resolution between the readings.

### A uniform-field measurement

Put $P=Y/2$. Use the probability law $\mu=\sum_j(p_j/P)\delta_{p_j}$ on $[0,1]$. For any fixed $c>1$ put $a=c^2-1$ and
$$
 L_c=1-\frac{M(ch)}{c M(h)}.
$$
Then $D=2\mathbb E_\mu p$, $L_c=\mathbb E_\mu[ap/(1+ap)]$. Concavity and the chord from zero to one give
$$
 \boxed{\frac{2 L_c}{a(1-L_c)}\le D\le\frac{2c^2}{a}L_c.}          \tag{4}
$$
The endpoints are sharp for laws on $[0,1]$ with this one reading, by a point mass or a mixture at zero and one. No sharpness within physical lattice models follows. The actual spins also obey $D\le1$ by variance positivity. For $c=\sqrt2$ this gives
$$
 \frac{2L_{\sqrt2}}{1-L_{\sqrt2}}\le D\le4 L_{\sqrt2}.
$$
Thus the approach of this one magnetization ratio to one is equivalent to Gaussianity under the [matched limit hypotheses, §§4–5](https://github.com/arivero/piongap/blob/03dc50205e23b09dcd98b15af9345772d6a1826d/lattice/pion-spin/paper.md#4-a-single-susceptibility-ratio-detects-gaussianity). The constants work with either order of physical limits and on joint sequences. For the rate, $L_{\sqrt2}\le K/\log\xi$ implies $g_4\le12K/(f^2\log\xi)$. If $L_{\sqrt2}$ remains positive, the signed bubble ratio J must fall to zero, by its known upper bound on JD. The second magnetization is measured **without retuning**.

Two nearby shifts $h\sqrt{1\pm0.1}$ bound the derivative more closely by a two-moment inequality. In the [fixed-action comparison](compare-fields.md) at $z=4$, $Y=64$ and $\xi=8$, estimated population endpoints are $0.57616$ and $0.57716$. The direct estimate is $0.57699\pm0.01116$. These statistics reuse the same configurations, with correlations above 0.999 across the six ensembles. The endpoint separation is much smaller than the statistical uncertainty. The endpoints estimate population bounds, with the uncertainty in each endpoint inherited from the sample. The last stream ended 256 observations early. No conclusion on the size or spacing limit follows.

## 4. Every fixed physical momentum box receives a response

**Spread theorem.** On the actual nearest-neighbour tori suppose $D\ge d_0>0$. Fix any four intervals $[l_i,u_i]\subset(0,\infty)$ of positive length for the dimensionless momentum coordinates
$$
 y_i(k)=2\xi|\sin(k_i/2)|.
$$
Fix $0<\varepsilon<1$. Once both $z=L/\xi$ and $\xi$ are sufficiently large, at least a fraction $1-\varepsilon$ of the lattice modes in the product box satisfy
$$
 A_k-B_k\ge c(d_0,\varepsilon,\{l_i,u_i\})>0.                   \tag{5}
$$
This includes boxes arbitrarily far from the origin if fixed before the limits. The constant and size conditions are constructive below. The argument does not assume continuous rotations or a radial spectral measure. It applies along joint limits and to all large fixed physical boxes followed by refinement. Sign flips permit boxes in any orthant.

### An anchor with a controlled loss

Write $\delta(k)=A_k-B_k$. At the physical source, $0\le G_L(x)\le G_T(x)$ in displacement space. Consequently
$$
 D-\delta(k)\le 1-A_k
 \le\sum_{i=1}^4[1-A_{k_i e_i}]
 \le\sum_{i=1}^4\frac{y_i(k)^2}{1+y_i(k)^2}.
$$
Indeed the middle bound follows by averaging over the independent coordinate reflections so the Fourier cosine becomes a product of four cosines, and using $1-\prod a_i\le\sum(1-a_i)$ for $a_i\in[-1,1]$. The last bound is the finite-period axial Jensen inequality (23) in the matched proof with $A_1$ fixed by the tuning. No approximation to a continuum propagator was made. Choose
$$
 r=\min\{\min_i l_i/4,\sqrt{d_0/32}\}.
$$
A single anchor with every $y_i^0\in[r,2r]$ has $\delta\ge d_0/2$. Such nodes exist once $2\pi/z\le r$ and $2\xi>2r$.

### Extrapolation along one coordinate

Hold all other momenta fixed, even when nonzero. Use coordinate i as transfer time. The two functions $A,B$ at the lattice nodes y each have an interpolation
$$
 H(y)=\int_{[0,\infty]}\frac{d\nu(v)}{1+v y^2}\quad(y>0),\qquad
 \nu\ge0,\qquad \nu([0,\infty])=H(0)\le1 .                   \tag{6}
$$
Here $H(0)$ denotes the full zero-frequency reading. The atom at infinity contributes to $H(0)$ only. For a real spatial sine or cosine profile on the other axes, resolve the positive periodic transfer on both sides of the slice insertion. The pair of eigenvalues with ratio $w<1$ contributes $w^j+w^{L-j}$ times a nonnegative coefficient, hence the factor in (6) with $v=w/[\xi^2(1-w)^2]$. Degenerate levels give the static term. Add the sine and cosine readings to obtain the Fourier mode by transverse reflection. Centre the longitudinal insertion before the spectral sum. Both zero-frequency bounds follow from the common transverse normalization and the displacement inequalities. This step uses the positive nearest-neighbour transfer in all four axes.

### Sharp one-coordinate replacement at positive nodes

Let $0<a_0<a_1<\cdots<a_N$ be the anchor and selected positive nodes in the variable $y$. Define
$$
 P=\prod_{j=1}^N\frac{a_j-a_0}{a_j+a_0},\qquad
 b_i=2\prod_{l\ne i}\frac{a_i+a_l}{a_i-a_l},\qquad
 \lambda_j=-b_j/b_0 .
$$
Thus $\operatorname{sign}\lambda_j=(-1)^{j+1}$ and $|b_0|=2/P$. For any positive Stieltjes interpolation (6),
$$
 \boxed{\qquad 0\le H(a_0)-\sum_{j=1}^N\lambda_j H(a_j)
                            \le P H(0).\qquad}                    \tag{7}
$$
The two-sided difference satisfies
$$
 -P B(0)\le\delta(a_0)-\sum_{j=1}^N\lambda_j\delta(a_j)
                 \le P A(0),\qquad
 \delta(a_0)\le\sum_{\lambda_j>0}\lambda_j\delta(a_j)+P .
$$
Here $A(0),B(0)$ keep the other momenta fixed. The last inequality uses signed-profile positivity and $A(0)\le1$. In particular
$P\le\exp(-2a_0\sum_j1/a_j)$.

To prove it take $R(s)=\prod_{i=0}^N(1-a_i s)/(1+a_i s)$. Then
$$
 \Re R(i\sqrt v)=(-1)^{N+1}+\sum_{i=0}^N\frac{b_i}{1+v a_i^2}.
$$
This follows by taking the even part in $s$ and evaluating residues at its simple poles. The left side lies in $[-1,1]$, while $b_0$ has sign $(-1)^N$. Divide by $b_0$ after subtracting the constant and integrate. The identity includes $v=\infty$ by continuity at the positive nodes. The bound $P$ is optimal among one-sided linear residuals with fixed coefficient one at $a_0$. Indeed the phase of $R$ runs from 0 to $-(N+1)\pi$ monotonically on the positive imaginary axis. The residual alternates between 0 and $P$ at $N+2$ extremal points including the endpoints $v=0,\infty$. A strictly smaller nonnegative error, centered by half its range, would beat the centered error $P/2$ uniformly. Their difference would have to change sign at least $N+1$ times, impossible for a constant plus $N$ fixed simple resolvents with numerator degree at most $N$. This is a sharp interpolation claim for the positive measure class, without claiming extremality after all torus dynamics are imposed.


### Moving product intervals, including the Brillouin edge

The following version has a simple size condition in terms of just the **three smaller endpoints**. Fix $d_0>0,\ 0<\varepsilon<1,\ l_*>0,\ \gamma>0$. Suppose
$$
 D\ge d_0,\qquad l_*\le l_i<u_i\le2\xi,\qquad u_i-l_i\ge\gamma u_i
 \quad(1\le i\le4).
$$
Let $U_i=\max(1,u_i)$, arranged in nondecreasing order by a permutation of the four axes. There are constants depending only on the four fixed parameters such that
$$
 z=L/\xi\ \ge C U_1U_2U_3
 \quad\Longrightarrow\quad
 \delta(k)\ge \exp[-C' U_1U_2U_3U_4]
 \quad\text{for at least }1-\varepsilon\text{ of the box modes}.        \tag{8}
$$
No condition $\xi\ge u_i$ is needed. Thus one coordinate can range all the way to the cutoff with a sufficiently large fixed $z$, if the other three boxes stay fixed. For four comparable moving scales $U$, it suffices to have $U^3\le z/C$. The lower reading can be exponentially small, and does not by itself establish an appreciable share of a logarithmically divergent bubble.

Here are finite constants and the endpoint detail. Take $r=\min(l_*/4,\sqrt{d_0/32})$, $c_0=d_0/2$, $\eta=\varepsilon/8$, and use the anchor above, requiring $2\pi/z\le r$. At step $i$ write $u=u_i,\ l=l_i$, and take
$$
 N=\max\{2,\lceil (u/(2r))\log(4/c_{i-1})\rceil\}.
$$
Then the error in (7) is at most $c_{i-1}/4$. The number $m$ of nonnegative-frequency nodes in the box coordinate is at least $(u-l)z/(4\pi)$ once $(u-l)z\ge4\pi$, by the upper spacing bound and the inverse sine coordinate, even when $u=2\xi$. Require $m\ge2N/\eta$.

For node indices $j<k$ between zero and $L/2$, write $\theta_j=\pi j/L$. Since $\sin(\theta_j+\theta_k)\ge\sin(\theta_k-\theta_j)$, the identity for the difference of squared sines gives
$$
 y_k-y_j\ge\frac{4\xi^2\sin^2(\theta_k-\theta_j)}{2u}
                 \ge\frac{8(k-j)^2}{u z^2}.
$$
If at least $\eta m$ nodes are bad, take every $\lfloor \eta m/N\rfloor$-th of them to obtain $N$ bad nodes satisfying
$$
 |a_j-a_l|\ge c_*\,u\,\frac{|j-l|^2}{N^2},\qquad
 c_*=\frac{\eta^2\gamma^2}{8\pi^2}
$$
with $j,l$ now the selected-node labels $1,\ldots,N$. In $|\lambda_j|$ cancel the $a_0,a_j$ factor against $P$, dropping the remaining factors of $P$ which are at most one. This yields
$$
 \sum_j|\lambda_j|
 \le\left(\frac{2 N^2}{c_*}\right)^{N-1}
       \sum_j\frac1{[(j-1)!(N-j)!]^2}
 \le\frac{(8N^2/c_*)^{N-1}}{[(N-1)!]^2}
 \le H_i=(32e^2/c_*)^{N-1}.
$$
Choose $c_i=c_{i-1}/(2H_i)$. If the selected nodes all had readings below $c_i$, (7) would contradict the input at that step. Therefore the bad fraction among distinct nodes is at most $\eta$, hence at most $2\eta$ among signed lattice modes even if the Nyquist endpoint has multiplicity one. Branch over the good nodes on successive axes. The final good fraction is at least $(1-2\eta)^4\ge1-\varepsilon$.

For clarity, $\log(4/c_i)\le C_1 U_i\log(4/c_{i-1})$ by the displayed recursion. Thus the number of nodes required at step $i$ is at most $C_2 U_1\cdots U_i$ whereas the number available is at least $\gamma u_i z/(4\pi)$. Taking the largest endpoint last proves the three-factor volume condition in (8). A finite-lattice shell estimate follows immediately by multiplying the bound by the number of good modes. This statement concerns the matched source and requires the assumed lower bound on $D$ throughout the sequence.

## 5. What would decide the limit?

All lower bounds above refer to the unweighted difference $\delta(k)=A_k-B_k$. In particular, if this difference becomes arbitrarily small on a fixed positive fraction of any fixed physical box along a joint sequence, the zero-mode deficit cannot stay positive there. Even without the cone, the same interpolation proof with absolute values yields the corresponding statement for $|\delta|$, using the displacement and transfer inputs alone.

By contrast a sufficiently large contribution to the bubble requires a sum of the signed readings over an increasing range of physical momenta. With the cone, every reading is nonnegative. At any fixed $Y$ the entire normalized response can be compared multiplicatively with its zero-field four-point analogue. Equation (8) alone still allows an exponentially small lower bound at large physical momentum. The step from fixed physical ranges to a lower bound with $J\log\xi\to\infty$ remains open.
