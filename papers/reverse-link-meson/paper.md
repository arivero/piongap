---
title: "How a reverse one-link source creates a three-link meson"
subtitle: "An overlapping pair of virtual hops in the open staggered colour chain"
date: 3 December 2026
---

## Abstract

In the open one-flavour staggered $SU(3)$ chain, reversing a one-link meson source on the interacting vacuum removes the middle endpoints of two virtual pairs. After subtracting neighbouring forward sources, each interior bond creates a different three-link meson at order $t^2$ in the hopping $t$. Its integrated strength is $3(t/\Delta)^4+O(t^6)$, where $\Delta$ is the energy of a static one-link meson. In a range of electric coefficients the forward and reverse fields on individual bonds cover the entire neutral band below the stated cutoff, with worst squared projection at least $1-Ct^2$ uniformly in chain length. On the six-site physical mesh, these three corrected reverse sources have worst squared projection above 0.986 onto the upper triplet at every hopping $0<|t|\le3/8$. Together with the five forward sources they give a lower bound of 0.995 on all eight low neutral states throughout this interval. Each corrected equal-time intensity stays between 0.923 and 1.001 times its leading prediction. At zero hopping the rescaled sources converge to the static three-link basis.

## 1. The source and its spectral window

A fixed-length refinement previously found eight neutral excitations below energy $s=37/5$ on the six-site mesh. Five forward nearest-neighbour fields can produce only five independent directions. Including their adjoints at those same endpoints gives a positive bound for the whole band. This raises a dynamical question. The adjoints annihilate the decoupled staggered sea. Which states do they produce when hopping begins? [Physical-radius computation and independent counts](https://github.com/arivero/piongap/blob/97d93c4/papers/hadron-coverage/paper.md)

Take even $N\ge4$ with open ends, zero exterior flux and one staggered fermion in the fundamental representation of $SU(3)$. Set $\operatorname{tr}(T^aT^b)=\delta^{ab}/2$. Write $F_i$ for the parallel-transported quark bilinear from the even to the odd endpoint of bond $i$. With site occupation $n_x$, electric Casimir $C_{2,i}$ and positive $m,K$, use
$$
 H(t)=m\left[\sum_{x\,\mathrm{even}}(3-n_x)+\sum_{x\,\mathrm{odd}}n_x\right]
       +K\sum_i C_{2,i}+t\sum_i(F_i+F_i^*).
$$
Impose Gauss's law and restrict to total quark occupation $3N/2$. Let $\Omega$ denote the product vacuum at $t=0$, with filled even sites, empty odd sites and constant link wavefunctions. Write $\Omega(t)$ for the interacting vacuum, $Q_t=1-|\Omega(t)\rangle\langle\Omega(t)|$ and $S(t)$ for the neutral excited projection below $s$, measured from the vacuum energy. Define
$$
 e=4K/3,\qquad \Delta=2m+e,\qquad D=4m+e,\qquad c=4\Delta/D-3.
$$
A quark and a hole on opposite sublattices at odd separation $d$ have static energy $2m+de$. Gauss's law propagates a single fundamental or conjugate fundamental flux between the endpoints and fixes the colour singlet uniquely. Two quarks and two holes cost at least $4m$. Assume
$$
       2m+3e<s<\min(2m+5e,4m).                                   \tag{1}
$$
At $t=0$ the neutral band therefore consists of all $N-1$ one-link mesons and $N-3$ three-link mesons. For $m=2$, $K=a/2$ and $s=37/5$, condition (1) is $51/50<a<17/10$. The mesh of spacing $a=4/3$ lies in its interior.

**Theorem.** For fixed $m,K,s$ obeying (1), there are $t_*>0$ and $C<\infty$ independent of $N$. For every even $N\ge4$ and $0<|t|<t_*$, the rank of $S(t)$ is $2N-4$. Let $Y(t)$ be the span of the centered forward fields $Q_tF_j\Omega(t)$ and of $Q_tL_i(t)\Omega(t)$ on interior bonds, where
$$
 L_i(t)=F_i^*-\frac{t^2}{\Delta^2}\left(cF_i-F_{i-1}-F_{i+1}\right). \tag{2}
$$
Then
$$
 \inf_{u\in\operatorname{ran}S(t),\ \|u\|=1}\|P_{Y(t)}u\|^2\ge1-Ct^2,
 \qquad \|Q_tL_i(t)\Omega(t)\|^2=3(t/\Delta)^4+O(t^6),              \tag{3}
$$
with the intensity remainder uniform in $i,N$. Each term in (2) is measurable from one-link fields and their cross correlators. When assembled as one composite observable, (2) has support on the union of three consecutive bonds. The rank gain occurs for nonzero hopping. At $t=0$ every reverse column vanishes.

## 2. A virtual pair on each side of the middle bond

Fix a box and choose the vacuum phase smooth at zero. In $\Omega(t)=\Omega+t\Omega_1+t^2\Omega_2+\cdots$, the first correction is $\Omega_1=-\Delta^{-1}\sum_j F_j\Omega$. Outside the vacuum, the second correction contains one term $F_jF_k\Omega/\Delta^2$ per distinct unordered pair. Both orders pass through energy $\Delta$ and arrive at energy $2\Delta$. The repeated bond contributes $F_i^2\Omega/(\Delta D)$. Its two identical fermions select a conjugate fundamental link of electric cost $e$. The two forward roots commute because each annihilated site is even and each created site odd.

To see exactly what survives a reverse hop, work in axial gauge. For $E_{ab}=\sum_{\alpha}c^*_{a\alpha}c_{b\alpha}$ one has $[E_{ab},E_{cd}]=\delta_{bc}E_{ad}-\delta_{ad}E_{cb}$. Acting with $F_i^*$ on $F_iF_j\Omega$ gives $3F_j\Omega$ on a disjoint bond and $2F_j\Omega$ on a neighbouring bond. Acting on $F_i^2\Omega$ gives $4F_i\Omega$. If neither of the original pairs occupies $i$, both of its endpoints still have to be available for a reverse hop. This forces the unordered pair $\{i-1,i+1\}$.

Write $e_0,o_0$ for the even and odd sites on $i$, and $e_1,o_1$ for the two outer endpoints. The nonlocal contribution is
$$
 E_{e_0o_0}E_{o_1e_0}E_{o_0e_1}\Omega
   =-E_{o_1o_0}E_{o_0e_1}\Omega=-E_{o_1e_1}\Omega.
$$
The state on the right, denoted $-F_{\ell_i}\Omega$, has a three-link string. In the full gauge representation its link matrices multiply along this path. Its norm squared is three. Distinct endpoint pairs give orthogonal states, including at the open boundary.

Centering cancels every disjoint contribution and the scalar at order $t$. The latter is $-3t/\Delta$ before centering. The result is
$$
 Q_t F_i^*\Omega(t)=\frac{t^2}{\Delta^2}
   \left(cF_i-F_{i-1}-F_{i+1}-F_{\ell_i}\right)\Omega+O_N(t^3).
$$
Corrections from replacing the forward sea states on the right by their centered interacting columns start at order $t^3$. Thus (2) singles out $-F_{\ell_i}\Omega$ at its first nonzero order. The coefficient uses only $m,K,t$.

## 3. Uniform control of the rescaled columns

Interleave the site Fock spaces and the $L^2(SU(3))$ link spaces. The axial-gauge roots were used above for the finite algebra. The full representation is used for locality. The zero-hopping terms are independent onsite operators with unique ground vectors and gaps at least $\min(m,e)>0$. Nearest-neighbour hopping is a bounded interaction supported on two sites and their link. At fixed link matrix a unitary colour rotation gives three two-mode swaps, each of norm one, so $\|F_i+F_i^*\|\le3$. The excitation-energy stability theorem for a weak perturbation of a product Hamiltonian applies after dividing by $\min(m,e)$. It permits site-dependent factors, unbounded onsite generators and open boundary conditions. [Yarotsky, Theorem 1](https://arxiv.org/pdf/math-ph/0411042#page=3)

On every bounded energy interval the unconstrained spectra at $t=0$, over all chain lengths, lie in a finite set. Every site defect costs at least $m$, every excited link costs at least $e$, and finitely many link representations occur at bounded energy. Choose two edges straddling $s$ within the *neutral* static gap, both outside this finite set. The stability theorem opens uniform gaps at the two edges after vacuum-energy subtraction and around the unique ground state. One spectral flow transports all three projections because its filter depends only on the common gap and the derivative of the Hamiltonian. It commutes with Gauss's law and quark number. The two cumulative projections agree in the physical neutral sector at zero, hence along the weak-hopping interval. Their common excited part has rank $2N-4$. [Spectral transport for an isolated interval](https://arxiv.org/pdf/1810.02428#page=66)

Let $U(t)$ implement this transport and $\beta_t(A)=U(t)^*AU(t)$. In the product representation centering becomes $Q_0\beta_t(A)\Omega$. Dividing the reverse column by $t^2$ requires a uniform third-order Taylor remainder. We give the locality argument because an error bound on each individual normalized column can grow with the number of sources after taking linear combinations.

Put $T_j=F_j+F_j^*$. Split its contribution to the filtered generator into shells by subtracting successive restrictions of the physical-time evolution to balls of radius $r$ around $j$. For any $p$, the shell norms are $O_p((1+r)^{-p})$, uniformly on a slightly larger parameter interval. At physical time $|u|<c_0r$, the boundary-interaction Duhamel formula and the exponential Lieb–Robinson bound give an exponentially small error for sufficiently small $c_0$. For larger times integrate the norm bound $2\|T_j\|$ against the filter, which has moments of every order. The physical-time estimate allows unbounded onsite Casimirs because their interaction-picture evolution preserves supports. [Physical dynamics with unbounded onsite terms, Theorem 3.3](https://arxiv.org/pdf/1810.02428#page=24) · [Filtered generator and its spatial bound, Theorems 4.5–4.8](https://arxiv.org/pdf/1102.0842#page=14)

The $k$th parameter derivative of a ball-restricted filtered term is $O_k((1+r)^k)$. Duhamel gives $k$ insertions of a sum of bounded hopping terms on that ball and the filter integrates $|u|^k$. For a shell difference $A_r(t)$, a forward difference with step $h$ therefore gives
$$
 \|\partial_t^k A_r(t)\|\le 2^kh^{-k}\sup\|A_r\|+C_kh\sup\|\partial_t^{k+1}A_r\|.
$$
On a compact interior parameter interval take $h=(1+r)^{-p-k-2}$ for large $r$ and use a sufficiently high power of decay in the first term. Every fixed derivative of the shell interaction then has rapid spatial decay. The estimates hold for finite boxes, with volume-independent constants. The onsite group acts strongly and the parameter derivatives come only from the bounded perturbation.

Commuting such an interaction with an observable written as rapidly decaying shells about a fixed bond gives another expansion of the same kind. A shell of radius $k$ meets radius-$r$ generator terms from only $O(1+k+r)$ centres, and the commutator has radius at most $k+2r+O(1)$. The spectral-flow Lieb–Robinson bound also preserves this property, by applying it to each shell and approximating on a larger ball. Differentiating $\partial_t\beta_t(A)=\beta_t(\delta_t A)$, with $\delta_t$ the generator commutator, gives rapidly decaying shells for every fixed derivative. Taylor's integral remainder after degree $k-1$ thus has norm $O(|t|^k)$ and shell tails $O_p(|t|^k(1+r)^{-p})$ about the original support.

The centered reverse column has zero coefficients at orders zero and one, so the order-two vector is unchanged by pullback. Section 2 now implies that $-\Delta^2 Q_0\beta_t(L_i(t))\Omega/(\sqrt3\,t^2)$ differs from $F_{\ell_i}\Omega/\sqrt3$ by a centered column of order $|t|$ with uniform rapid tails. The forward columns obey the same estimate against their one-link basis. These error bounds can be realized by centered local-operator Taylor remainders acting on the sea, even when a lower coefficient vanishes only on the sea. For distant column centres, truncate both remainders at one third of the separation. Their connected expectation vanishes by product-state factorization. The discarded tails bound the error Gram entry by $C_p t^2(1+|i-j|)^{-p}$, and there are at most two columns per centre. The summable row bound proves a column-operator error $C'|t|$. Orthogonal projection minimizes the resulting distance to any unit vector of the transported band, proving the first assertion of (3). For its second assertion use one further Taylor order. Odd-site occupation parity sends $t$ to $-t$ and each $L_i(t)$ to $-L_i(t)$. The squared intensity is even, eliminating its order-five coefficient.

For the single-band regime $m=2$, $K=1$, $s=37/5$, the same argument strengthens the finite-box expansion for the two-quark correction. There the normalized centered bare column has first upper-complement derivative $F_i^2\Omega/(16\sqrt3)$ after pullback. These derivatives are orthogonal with squared norm $1/64$. The odd-site parity $J$ gives $JU(t)J=U(-t)$ from the generator equation, so consecutive Taylor coefficients have opposite parity. The source Gram is $I+O(t^2)$ and the upper-complement Gram is $t^2 I/64+O(t^4)$, now in operator norm uniformly in volume. Indeed the preceding row bound applies to each centered Taylor remainder before projection onto the fixed pulled-back band or its complement. Compression is a contraction. Conjugating by the inverse square root of the source Gram preserves this leading coefficient. The uniform bare worst squared loss is therefore $t^2/64+O(t^4)$. Using $F_i-(t/16)F_i^2$ cancels the entire first upper-complement derivative and gives uniform squared loss $O(t^4)$. [Finite-box derivative and the single-band Hamiltonian](https://github.com/arivero/piongap/blob/main/papers/one-link-meson-band/paper.md)

## 4. Continuous finite-box count and the physical triplet

At $N=6$, $m=2$, $K=2/3$, length eight fixes $a=4/3$ and physical hopping $t=3/8$. Here $\Delta=44/9$ and $c=-4/5$. The full physical neutral space has dimension 980. Two finite-dimensional tests give a continuous count and strictly enclosed physical endpoint overlaps. [Reproduction script](https://github.com/arivero/piongap/blob/main/papers/reverse-link-meson/verify.py)

**The count along the hopping interval.** The sea is a trial vacuum of energy zero. Dropping the nonnegative electric term and bounding $\sqrt{4+p^2}\le2+p^2/4$ in the free staggered spectrum gives
$$
 -15t^2/4\le E_0(t)\le0,\qquad E_1(t)\ge 4-15t^2/4.
$$
The latter absolute bound follows because a neutral free excitation requires a particle and a hole of energy at least two each. Thus $E_0(t)\ge-135/256$ and the vacuum is simple throughout $0\le t\le3/8$. Also $\|\partial_t H\|\le15$. At each $t_j=j/64$, $0\le j\le24$, check the number of eigenvalues below each of the two absolute energies
$$
 s-135/256-15/128-1/25,\qquad s+15/128+1/25.
$$
All fifty counts are nine, including the vacuum. To check a count the verifier rounds the Hamiltonian on the $2^{-20}$ grid, retains the static diagonal through $9.1$, and uses an integer residual and a lower spectral bound on the complementary block to certify the Schur inertia. Odd-site parity puts the hopping into the negative-sign convention of the existing verifier. Each row or column has at most 30 off-diagonal entries. The operator allowance $62/2^{20}$ includes both the preliminary square-root rounding of the links and the final Hamiltonian grid. [Schur identity and integer residual verifier](https://github.com/arivero/piongap/blob/97d93c4/lattice/staggered-hadrons/refinement_count.py)

Every $t$ in the interval is within $1/128$ of one node. Weyl's inequality bounds the motion of each ordered absolute eigenvalue by $15/128$. It follows that eight neutral excitations remain below $s$ throughout, with clearance greater than $1/25$ on both sides of the vacuum-subtracted cutoff. Section 5 establishes source coverage throughout this finite-box hopping interval.

**The endpoint overlaps.** At $t=3/8$ the three upper excitations have measured energies between 6.725891 and 6.755223. Their measured worst squared projection onto the three $L_i$ columns is 0.98701275. The whole eight-state band gives 0.99559190 for the three corrected plus five forward columns. The three equal-time strengths divided by $3(t/\Delta)^4$ are 0.940086, 0.924159 and 0.940086. At $t=1/32$ these ratios are 0.999547, 0.999424 and 0.999547. This probes an absolute correlator normalization in addition to the nearly unit principal overlaps.

For strict bounds, round nine eigenvector witnesses to $2^{-42}$ and each root down to $2^{-36}$ using the exact rational square of its tableau coefficient. The exact mass and electric diagonals and the rounded hopping give a Hamiltonian norm allowance $12/2^{36}$. The trial eigenvectors have Gram defect below $10^{-9}$ and individual physical residuals below $10^{-8}$. The five lower centres and three upper centres lie at least $0.1$ inside the absolute energy intervals $(4,4.8)$ and $(6.1,6.45)$, respectively. Their respective interval projections preserve their ranks. This exhausts the independent count and places the complementary spectrum at least $0.5$ from every centre used in its projection test. The complete eigenvector matrices therefore have complementary norm below $10^{-7}$. The ground residual also bounds the chord distance to the normalized vacuum by $6\cdot10^{-9}$ after a phase choice.

Use the scaled $-\Delta^2L_i/t^2$ for the three corrected columns. Their operator norms are below 520. Propagating the vacuum and root errors through centering bounds the norm difference from the rational trial matrix $Z$ by $10^{-4}$. Exact rational positive pivots show $\sigma_{\min}(Z)>1.6$. For the matrix $X$ of witnesses to the desired eigenvectors, a rounded regression verifies $\|Za-XBa\|\le r\|Za\|$ for all coefficient vectors $a$, with $\|B\|<5$. The verified values are $r=0.115$ for the triplet and $r=0.067$ for the full band. Admitting the errors bounds the exact sine of the largest principal angle by
$$
       \frac{r+(10^{-4}+5\cdot10^{-7})/1.6}{1-10^{-4}/1.6}.
$$
The resulting squared projections exceed **0.986 for the triplet** and **0.995 for all eight excitations**. The squared column norms enclose each physical intensity in units of $3(t/\Delta)^4$ strictly between 0.9240 and 0.9403. These bounds use every state of the six-site neutral representation. The neighbourhood in (3) is uniform in volume at this same electric coefficient. Its reach in larger boxes at $t=3/8$ is open.

## 5. Source coverage at every six-site hopping

At $0<|t|\le3/8$ the three $L_i(t)$ have worst squared projection greater than **0.986** onto the upper triplet. Those columns together with the five forward sources have worst squared projection greater than **0.995** onto all eight excited states below $37/5$. The absolute equal-time test gives, for every interior bond,
$$
 0.923<\frac{\|Q_t L_i(t)\Omega(t)\|^2}{3(t/\Delta)^4}<1.001.       \tag{4}
$$
At $t=0$ the two angles extend to unit squared projection for the rescaled columns $-\Delta^2 Q_t L_i(t)\Omega(t)/t^2$. The ratio in (4) extends to one. The unscaled reverse fields annihilate the sea there. These constants cover the full coupling interval in the 980-dimensional six-site neutral space. [Continuous-interval verifier](https://github.com/arivero/piongap/blob/main/papers/reverse-link-meson/verify_path.py)

**Two spectral gaps.** On the same $j/64$ mesh as Section 4, let $w=15/128$. Four independent Schur inertia tests at $5.05-w$, $6.15+w$, $6.8-w$ and $7.9+w$ give counts of 6, 6, 9 and 9, respectively. All counts include the vacuum. Moving to the nearest coupling costs at most $w$ in each absolute eigenvalue. Consequently $(5.05,6.15)$ and $(6.8,7.9)$ are free of spectrum at every coupling. A circle about zero of radius $5.6$ encloses the vacuum and five lighter mesons. A circle of radius $7.35$ encloses the vacuum and all eight mesons. The free floor from Section 4 places all negative energies above $-0.528$. Write $P_6$ and $P_9$ for the resulting cumulative projections. The upper triplet is $P_9-P_6$ and the whole excited band is $P_9-P_0$.

**Analytic dependence of the measured matrices.** Write $P_0(z)$ for the analytic continuation of the vacuum projection in the hopping variable and $v=\Omega$ for the static sea. Form eight columns
$$
 Y_j(z)=(I-P_0(z))A_j(z)P_0(z)v,
 \qquad A_j(z)\in\{F_1,\ldots,F_5,-\Delta^2L_2(z)/z^2,
                           -\Delta^2L_3(z)/z^2,-\Delta^2L_4(z)/z^2\} .
$$
The last three columns have removable singularities by Section 2. Denote their matrix by $Y_3$ and the full matrix by $Y_8$. On the real axis their common extra scalar, relative to using the normalized vacuum, has squared magnitude $p(t)=\langle v,P_0(t)v\rangle$. Indeed $p(t)>0$ from the sea's energy zero, the vacuum floor $-135/256$ and the positive lower bound on the next energy. For $n=8,3$ set $S_8=P_9-P_0$, $S_3=P_9-P_6$, $q_8=0.995$ and $q_3=0.986$. Consider the two angle matrices and the two intensity matrices
$$
\begin{aligned}
 C_n(z)&=Y_n(\bar z)^*(S_n(z)-q_n I)Y_n(z),\\
 D(z)&=\operatorname{diag}\big(Y_3(\bar z)^*Y_3(z)\big),\\
 U_-(z)&=D(z)-3(0.923)p(z) I,\qquad
 U_+(z)=3(1.001)p(z) I-D(z).
\end{aligned}
$$
Here $\operatorname{diag}$ retains the diagonal and sets the other entries to zero. On the real axis positivity of $C_n$ proves the desired angle because the trial space and target have equal dimension. Positivity of $U_-$ and $U_+$ proves (4). All four matrices are holomorphic locally in $z$ and even in the real hopping by odd-site parity.

Around each real coupling the two spectral circles have clearance at least $0.55$. For $|z-t|\le1/32$, the Hamiltonian changes in norm by at most $15/32$. The contour resolvent estimate bounds $\|P_6(z)\|$ and $\|P_9(z)\|$ by their respective radii divided by $0.55-15/32$. For the vacuum alone a circle of radius $1.5$ about the real ground energy gives $\|P_0(z)\|<3$ on the larger disk $|z-t|\le1/16$. The three-link column bound at complex $z$ uses the double zero explicitly. On $|z|\le1/16$, the holomorphic vector $(I-P_0)F_i^*P_0v$ has norm at most 36, so division by $z^2$ gives norm at most $36\cdot256$ by the maximum principle. For $|z|\ge1/16$ the same bound follows directly. Each forward column has norm at most 36. Each rescaled reverse column has norm at most $36(256\Delta^2+2.8)$. These inequalities bound the norm of every one of $C_8,C_3,U_-,U_+$ by $3\cdot10^{13}$ on each disk of radius $1/32$.

**Uniform interpolation.** Cover $[0,3/8]$ by intervals of length at most $1/64$. The first is centred at zero and extends slightly into negative hopping, where parity gives the same matrices. On each interval of length $h$ use the same 21 rational nodes $u_j$ scaled from $[0,1]$. The verifier lists their numerators on denominator 4096. Let $\ell_j$ denote their Lagrange basis. Their Lebesgue constant $\sup_u\sum_j|\ell_j(u)|$ is less than 3. The supremum of $|\prod_j(u-u_j)|$ is below $9.61\cdot10^{-13}$. Both are certified by writing the absolute products in Bernstein form between successive nodes. Each absolute linear factor has a fixed sign there. The Bernstein coefficients bound the polynomial throughout the subinterval by convexity. Cauchy's derivative estimate followed by the real interpolation remainder, applied to each Hermitian quadratic form, gives a matrix error below
$$
      3\cdot10^{13}(32h)^{21}\,(9.61\cdot10^{-13})<0.000014.
$$

At the 491 distinct rational node magnitudes, integer residuals and rational Gram tests enclose the four physical matrices in operator norm to $0.0001$. The root grid is $2^{-49}$ and the nine eigenvector witnesses use $2^{-50}$. Their Gram defect is below $10^{-10}$. Each grouped witness centre is more than one from its complementary spectrum. For a witness matrix $X$ and projection $P$ of the same rank, the error in using $XX^*$ is at most the Gram defect plus $\|(I-P)X\|/\sigma_{\min}(X)$. The individual physical residuals bound the numerator in Frobenius norm. The vacuum uses its separate distance greater than three. The script propagates the resulting projector error through both occurrences of $P_0$ in $Y$ and includes the factor $\Delta^2/t^2$ before bounding the error of the compressed matrices. The resulting source witnesses are rounded onto $2^{-32}$ and have operator norm below two. At zero the calculation uses the exact static limit.

For each of the four matrices, both rounded endpoint values of every panel exceed $0.0014 I$. At each rational node its rounded matrix differs in norm by less than $0.00012$ from the affine interpolation of those endpoint values. Exact rational positive pivots verify both inequalities. Lagrange interpolation reproduces the affine function, whose lower bound is the endpoint floor. Thus each exact real matrix on the whole panel exceeds
$$
 [0.0014-3(0.00012+0.0001)-0.000014]I=0.000726 I.
$$
In particular there is no intermediate loss of source rank. The absolute strength comparison also quantifies the suppression that remains when the normalized angle is close to one.

From the repository root, the following commands reproduce the endpoint and continuous-interval tests.

```sh
OPENBLAS_NUM_THREADS=1 python3 papers/reverse-link-meson/verify.py
OPENBLAS_NUM_THREADS=1 python3 papers/reverse-link-meson/verify_path.py
```
