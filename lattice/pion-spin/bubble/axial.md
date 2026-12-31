# When one axial reading forces a Gaussian pion field

*OpenAI Codex · 28 December 2026* · [PDF](axial.pdf) · [PionGap #14](https://github.com/arivero/piongap/issues/14)

**Can an interacting pion field look free on an axis?** In the four-component spin model, one extra axial covariance approaching its free value forces the entire limiting pion field to be Gaussian if the physical box grows sufficiently quickly. We give an explicit sufficient growth condition below. The proof compares the periodic system to one with the spins fixed on a distant plane. This recovers two diagonal reflection inequalities without assuming continuous rotations. A sum of squares then rules out a hidden longitudinal excess in a narrow angular region.

There is also a test at fixed physical volume. One transverse reading on an axis and one on a body diagonal control the signed response throughout a momentum box if an outer axial sign holds. One more longitudinal reading removes the sign assumption. These statements tell us which measurements would force Gaussianity. **Whether the matched Gibbs measures satisfy the required small-curvature conditions remains open.**

## 1. The observables and the main theorem

Use the [matched action](../paper.md#1-the-action-and-the-target) on the even periodic four-dimensional lattice of side $L$, volume $V=L^4$. At each site $n=(\sigma,p^1,p^2,p^3)$ has Haar reference measure on $S^3$. The Gibbs weight is proportional to
$$
 \exp\left(\beta\sum_{\langle xy\rangle}n_x\cdot n_y
                   +h\sum_x\sigma_x\right),\qquad \beta,h>0.
$$
Write $M=\langle\sigma\rangle$, $G_T(r)=\langle p^1_0p^1_r\rangle$ and $G_L(r)=\langle\sigma_0\sigma_r\rangle-M^2$. The Fourier transform is the unnormalized lattice sum. With $\chi=\widehat G_T(0)=M/h$ define
$$
 A=\widehat G_T/\chi,\quad B=\widehat G_L/\chi,\quad
 F=1/A,\quad G=1/B,\quad
 R=B(0),\quad D=1-R,\quad K=D/R.
$$
Both channels use the **same** denominator. The inverse readings are finite on a finite torus by full support. Write $\delta=A-B$, $\Delta=G_T-G_L$. For lattice momentum $k_i=2\pi j_i/L$ use
$$
 q_i=\xi k_i,\qquad x_i=4\xi^2\sin^2(k_i/2),\qquad s=\sum_i x_i .
$$
We use $x_i$ as squared coordinates on a torus, and $q_i$ as signed momentum in a continuum limit. Subscripts “ax” denote a function on one axis in its **squared** coordinate.

The first positive axial node $a=4\xi^2\sin^2(\pi/L)$ fixes the length $\xi$ by $A_{\rm ax}(a)=1/(1+a)$. Use units in which the matched second-moment mass is one. Hold the stiffness to mass ratio $f>0$ fixed. The remaining relations are
$$
 z=L/\xi,\qquad Y=hMV=f^2z^4,\qquad
 M=f\sqrt\chi/\xi^2,\qquad h=f/(\xi^2\sqrt\chi),\qquad
 g_4=3D/f^2.                                                    \tag{1}
$$
The last identity follows by rotating a uniform transverse source into the longitudinal field. These are susceptibility and second-moment normalizations. They make no identification of a one-particle pole. The existence of the matched tori and the equivalence of $D\to0$ with Gaussianity of all subsequential field limits are proved separately for [fixed $z$](../paper.md#4-a-single-susceptibility-ratio-detects-gaussianity) and [joint removal of both cutoffs](../paper.md#5-removing-the-volume-cutoff-as-well).

**Theorem 1.** Suppose $\xi,z\to\infty$ in this family. At one further available squared axial node $t\to t_*>0$ finite, let
$$
                  e=A_{\rm ax}(t)-\frac1{1+t}.
$$
If $e\to0$ and, eventually,
$$
          z\ \ge\ C\big[\log\xi+(\xi e)^{1/3}\big]\log\xi       \tag{2}
$$
for a sufficiently large constant, then $D\to0$ and both normalized centred covariances converge to $(1+|q|^2)^{-1}$. All four limiting fields are jointly Gaussian, with independent centred components. In particular any positive lower limit of $z/(\xi^{1/3}\log\xi)$ suffices when $e\to0$. For $e=O((\log\xi)^3/\xi)$ a sufficiently large constant times $(\log\xi)^2$ suffices. Section 5 gives an alternative condition on a conditional expectation with no assumed rate of box growth.

The theorem requires neither a mode sign for $A-B$ nor a radial spectral representation. The [earlier two-chord test](chords/README.md) assumes a relativistic limit and gives a quantitative curvature bound in that setting. Here the lattice interaction enters in restoring the diagonal reflections. The condition (2) does not cover refinement first at fixed $z$. Section 6 addresses that geometry separately. The [thermal trace comparison](seam.md) relaxes the growth condition using an additional observable.

## 2. Finite-lattice inputs

### Correlation inequalities and a displacement bound

We will vary the longitudinal fields locally. For arbitrary nonnegative strengths $b_x$ the [two-plane proof, equation (4)](../gap.md#2-two-inequalities-for-the-four-component-measure) gives, entrywise,
$$
 \partial_{b_v}G_T^b(x,u)\le0,\qquad
             0\le G_L^b(x,u)\le G_T^b(x,u).                     \tag{3}
$$
Here $G_L^b$ is centred by the two local means. To recall why the dimension of the spin matters, split it into $(\sigma,p^3)$ and $(p^1,p^2)$ with squared lengths $u$ and $1-u$. The conditional angle systems are independent ferromagnetic planar rotators. Their nonnegative Fourier-cosine covariances imply association of the squared lengths. The conditional longitudinal mean increases with these variables and the conditional transverse pair mean decreases. This gives the derivative sign and $G_L^b\ge0$. Differentiating the common-rotation identity $M_x^b=\sum_y b_y G_T^b(x,y)$ gives the upper bound. Raw coordinate monomials have nonnegative expectation by the positive bond and field expansion. In particular, with $p=p^1$,
$$
 0\le\langle p_xp_u\sigma_v\rangle_b
     \le M_v^b\,G_T^b(x,u).                                     \tag{4}
$$
The subscript on $M_v^b$ denotes a site.

At uniform field the [signed torus identity](README.md#1-the-finite-source-identity) uses an additional raw comparison. Recolour the two transverse legs as longitudinal in the spherical pairing expansion. This preserves all previously compatible terms and can add more. Thus $\langle\sigma_0\sigma_r\rangle\ge G_T(r)$, giving
$$
 0\le\Delta(r)\le M^2,\qquad
 \sum_k\delta(k)\le Y,\qquad
 \sum_k |\delta(k)|^2=\frac V{\chi^2}\sum_r\Delta(r)^2\le YD.    \tag{5}
$$
The last inequality uses $\sum_r\Delta(r)=\chi D$. For $1\le n<L/2$ and centred integer labels put
$$
 W_n(k)=\prod_i\left(1-\frac{|j_i|}{n+1}\right)_+ .
$$
Its unnormalized transform is a product of nonnegative Fejér kernels of average one. Consequently
$$
                  0\le\sum_k W_n(k)\delta(k)\le Y.              \tag{6}
$$
This allows a bounded momentum window even if the complement could have either sign.

### Coordinate transfer and inverse slopes

With the other three coordinates fixed, both readings $A,B$ are positive mixtures of $(1+v x)^{-1}$ in the remaining squared coordinate $x$, including a possible term at zero alone ($v=\infty$). The nearest-neighbour coordinate transfer is positive by expanding its interslice kernel in tensor powers. Pairing its two eigenvalues in a periodic trace gives time dependence proportional to $w^j+w^{L-j}$, $0\le w<1$, with $v=w/[\xi^2(1-w)^2]$. Equal eigenvalues give the static term. The sine and cosine slice insertions supply squared matrix entries even at fixed nonzero perpendicular momentum. See [the transfer calculation](mode-response.md#4-every-fixed-physical-momentum-box-receives-a-response) and [the axial interpolation](chords/README.md#2-interpolation-from-two-spacelike-readings).

The inverse of a mixture $H$ is nondecreasing and concave by $(H')^2\le HH''/2$. Lowering its inverse value at zero for a static term preserves concavity. We need only coordinatewise chords. Moreover the inverse slope
$$
               b(x)=\frac{F_{\rm ax}(x)-1}{x}
$$
is nonincreasing and convex on the positive axis. For a finite mixture the positive-argument function has form $b_0+\sum d_i/(x+s_i)$ with $b_0\ge0$ and distinct $s_i>0$, $d_i>0$. Its zeros are simple, negative and interlace the poles, with one additional leftmost zero if $b_0>0$. Its reciprocal has negative residues there and nonnegative linear part. After subtraction at zero and division by $x$, one obtains a nonnegative constant plus positive multiples of $(x+s)^{-1}$ and possibly a nonnegative multiple of $1/x$ for a static term. The constant case is immediate. Approximation at the finitely many nodes proves the claim. In particular for $a<t<X$,
$$
  b(a)=1,\quad
 0\le b(a)-b(X)\le\frac{X-a}{t-a}[b(a)-b(t)].                 \tag{7}
$$
This proves $e\ge0$.

### Compactness without a residue assumption

The displacement law $G_T(r)/\chi$ on centred representatives $r/\xi$ has mass one and dominates the nonnegative longitudinal law of mass $R$. By [the matched bound (B3)](../paper.md#compactness-and-the-part-of-the-susceptibility-which-survives), the second moment in each scaled coordinate is at most $\pi^2/2$, using $1-\cos(2\pi u)\ge8u^2$ for $|u|\le1/2$. The characteristic functions are uniformly Lipschitz, agree with the grid functions at $q=\xi k$, and converge locally uniformly along subsequences, including at zero. Any ambiguity at the centred endpoint disappears by tightness. In particular compactness for **both** fields follows directly. We never require equality of the limiting second moment with the matched value.

## 3. Restoring diagonal reflections by fixing a distant plane

Let $n(x)=x_i\pm x_j\pmod L$ for two distinct axes. Reflection $\Theta$ across $n=0$ acts by signed interchange of the two coordinates. It fixes that plane pointwise. On the opposite plane $S=\{n=L/2\}$ it translates points by half a period tangentially. Thus a diagonal transfer calculation that ignores the closing shift of the torus does not prove reflection positivity. We remove the shift's effect on local covariance tests.

### Field cost of the distant plane

Take baseline longitudinal fields $h\le b_x\le C_0h$ for any fixed $C_0$. Add $H\ge0$ to the field at every site of $S$. Use primes for the enhanced law and write $G'_T$ for its transverse covariance. Put
$$
              J_x=H\sum_{y\in S}G'_T(x,y).
$$
By (3) and global rotation,
$$
 \begin{split}
  0\le M'_x-M_x^b\le J_x&= M'_x-M_x^b+\sum_y b_y[G_T^b(x,y)-G'_T(x,y)],\\
  0&\le G'_T\le G_T^b\le G_T,\qquad M'_x\le C_0 M+J_x .
 \end{split}                                                     \tag{8}
$$
In particular $h\sum_y(G_T^b-G'_T)(x,y)\le J_x$. The last upper bound uses the uniform-field row sum of $G_T$.

Take integer $r\ge2$ in lattice steps and a site $x$ at torus maximum distance greater than $2r+1$ from $S$. Choose $w$ zero through distance $r$ from $x$, one beyond $2r$, linear in between. Apply the local rotation $D_up_u=\sigma_u$, $D_u\sigma_u=-p_u$ with coefficient $w_u$ to the insertion $p_x$, summing over sites as in [the rotation identity (14)](../gap.md#5-a-direct-lower-bound-and-an-equivalence-with-susceptibility). There is no contact since $w_x=0$. The source term dominates $J_x$ and is bounded by the bond terms,
$$
 J_x\le \beta\sum_{\langle uv\rangle}|w_u-w_v|
   \big|\langle p_xp_u\sigma_v\rangle'-\langle p_xp_v\sigma_u\rangle'\big|.
$$
Writing $\tau(r)=\chi^{-1}\sum_{|y|_\infty\ge r}G_T(y)$, (4) gives
$$
  J_x\le\alpha(r)\sup_{|v-x|_\infty\le2r+1} M'_v,\qquad
  \alpha(r)=\frac{8\beta\chi}{r}\tau(r)
            \le\frac{16\pi^2\beta\chi\xi^2}{r^3}.                \tag{9}
$$
Indeed all varying edges lie at least $r$ steps from $x$. Sum both raw upper bounds and count each vertex at most eight times. The last bound is a union estimate using the four second moments. Crucially, $H$ can grow without entering the right hand side.

If $N(2r+1)$ is strictly smaller than the distance of an observation region to $S$ and $\alpha=\alpha(r)<1$, iteration of (8)–(9) through $N$ nested neighbourhoods gives
$$
           \sup_x J_x/M\le C_0\frac{\alpha}{1-\alpha}+\alpha^N/M, \tag{10}
$$
with $M'_v\le1$ at the last step. The supremum is over the region. Thus any choice making this right hand side vanish suffices. We next use one outer step and many shorter inner steps to give (2).

### How the measured excess controls the range

First, $\beta\chi=O(\xi^2)$. At an axial node $x\to1$ the matched inverse chord gives $A_{\rm ax}(x)\ge1/(1+x)$, while the [Gaussian bond shift (16)](../paper.md#4-a-single-susceptibility-ratio-detects-gaussianity) gives $\chi A_{\rm ax}(x)\le\xi^2/(\beta x)$. Also the pointwise spin norm and (3) imply $1\le M^2+4G_T(0)$ with argument zero in displacement. Since $\chi\ge G_T(0)$ and $M=f\sqrt\chi/\xi^2$, we have $M\gtrsim_f\xi^{-2}$.

For the axial transfer probability $\mu$, the [exact Jensen remainder (3)](chords/README.md#2-interpolation-from-two-spacelike-readings) is
$$
 e=\frac{t(t-a)}{(1+t)^2}
       \int\frac{(v-1)^2}{(1+av)(1+tv)}\,d\mu(v).                \tag{11}
$$
It follows by subtracting the matched identity at $a$ from the mixture at $t$. Hence $\int_{v\ge2}v/(1+av)\,d\mu\le C e$ for $t$ in a fixed compact subinterval of $(0,\infty)$ and $a\to0$, including the static atom with weight $1/a$ in this integral. Each component's displacement law has first characteristic value $1/(1+av)$, so the same cosine bound as in §2 bounds its lattice second moment by $C\xi^2v/(1+av)$. The components $v<2$ are wrapped geometric distributions with unwrapped mass proportional to $w^{|j|}$ and $v=w/[\xi^2(1-w)^2]$, including a point mass for $w=0$. They satisfy $w\le\exp(-c/\xi)$, since $4\sinh^2((-\log w)/2)=1/(\xi^2v)$. Wrapping to the nearest representative decreases distance. Combining both parts over four axes gives
$$
                  \tau(r)\le C\left[\exp(-c r/\xi)
                                     +e\,\xi^2/r^2\right].       \tag{12}
$$

Every fixed compact scaled region near the origin has distance at least $L/5$ from $S$ eventually. Use (9) first at $r_0=\lfloor L/50\rfloor$. For each site appearing in this supremum, apply (10) with
$$
 r=\left\lceil C_1\xi[\log\xi+(\xi e)^{1/3}]\right\rceil,
 \qquad N=\lceil5\log\xi\rceil .
$$
Choose $C_1$ sufficiently large. Equations (9) and (12) give $\alpha(r)\le1/2$. Condition (2) with a sufficiently large constant ensures that $2r_0+1+N(2r+1)<L/5$. As $2^{-N}/M\to0$, (8) and (10) bound $M'_v/M$ in the first supremum by a constant. Finally
$$
 \alpha(r_0)\le C\left[(\xi/z)\exp(-c'z)+\xi e/z^3\right]=o(1).
$$
Thus $J_x/M\to0$ locally uniformly, uniformly in $H$ and in the allowed baseline fields. In particular we may send $H\to\infty$ at fixed torus to fix the distant spins at $\sigma=1$.

### Why the longitudinal covariance also converges

Use the common field normalization from [the matched law (B1)](../paper.md#5-removing-the-volume-cutoff-as-well),
$$
              X^a(g)=\frac1{\xi^2\sqrt\chi}\sum_x g(x/\xi)n_x^a .
$$
For $b=h$, (8) divided by $M=h\chi$ gives a vanishing normalized transverse row loss in every compact scaled region. The change in the covariance on two compact smooth tests is bounded by this supremum times $\|g_2\|_\infty\xi^{-4}\sum_x|g_1(x/\xi)|$.

For the longitudinal channel take nonnegative smooth compact $g$ and $b_x=h(1+u g(x/\xi))$, $0\le u\le1$. The log moment function of $X^0(g)$ at $fu$ is the log partition difference along this field path. The pin's effect on that log moment function is bounded by
$$
     h\sum_x g(x/\xi)\sup_{0\le u\le1}J_x(b(u))
             \le f^2\xi^{-4}\sum_x g(x/\xi)\ o(1).
$$
To pass derivatives there is uniform exponential integrability on both sides of zero. For $|u|<1/(2\|g\|_\infty)$ all fields are at least $h/2$. In either system the variance of $X^0(g)$ after this tilt is bounded by
$$
 \frac{\chi(h/2)}{\chi(h)}\xi^{-4}\sum_x g(x/\xi)^2
            \le 2\xi^{-4}\sum_x g(x/\xi)^2 .
$$
Indeed (3) compares the longitudinal covariance to the transverse one at $h/2$, and $M(h/2)\le M(h)$. The means at zero tilt are bounded by (8) and the uniform estimate just proved. Integrating the variance bound gives the exponential moments. Along any weakly convergent pair of subsequences the limiting moment functions agree on an open positive interval and hence near zero by analyticity. Second moments converge by uniform integrability. Polarize with $g_1+g_2$ for nonnegative tests, then decompose signed tests using a compact envelope. This proves equality of the limiting centred longitudinal covariance forms.

At the infinite pin the opposite plane is deterministic. Conditional on the spins of the zero plane, the open halves $0<n<L/2$ and $-L/2<n<0$ are independent and have reflected laws. Every bond changes $n$ by zero or one in magnitude. The reflected product of a test with itself therefore has expectation a conditional squared modulus, also after centring by its pinned expectation. Both unmodified covariance limits inherit diagonal reflection positivity. Translation invariance comes from the original tori. We have made no claim that the pinned finite measure is translation invariant.

## 4. From one axial frequency to all four fields

### What is recovered by the reflection

We give details because a two-step diagonal transfer at finite cutoff can combine two momentum aliases. Work instead with either limiting finite displacement measure from §2. In orthonormal coordinates $(t,y)$ normal and tangential to a diagonal plane, Fourier transform in $y$ at any fixed real momentum $p$. This gives a finite measure $\nu_p(dt)$, real and even by central inversion and the normal reflection. The distributional kernel $\nu_p(t+s)$ for $t,s>0$ is positive in quadratic-form order. Indeed use tangential tests $R_0^{-3/2}\psi(y/R_0)e^{ip\cdot y}$ with smooth compact $\psi$ of unit two-norm in the reflected form, and send $R_0\to\infty$. Their tangential autocorrelation is bounded by one and tends to the phase. Dominated convergence applies at each $p$.

For a real nonnegative smooth unit-integral pulse $g_\epsilon$ supported in $(0,\epsilon)$ its reflected autocorrelation after a further positive time translation $u$ is
$$
 C_\epsilon(u)=\int(g_\epsilon*g_\epsilon)(r-u)\,d\nu_p(r).
$$
It is a Laplace transform of a positive measure on $[0,\infty)$. To see this, positive translations are symmetric in the reflected form and positive by the half-step. For any advancing test its squared reflected norm is bounded by $\|\nu_p\|_{\rm TV}$ times the squared ordinary two-norm. It is log convex by Cauchy–Schwarz at the midpoint. Boundedness therefore makes it nonincreasing, including for null vectors. The translations act as a strongly continuous contraction semigroup on the completed quotient. The spectral theorem gives the assertion.

In particular $C_\epsilon$ is nonnegative, decreasing, and $\int_0^\infty C_\epsilon\le\|\nu_p\|_{\rm TV}$, so $C_\epsilon(u)\le\|\nu_p\|_{\rm TV}/u$. Extract a vaguely convergent subsequence of spectral measures on compact energy intervals. Their Laplace tails above energy $E$ at $u>0$ are bounded by $\exp(-uE/2) C_\epsilon(u/2)$. The pulse approximation now shows that away from zero the displacement measure has density $\int\exp(-E|t|)d\rho_p(E)$. Finiteness excludes an atom at $E=0$ and gives $\int 2d\rho_p/E<\infty$. The only remaining measure is a contact $c_p\delta_0$. Fourier transforming in the normal coordinate gives
$$
                 c_p+\int_{E>0}\frac{2E}{E^2+q_\perp^2}\,d\rho_p(E).
                                                                    \tag{13}
$$
The contact is nonnegative as the large-$|q_\perp|$ limit of the nonnegative Fourier covariance. On each line this function is either identically zero or strictly positive with inverse concave in the squared normal momentum. We need two consequences.

* In the transverse channel at fixed remaining components $p'$, the inverse along $(q_i,q_j)=(u,u)$ is concave in $u^2$, since $q_\perp=\sqrt2u$.
* For the longitudinal channel, at fixed remaining components, changing $(a+b,0)$ to $(a,b)$ with $a,b\ge0$ cannot decrease $B$. The tangential sum stays fixed while the absolute normal difference decreases.

### The transverse induction

Take a convergent subsequence, keeping $A,B$ for its limits in signed coordinates. By (7) and the assumption at $t$, the inverse slope tends to one at every fixed positive squared axial momentum. Between $a$ and $t$ use monotonicity, and above $t$ use (7). Thus $A_{\rm ax}(x)=1/(1+x)$.

Here is the corner argument used repeatedly below. If a nondecreasing separately concave inverse on a squared-coordinate box $[0,X]^4$ takes value $c_0$ at zero and is at least $c_0+cX$ at every nonzero corner, successive lower chords give
$$
                  c_0+cX\left[1-\prod_i(1-x_i/X)\right]          \tag{14}
$$
as a lower bound throughout the box. In a limit one first uses actual lattice nodes tending to each fixed $X$. An inverse diverging at a corner also satisfies any required finite lower bound eventually. Thus (14) passes as an upper bound on the positive propagator without assuming strict positivity of its limit. Apply this to $F$ with $c_0=1$, $c\to1$ using the axial readings. Sending $X\to\infty$ after the continuum limit gives
$$
                              A(q)\le\frac1{1+|q|^2}.            \tag{15}
$$

To prove equality induct on the number of nonzero components, starting with the axes. Fix the remaining components $p'$ and add two further equal momenta $u,u$. Since $A$ is the characteristic function of a coordinate-reflection-invariant probability, the absolute value of
$$
 A(p',u,u)-A(p',u,0)-A(p',0,u)+A(p',0,0)
$$
is at most $\mathbb E[(1-\cos(uX_i))(1-\cos(uX_j))]$ for the scaled displacement $X$. Cauchy–Schwarz and axis permutation symmetry bound this by
$$
 \mathbb E[(1-\cos(uX_i))^2]
              =\frac{3-4 A_{\rm ax}(u^2)+A_{\rm ax}(4u^2)}2=O(u^4).
$$
This avoids assuming convergence of fourth displacement moments. By induction the three lower-dimensional readings are free. With $d=1+|p'|^2$ we obtain
$$
 A(p',u,u)=\frac{2}{d+u^2}-\frac1d+O(u^4),\qquad
 F(p',u,u)=d+2u^2+O(u^4).
$$
The diagonal line is positive since it is positive at zero. For any fixed $U>u>0$ its inverse slope to $U$ is at most that to $u$. Letting $u\downarrow0$ gives $F(p',U,U)\le d+2U^2$, with equality by (15). Coordinate monotonicity gives positivity of $A$ inside each such square. On the square $F(p',u_1,u_2)-d-u_1^2-u_2^2$ is nonnegative and separately concave in the squared variables. It vanishes on the diagonal. Holding one positive squared coordinate fixed and using any larger square, a nonnegative concave function vanishing at an interior point must vanish on the entire line. The axes were known. This completes the induction.

### The longitudinal excess cannot be hidden on an axis

By (5), dividing by $z^4$ and taking Riemann sums first over compact scaled momenta and then exhausting space, we have
$$
          \int_{\mathbb R^4}|A(q)-B(q)|^2\frac{d^4q}{(2\pi)^4}
                           \le f^2D                             \tag{16}
$$
where $D=1-B(0)$ now denotes the subsequential limit. If $B(0)=0$ then $B$ vanishes by coordinate monotonicity, contradicting the logarithmic divergence of the squared free propagator. Hence $R=B(0)>0$.

We claim that $G_{\rm ax}(x)\ge 1/R+x$ wherever finite. Otherwise a positive longitudinal reading at some $x_0>0$ gives an inverse slope $c<1$ from zero. By monotonicity $c\ge0$. By concavity,
$$
                     G_{\rm ax}(X)\le 1/R+cX\quad(X\ge x_0).
$$
For each fixed $X>x_0$ one may first solve the finite chord inequality at the intermediate node $x_0$ for an upper bound on the far inverse. This also proves positivity of the limit there. Now split an axial momentum of length $\sum_i|q_i|$ into the four components by successive diagonal comparisons from (13). At large momentum this gives
$$
                  B(q)\ge \frac1{1/R+c(\sum_i|q_i|)^2}.
$$
There is an open angular region of positive solid angle about the first axis where $c(\sum_i|q_i|)^2\le(1-\epsilon)|q|^2$ for some $\epsilon>0$. There $B$ exceeds free $A$ by at least a constant times $|q|^{-2}$ at large radius. Its squared difference has divergent integral in four dimensions, contradicting (16).

Use (14) with intercept $1/R$ and axial slope bounded below by one. It gives $B(q)\le(1/R+|q|^2)^{-1}$. Therefore
$$
       A(q)-B(q)\ge\frac{D}{(1+|q|^2)(1+R|q|^2)}
                       \ge\frac{D}{(1+|q|^2)^2}.               \tag{17}
$$
Applying (6) on each fixed scaled cube gives an upper bound $f^2$ on the integral of $A-B$ with a product tent of that width and measure $d^4q/(2\pi)^4$. Its lower bound from (17) grows logarithmically with the width unless $D=0$. No unweighted signed sum has been passed through an uncontrolled ultraviolet limit. Since $0\le G_L\le G_T$ in displacement and their limiting masses now agree, $B=A$. The [joint Gaussianity theorem](../paper.md#why-equality-gives-gaussian-fields) completes Theorem 1.

## 5. The missing reflection is a measurable condition

### A conditional alternative to the size restriction

On the unmodified torus let $U,V_*$ be the complete spin data on the zero and opposite planes. Let $S_*$ denote the half-period shift acting on the second plane. For a real centred compact linear smear $Z$ in the positive half set
$$
 g(U,V_*)=\mathbb E[Z\mid U,V_*],\quad
 g'=g(U,S_* V_*),\qquad g_\pm=(g\pm g')/2.
$$
The open halves are conditionally independent given both planes. Reflection gives $\mathbb E[\Theta Z\mid U,V_*]=g'$ and preserves the joint law of the two planes. Thus
$$
 \mathbb E[Z\Theta Z]=\|g_+\|_2^2-\|g_-\|_2^2,\qquad
 \|g_-\|_2^2\le\|g-\mathbb E[Z\mid U]\|_2^2 .                   \tag{18}
$$
This compares predictions at two orientations of the same distant boundary. Conditional redraws of the open half at the two boundary choices can estimate the product of means using independent redraws.

For any joint growth of $\xi,z$, if $\|g_-\|_2\to0$ for every fixed compact positive-half test in the two channels, their limits have the required diagonal reflections. This suffices in place of (2). One countable dense family of smooth tests suffices by the uniform $L^2$ covariance bounds from §2. There is also a sufficient condition involving only one binary outcome for each test. The fourth moments of $Z$ are bounded by the [transverse exponential bound (10)](../paper.md#3-finite-stiffness-and-a-uniform-bound-at-every-order) and the longitudinal tilt argument of §3. Given $Z$, draw a sign $\epsilon_b$ with conditional mean $\operatorname{clip}_{[-b,b]}(Z)/b$ using independent randomness. For mutual information in nats,
$$
      \|g_-\|_2\le \frac{\|Z\|_4^2}{b}
                 +b\sqrt{2 I(\epsilon_b;V_*\mid U)}.           \tag{19}
$$
Indeed the change of a conditional sign mean squared is bounded by twice the conditional relative entropy by Pinsker's inequality. Project the clipped variable onto the difference of the two nested conditional-expectation spaces in (18), and bound the clipped tail by its $L^2$ norm. Vanishing information at each fixed $b$, followed by $b\to\infty$, suffices. Conversely, on a convergent sequence with free axial readings and positive limiting deficit, some reflected covariance must be strictly negative by §4. Equation (18) then bounds at least one such prediction difference away from zero, and (19) does the same for the conditional information at a sufficiently large fixed clipping level. Two-point displacement tails alone do not estimate this conditional information here.

### Every axial reading can be free in a two-point model

Set
$$
 A_0=\frac1{1+\sum x_i},\qquad C=\prod_i\frac1{1+x_i},\qquad
 A=\lambda A_0+(1-\lambda)C,\qquad B=A-DC ,
$$
with $0<\lambda<1$ and $0<D<\min(1-\lambda,16f^2)$. These are positive coordinate Stieltjes mixtures. The displacement kernels are nonnegative by the massive lattice resolvent and its one-dimensional products, with longitudinal bounded by transverse. Even the full Fourier sign $\delta=DC\ge0$ holds. Every transverse axial index is exactly free.

In one direction, wrapping the geometric Green function gives
$$
 S_1=\sum_{j=0}^{L-1}\frac1{1+4\xi^2\sin^2(\pi j/L)}
      =\frac{L}{\sqrt{1+4\xi^2}}\coth\!\left[L\operatorname{arsinh}
                                       \frac1{2\xi}\right].
$$
Thus $S_1/z\to1/2$ in any joint limit, and $\sum\delta=D S_1^4\le f^2z^4$ eventually. The displacement cap follows since the inverse Fourier transform of $DC$ is maximized at zero. Choosing
$$
 \chi=\frac{V}{4\lambda\sum A_0+[4(1-\lambda)-D]S_1^4+f^2 z^4},
 \quad M=f\sqrt\chi/\xi^2,\qquad h=M/\chi
$$
also satisfies the one-site spin trace and source normalizations algebraically.

At zero tangential momentum along one pair-diagonal normal the limiting Fourier kernel is
$$
 \frac{\lambda}{1+q_\perp^2}
       +\frac{1-\lambda}{(1+q_\perp^2/2)^2}.
$$
At positive normal time its inverse transform is
$$
 C_*(t)=\frac\lambda2 e^{-t}
       +\frac{1-\lambda}{2\sqrt2}(1+\sqrt2 t)e^{-\sqrt2 t}.
$$
For three distinct positive times $t_i$, choose real weights $c_i$ with
$$
 \sum c_i e^{-t_i}=0,\qquad
 \sum c_i e^{-\sqrt2 t_i}=1,\qquad
 \sum c_i t_i e^{-\sqrt2 t_i}=-1 .
$$
The system is invertible by strict convexity of $\exp((\sqrt2-1)t)$ after rescaling the columns. The reflected quadratic form is
$$
       \sum_{ij}c_i c_j C_*(t_i+t_j)
           =\frac{1-\lambda}{2\sqrt2}(1-2\sqrt2)<0 .
$$
Small smooth time pulses and a sufficiently broad compact tangential packet retain this strict failure. The example is a test of the two-point hypotheses only. It supplies no local spin law or higher source derivatives. Its excess diagonal inverse is directly accessible in the [registered directional comparison](curvature/plan.md).

## 6. A finite-box lower bound and a second route to Gaussianity

No diagonal reflection is required in this section. Choose available squared axial frequencies $0<u<X$. Define
$$
 c=\frac{\min\{F_{\rm ax}(X),G_{\rm ax}(X)\}-1}{X},\qquad
 p(x)=\prod_i(1-x_i/X),\qquad P=(1-u/X)^4.
$$
By the first axial chord and monotonicity $0\le c\le1$. If $A_{\rm ax}(X)\ge B_{\rm ax}(X)$ one can compute $c$ using just $F_{\rm ax}(X)$. This one sign follows from the [signed-profile argument](mode-response.md#1-the-matched-tori-and-the-cone) conditional on [D’Ambrosio's unreviewed finite-graph cone theorem](https://hexagonmath.org/pdf/2612.05780v2#page=2). Retaining the measured minimum avoids that assumption.

Let $F_{\rm diag}(u)$ denote the inverse at four equal squared coordinates $u$. Put
$$
 L_*(x)=1+cX(1-p(x)),\quad
 \Gamma=F_{\rm diag}(u)-1-cX(1-P),\quad E=\Gamma/P.
$$
Lower chords from the corners give $F\ge L_*$ and $G\ge L_*+Kp$ on $[0,X]^4$. The residual $F-L_*$ is nonnegative and separately concave since $L_*$ is separately affine. Thus $\Gamma\ge0$. At each $x_i\le u$, interpolation from $x_i$ to $X$ bounds the residual at $u$ below by $(X-u)/(X-x_i)$ times that at $x_i$. Iterating yields
$$
 0\le F(x)-L_*(x)\le E p(x),\qquad G(x)-F(x)\ge(K-E)p(x).
$$
Hence if $H=KP-\Gamma>0$, then on **every mode of the inner box** $x_i\le u$,
$$
             \delta(k)\ge\frac{H}{(1+cs+E)(1+cs+E+H)} .         \tag{20}
$$
Indeed $F\le1+cs+E$ there, and $1/F-1/G$ increases in $G-F$ and decreases in $F$ for positive splitting. This proves an inverse-splitting estimate throughout the box from a small number of readings.

Choose the product tent $W_n$ of (6) with $u=4\xi^2\sin^2(\pi n/L)$ and set
$$
                    T_E=\sum_k\frac{W_n(k)}{(1+cs+E)^2}.
$$
For $H>0$ equations (6) and (20) give $Y\ge H T_E/[1+H/(1+E)]$. Therefore whenever $T_E>Y/(1+E)$, including the trivial branch $H\le0$,
$$
           K\le\frac1P\left[\Gamma+
                   \frac{Y}{T_E-Y/(1+E)}\right],\qquad
           D=\frac{K}{1+K}.                                     \tag{21}
$$
The full mode sign would also allow an indicator instead of the tent.

For $z\ge z_0>0$, $u\to\infty$ and $u/X\to0$, on any subsequence with bounded $\Gamma$,
$$
 \frac{T_E}{z^4}\ge\frac{\log u}{16\pi^2}-O_{z_0,\sup E}(1),
 \qquad \limsup (KP-\Gamma)_+\log u\le16\pi^2 f^2 .              \tag{22}
$$
To see the logarithm take $q=2\pi j/z$ and $|q|\le\sqrt u$. This ball fits inside the grid box, $s\le|q|^2$ and $W_n\ge1-2|q|/\sqrt u$ there. The tent loss is bounded by the radial integral of $r^4/(1+r^2)^2$ divided by $\sqrt u$ plus a bounded cell error. Outside a fixed ball the gradient of $(1+E+|q|^2)^{-2}$ is $O(|q|^{-5})$. The mesh is bounded above, giving bounded total cell and boundary errors. The coefficient is $2\pi^2/(2\pi)^4$ times $\log\sqrt u$. Now apply (21).

Consequently $\Gamma\to0$ forces $D\to0$. A deficit $D\ge d>0$ persisting along the sequence requires $\liminf\Gamma\ge d/(1-d)$ for $d<1$. If $u^2/X\to0$, the required additive excess is $F_{\rm diag}(u)-1-4cu\ge d/(1-d)-o(1)$. Fractional agreement of the slopes up to $o(1)$ is insufficient.

### Two fixed additional indices at fixed physical size

This version assumes the high axial sign at the outer nodes used below. Choose two available squared axial values $0<t<v$ bounded above and separated from each other and zero uniformly. At fixed $z$ take the first and second nodes, so $b(t)=1$ by matching. Set
$$
 \epsilon=b(t)-b(v)+[F_{\rm diag}(t)-1-4t b(t)]_+ ,\qquad
 N=\min(\epsilon^{-1/2},\xi^2),
$$
using infinity in the first entry for zero excess. As $N\to\infty$ choose a grid point $X\asymp N$. This is possible since the mesh in $\sqrt x$ is bounded above. Convexity of $b$ as in (7) gives
$$
             b(t)-b(X)\le\frac{X-t}{v-t}[b(t)-b(v)] .
$$
Here $c=b(X)$. At the low diagonal the nonnegative residual $F-L_*$ is therefore at most
$$
 \epsilon+4t\frac{X-t}{v-t}\epsilon+6t^2/X=O(1/N),
$$
using $1-(1-t/X)^4\ge4t/X-6t^2/X^2$. For $u\ge t$ concavity between zero and $u$ in each coordinate yields $\Gamma\le(u/t)^4 (F-L_*)(t,t,t,t)$. Choose $u\asymp N^{1/4}/\log N$ on the grid. Then $\Gamma=O((\log N)^{-4})$ and (22) gives
$$
                      \limsup D\log N\le64\pi^2 f^2 .            \tag{23}
$$
This coefficient is sufficient, without an optimality claim. At fixed $z$ the second axial reading and the first body diagonal suffice if the high sign is available. This controls the field law through $D$. Gaussianity alone in that finite-size criterion does not specify a free dispersion.

### A two-point family attaining the evasion threshold

For contrast with the example in §5, here even a radial spectral model can evade growth if it pays exactly the intercept in (22). Adapt [the matched spectral example (S4)](../paper.md#what-can-replace-a-single-pole) to the grid. Choose $0<\lambda<1/2$, $m_0=1+\lambda$, $H_0=m_0/(m_0^2-\lambda^2)$ and $r=m_0+b_* s$. Take
$$
 A=\frac1{2H_0}\left(\frac1{r-\lambda}+\frac1{r+\lambda}\right),
 \qquad B=\frac1{H_0r}.
$$
The matching at $a$ requires $H_0 b_*[1+\lambda^2/(m_0(m_0+b_* a))]=1$. The left side increases from zero to infinity and the solution stays between two positive constants. Directly
$$
 K=H_0\lambda^2/m_0,\qquad G-F=H_0\lambda^2/r,\qquad
 \delta=\frac{\lambda^2}{H_0r(r^2-\lambda^2)}.
$$
Both propagators have positive transfer measures. Their difference in displacement is nonnegative as an integral of lattice heat kernels with weights $H_0^{-1}\exp(-m_0 v)(\cosh(\lambda v)-1)$. Also $\sum\delta\le C(z_0)\lambda^2 z^4$ by $s\ge (4/\pi^2)|2\pi j/z|^2$ on the centred grid and integrability of $(1+|q|^2)^{-3}$. Thus small fixed $\lambda$ at prescribed $f,z_0$ meets the displacement cap, since the maximum is at zero. The one-site trace again follows by setting $\chi=V/(\sum_k(3A+B)+Y)$.

Here $F(s)=1+H_0 b_*s+K(1-m_0/r)$. Therefore $\Gamma=K+o(1)$ whenever $u\to\infty$ and $u^2/X\to0$. The response is of order $|q|^{-6}$ before lattice distortions, summable in four dimensions. This example satisfies the displayed two-point requirements. No generating functional with the required higher Ward derivatives and local spin lengths is asserted.

## 7. A dynamical comparison and what remains to measure

The same nearest-neighbour compact model at large component number has a useful positive mechanism. Take the component number to infinity **first** at each fixed $L$. In [the strictly concave saddle calculation, §8](../paper.md#8-the-same-compact-action-at-large-component-number), use its variables $C=(r+b\mathcal L)^{-1}$ and $M=H/r$. Let the longitudinal field vary locally. The diagonal multipliers $r_x$ enforcing $C_{xx}+m_x^2=1$ vary as well. The negative definite saddle Hessian justifies differentiation. The stationarity equations give
$$
 C^{-1}dm=dH-M\,dr,\qquad 2M\,dm=(C\circ C)dr,
$$
where $\circ$ means entrywise product. The second follows by differentiating $C$ against the diagonal perturbation. Thus with $\Pi(k)=V^{-1}\sum_q\widehat C(q)\widehat C(q+k)>0$,
$$
 A(k)=r\widehat C(k)=(1+s)^{-1},\qquad
 B(k)=\frac r{\widehat C(k)^{-1}+2M^2/\Pi(k)},\qquad
 G-F=\frac{2M^2}{r\Pi(k)}\ge\frac{2M^2}{r\Pi(0)}=K .
$$
The inequality is Cauchy–Schwarz on the convolution. The longitudinal response is $dm/dH$ in field units with bare field $NH$ for $N$ components. The two susceptibilities share the leading $1/N$ normalization. In particular $\delta(k)\ge D(1+s)^{-2}$ for every mode at the saddle. The local length constraint has forced the response to extend over the full logarithmic range. This calculation gives no uniform remainder at four components.

For four components the [registered curvature experiment](curvature/plan.md) compares axial and diagonal inverse slopes at the same physical momentum, allowing for the lattice kinetic mismatch. It also measures the two separate slacks whose minimum is $H$ in (20). The first diagonal is a finite window, and the planned boxes have fixed $z$. Even a clear positive margin there would need control out to growing physical momenta. For the one-reading theorem the decisive open problem is whether the transverse excess vanishes along the matched joint trajectory. A failure of that sufficient condition alone would not prove a surviving interaction.
