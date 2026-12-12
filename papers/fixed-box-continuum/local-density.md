---
title: "How much of a charge band can one small interval see?"
subtitle: "Exact one-time density coverage in a massless colour box"
date: 12 December 2026
---

## Result

In the open one-flavour $SU(3)$ box at zero quark mass, restrict
measurements to a single time and a spatial interval $I$. Allow
arbitrary bounded functions of the smeared quark number there.
How much of the least visible state in a whole low band can these
sources capture? The answer depends strongly on position. Write
$\theta=\pi x/L$ and measure widths in this angle. Let $\beta_J(I)$
be the smallest squared projection of a unit vector of charge
grades $1,\ldots,J$ onto the closed source space.

For a small interval of angular half-width $\delta$ about a fixed
interior point $\theta_0$, the result is
$$
 \begin{array}{c|c}
 I & \beta_J(I)\quad(\delta\downarrow0)\\\hline
 (\theta_0-\delta,\theta_0+\delta),\quad \theta_0\ne\pi/2
       &\sim C_J(\theta_0)\,\delta^{2J}\\
 (\pi/2-\delta,\pi/2+\delta)
       &\sim \delta^{4J}/8^J\\
 (0,\delta)\ \text{or}\ (\pi-\delta,\pi)
       &\sim C_J^{\rm wall}\,\delta^{4J-2}
 \end{array}
$$
All constants are strictly positive. We give their calculation
and the exact answer at any fixed width. Through grade two, for
example, the worst direction at the centre is the double excitation
of the fundamental oscillator. At the wall it is a linear combination
of the two one-oscillator states.

If we also use the one-time **bond current** with support there,
the closed source space contains the entire charge tower at every
positive width. This is a density statement in Hilbert norm.
Large coefficients and large cancellations can be needed to realize
a particular approximation. No analogous conclusion for arbitrary
colour excitations is implied.

## Which Hilbert space and which sources?

Take the spatial continuum limit at fixed length $L$, coupling
$g$, zero exterior flux and $m=0$. In the neutral singlet sector
the [charge algebra and colour estimate](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/charge-supercurrent.md)
give $H=\omega L_0+H_c$, $\omega=\pi/L$. The two terms act in
different factors. Fix a normalized colour ground vector and the
charge vacuum. Denote the product by $\Omega$.
For the charge oscillators $[b_j,b_k^\dagger]=\delta_{jk}$,
$L_0=\sum_{k>0}k b_k^\dagger b_k$. A state with occupation numbers
$n_k$ has charge grade $\sum k n_k$. Keep the **entire** charge
band through grade $J$ with the vacuum excluded, writing $E_J$
for this subspace. Its dimension is $\sum_{j=1}^J p(j)$ where
$p$ counts partitions. This is the complete neutral excitation
band through $J\omega$ if the colour ground is simple and the
first colour excitation exceeds $J\omega$. In particular this
holds for $J=1$ at $0\le gL\le15$, $J=2$ at $0<gL\le15$ and
$J=3$ at $7\le gL\le12$. Elsewhere our answer applies to
the tower over the chosen colour vector.

For smooth real $f$ supported in $I$ in the angular coordinate put
$$
 R(f)=\sum_{k>0}a_k(f)(b_k+b_k^\dagger),\qquad
 a_k(f)=\frac{\sqrt{3k}}{\pi}\int_I f(\theta)\cos(k\theta)\,d\theta .
$$
This is the quark number normalization, three per baryon.
Take the closed complex span $\mathcal V_I$ of
$e^{iR(f)}\Omega$, allowing $f=0$. Centering gives the same
projections of excited vectors. All bounded measurable functions
of finitely many of the commuting densities give the same closure,
by uniqueness of Fourier transforms of finite measures. The
quantity of interest is
$$
 \beta_J(I)=\min_{v\in E_J,\ \|v\|=1}\|P_{\mathcal V_I}v\|^2.
$$
The order of limits matters. These are functions of continuum
smeared densities. Unrestricted sequences of cutoff operators
with no such limit could have a different optimum.

### Reduction to a small matrix

Let $H_I$ be the closed complex span of $a(f)$ in $\ell^2(\mathbb N)$.
The source space is the full symmetric Fock space over $H_I$,
times the fixed colour vector. Indeed the exponential gives the
coherent vector with components
$e^{-\|a\|^2/2}(ia)^{\otimes l}/\sqrt{l!}$. Differentiate in
real test amplitudes at zero after removing the scalar Gaussian.
Mixed derivatives give all symmetric products. Conversely each
coherent vector is in this Fock space. In particular nonlinear
measurements cannot improve access to a single quantum beyond
projection onto $H_I$.

Write $G_{mn}=\langle e_m,P_{H_I}e_n\rangle$ for
$1\le m,n\le J$. In the $l$-particle subspace use sorted lists
$\lambda=(k_1,\ldots,k_l)$ of positive indices with
$|\lambda|=\sum k_i\le J$. Write $m_j(\lambda)$ for the number
of occurrences of $j$. For any matrix $D$ denote by $D^{[l]}$
the corresponding restriction of its symmetric power, with entries
$$
 (D^{[l]})_{\lambda\nu}=
 \frac{\operatorname{per}[D_{k_i,\nu_j}]_{i,j=1}^l}
 {\sqrt{\prod_j m_j(\lambda)!\,m_j(\nu)!}} .
$$
The permanent sums over permutations with no signs. Fock projection
is the symmetric power of one-particle projection in each number
sector. Consequently
$$
              \beta_J(I)=\min_{1\le l\le J}\lambda_{\min}(G^{[l]}).
 \tag{1}
$$
The matrix $G$ is positive definite on each such finite set of
labels. Otherwise a nonzero finite linear combination of cosines
would vanish on an open interval. Tensor products and compression
preserve positive definiteness. Thus the closed source space has
a strictly positive lower projection at every fixed width.

## Exact coverage at finite spatial range

In this section use $x$ for a cosine coordinate. For a single angular interval $I\subset(0,\pi)$ put $x=\cos\theta$
and write $a<x<b$ for its image. Set
$$
 c=\frac{a+b}{2},\qquad d=\frac{b-a}{2},\qquad
 \Delta(x)=\sqrt{(x-a)(b-x)},\qquad W(x)=\sqrt{1-x^2}\,\Delta(x).
$$
A wall corresponds to $a=-1$ or $b=1$. The physical length of
the support is $L(\arccos a-\arccos b)/\pi$.
We first compute the one-oscillator projection matrix
$G_{mn}=\langle e_m,P_{H_I}e_n\rangle$ in the unit mode basis.
The answer for any number of modes needs just one scalar elliptic
ratio. The full interval has $G=1$ as an operator. Assume below
that the complement has positive length.

### From the density norm to a mixed boundary problem

Write $f=f_0+\sum_{k\ge1}f_k\cos(k\theta)$. Its vector of density
amplitudes is $(\sqrt{3k}\,f_k/2)_{k\ge1}$. On the half-strip
$0<\theta<\pi$, $y>0$ the harmonic extension with Neumann sides
multiplies the $k$th cosine by $e^{-ky}$. Its Dirichlet integral
is $(\pi/2)\sum k|f_k|^2$. Thus the squared vector norm is
$3/(2\pi)$ times this integral. Constants are immaterial.
Represent a supported trace by setting it to zero on the
complement.

To project the trace $\cos(n\theta)$, impose zero Dirichlet
values on the complement, retain Neumann sides, and prescribe
outward normal derivative $n\cos(n\theta)$ on $I$.
This is the orthogonality condition by Green's formula against
supported variations. The conformal change $z=\cos(\theta-iy)$
maps the half-strip to the upper half-plane and preserves the
Dirichlet integral. On the real line the desired flux on $(a,b)$
is now $n T_n(x)/\sqrt{1-x^2}$, where $T_n(\cos\theta)=\cos(n\theta)$.
The rays outside $[-1,1]$ have zero flux. The remaining segments of
$[-1,1]$ have zero trace.

Define a polynomial on $(a,b)$ by
$$
 h_n(x)=\frac n\pi\operatorname{pv}\int_a^b
             \frac{T_n(t)\Delta(t)}{x-t}\,dt .
$$
For an interior interval put
$$
 B_n=\frac{\int_a^b h_n(x)\,dx/W(x)}{\int_a^b dx/W(x)} .
$$
At a wall use $B_n=h_n(1)$ for $b=1$ and $B_n=h_n(-1)$ for
$a=-1$. The projected trace $f^{(n)}(x)$ is zero on the Dirichlet
segments. On the open support it is obtained by integration from
a Dirichlet endpoint using
$$
                 \frac{df^{(n)}}{dx}=\frac{B_n-h_n(x)}{W(x)} .
$$

To prove this formula, choose the root
$P(z)=\sqrt{(z+1)(z-a)(z-b)(z-1)}$ asymptotic to $z^2$,
with cuts on the Dirichlet segments. Above $(a,b)$ its value
is $-W(x)$. Take the real part of a primitive of
$$
 \frac1{P(z)}\left[
  \frac n\pi\int_a^b\frac{T_n(t)\Delta(t)}{z-t}\,dt-B_n
 \right].
$$
The real part of this derivative is the tangential derivative of
the harmonic function and the imaginary part is its outward flux.
The upper boundary value of the Cauchy integral in brackets,
before subtracting $B_n$, is
$h_n(x)-in T_n(x)\Delta(x)$. Thus the required flux and trace
derivative hold. Outside $[-1,1]$ the derivative is real and on
the Dirichlet segments it is imaginary. The interior value of
$B_n$ makes the two trace constants equal. At a wall $P$ has
a simple zero there, and the wall choice cancels the constant
in the numerator. The derivative is then at worst inverse square
root at each endpoint and $O(|z|^{-2})$ at infinity. These
bounds give finite Dirichlet energy and no endpoint atom in the
flux. The free additive constant sets the Dirichlet values to zero.

For the closure of smooth supported traces, one may cut off the
solution near a mixed endpoint at cost tending to zero in energy,
since it vanishes there as $O(\sqrt r)$ at distance $r$.
At a wall the bounded trace need not vanish. A logarithmic radial
cutoff between radii $\epsilon^2$ and $\epsilon$ has Dirichlet
cost $O(1/|\log\epsilon|)$ and suffices. Approximation away from
the endpoints is smooth. Thus the solution is in the required
closed subspace. The variational orthogonality proves it is the
unique projection.

### Evaluation using one elliptic ratio

Let $U_j(\cos\theta)=\sin((j+1)\theta)/\sin\theta$ and
$\langle p\rangle=\pi^{-1}\int_a^b p(x)\,dx/\Delta(x)$.
For unit inputs the normalization above gives
$$
 \begin{aligned}
 G_{mn}
 &=\frac2\pi\sqrt{\frac mn}\int_a^b
            \frac{T_m(x)f^{(n)}(x)}{\sqrt{1-x^2}}\,dx\\
 &=\boxed{\displaystyle
   \frac{2}{\sqrt{mn}}\left\langle
          U_{m-1}(x)(B_n-h_n(x))\right\rangle}.
 \end{aligned}
$$
In the second line integrate by parts using
$(\sqrt{1-x^2}U_{m-1})'=-mT_m/\sqrt{1-x^2}$.
The boundary terms vanish even at a wall.

All the $h_n$ are calculated by a finite transform. Expand
$T_n(c+du)=\sum_{j=0}^n t_{nj}U_j(u)$. Then
$$
            h_n(c+dv)=nd\sum_{j=0}^n t_{nj}T_{j+1}(v).
$$
Indeed the Cauchy transform
$\pi^{-1}\int_{-1}^1\sqrt{1-u^2}U_j(u)\,du/(z-u)$ is
$(z-\sqrt{z^2-1})^{j+1}$ with the root asymptotic to $z$.
For $j=0$ substitute $u=\cos\phi$ and integrate using
$\tan(\phi/2)$, then use the $U_j$ recurrence and the vanishing
weighted mean of $U_j$ for $j>0$. The real part on the cut proves
the transform. In particular $\langle h_n\rangle=0$ and
$h_1=x(x-c)-d^2/2$.

Put $g_1=G_{11}=2B_1$ and $\mu_n=\langle U_{n-1}\rangle$.
Symmetry $G_{1n}=G_{n1}$ gives
$$
       B_n=\mu_n g_1/2-\langle U_{n-1}h_1\rangle .
$$
Thus the dependence of the matrix on $g_1$ is a rank-one term with
entries $g_1\mu_m\mu_n/\sqrt{mn}$. Everything else is a polynomial
moment of the arcsine measure. In terms of the complete elliptic
integrals with **modulus** $k$ in
[the DLMF convention](https://dlmf.nist.gov/19.2#ii), the result is
$$
 \boxed{\displaystyle
 g_1=1-c^2-(1-a)(1+b)\frac{E(k)}{K(k)},\qquad
 k^2=\frac{2(b-a)}{(1-a)(1+b)} .}
$$
At a wall the ratio is zero by continuity and $g_1=2d-d^2$.
For a centred interval $a=-d$, $b=d$ an equivalent expression is
$g_1=2-2E(d)/K(d)-d^2$, by direct integration of $h_1/W$.

For the general formula integrate the exact derivative
$$
 \left(\frac{W(x)}{x+1}\right)'=
 \frac{x^2-cx-(1+c)+(1+a)(1+b)/(x+1)}{W(x)}
$$
on the interior support. Under
$v=(1+b)(x-a)/[(b-a)(x+1)]$, the measure $dx/W(x)$ is proportional
to $dv/\sqrt{v(1-v)(1-k^2v)}$, so the mean of $v$ is
$(1-E(k)/K(k))/k^2$.
Since $1/(x+1)=[1-(b-a)v/(1+b)]/(1+a)$, substitution into
$2B_1$ gives the displayed expression. The approach to a wall is
slow. For fixed $a>-1$ the leading deficit from the wall value
as $b\uparrow1$ is $2(1-a)/\log(4/k')$,
where $k'=\sqrt{(1+a)(1-b)/[(1-a)(1+b)]}$, by
[the standard elliptic asymptotics](https://dlmf.nist.gov/19.12).

### Which excitation limits the grade-two test?

The blocks in (1) group together different grades of the same
oscillator count. Taking each grade separately can miss cancellations.
At $J=2$ the two possibilities can be distinguished exactly.
The remaining matrix entries are
$$
 G_{12}=\sqrt2\,c(g_1-d^2),\qquad
 G_{22}=2c^2g_1-6c^2d^2+2d^2-d^4.
$$
For $c=0$ we have $g_1\le d^2$ from the weighted average of
$h_1$. Thus $G_{22}\ge d^4\ge g_1^2$, the off-diagonal entry
vanishes and the double occupation of mode one gives
$\beta_2=g_1^2$. At either wall $c=\pm(1-d)$, and
$$
 \det(G-g_1^2 I_2)=2d^3(1-d)^4(5d-12)<0\quad (0<d<1).
$$
There $\beta_2$ is the smaller one-oscillator eigenvalue,
strictly below $g_1^2$. The limiting direction need not have
the same oscillator count in the two geometries.

The [finite formula evaluator](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/local_density_exact.py)
uses polynomial recurrences and high-precision arithmetic.
Run `python3 local_density_exact.py --grade 3` in the paper
directory. The printed decimals are numerical evaluations.
The formulas apply to a connected spatial interval, the density
profiles at one time and the charge tower over the chosen colour
ground vector. Enlarging the operator family or the target space
can change the projection problem.

## Shrinking the observation interval

We now compute the leading power and coefficient at each fixed $J$.
It is useful to do this independently of the finite-width formula.
The one-particle matrix is the Gram matrix of the linear functionals
$a_k$ on the supported profiles in the norm $\|a(f)\|$.
Extend profiles evenly to the circle and use $|\partial|$ for the
Fourier multiplier of absolute frequency. Then
$$
 \|a(f)\|^2=\frac3{4\pi}\int_{-\pi}^{\pi}
                     f|\partial|f\,d\theta .
$$
For an interior interval there are two reflected arcs. Write
$F(u)=f(\theta_0+\delta u)$ on $|u|<1$, extended by zero on the
line. At a wall take the even profile on the one merged arc using
the same coordinate. Put
$\mathcal E(F)=\int_{\mathbb R}F|\partial|F\,du$.
For fixed $\theta_0$ as $\delta\to0$,
$$
 \|a(f)\|^2=(1+O(\delta^2))\,
 \begin{cases}
  3\mathcal E(F)/(2\pi),&\text{interior},\\
  3\mathcal E(F)/(4\pi),&\text{wall}.
 \end{cases}
$$
This is a relative comparison of forms for **all** such profiles.
For the line the energy is the homogeneous half-derivative form
with kernel $1/(u-v)^2$ in the squared-difference integral.
Periodizing one arc only adds interactions between distinct
translates of that arc. The mixed kernel is bounded by the
summable inverse squares of their separations. The second arc,
when present, is also at fixed positive distance. Thus the
errors are bounded by $C\delta^2\|F\|_1^2$.
The line energy controls $\|F\|_2^2$ by retaining the interaction
with $2<v<3$, where the function vanishes. Scaling leaves that
energy unchanged. Duality gives the same relative comparison
for $G$, and taking any fixed tensor power and compression
preserves the comparison up to a change in the constant.
In particular the error does not have to be subtracted as an
absolute perturbation of a small eigenvalue.

### The line calculation

Use $U_r$ for the Chebyshev polynomial of the second kind. With
zero extension outside $(-1,1)$,
$$
 |\partial|[\sqrt{1-u^2}\,U_r(u)]=(r+1)U_r(u)\quad (|u|<1).
$$
Indeed the Hilbert transform with kernel $1/(\pi(u-v))$ sends
the expression in brackets to $T_{r+1}(u)$ on the interval.
The semicircle integral gives the identity at $r=0$, and the
Chebyshev recurrence and orthogonality give it successively.
Differentiation yields the formula. The square-root profiles
belong to the supported energy closure, as follows also by first
dilating slightly toward the centre and then smoothing in the
line energy norm. For related fractional Laplace identities see
[Dyda, Kuznetsov and Kwaśnicki](https://arxiv.org/abs/1509.08533).

Write $c_{rk}(\delta)$ for the $U_r$ coefficient of
$\cos(k(\theta_0+\delta u))$ on the line interval with weight
$\sqrt{1-u^2}$. Orthogonality gives squared norm $\pi/2$
for each $U_r$ with that weight. Thus the comparison Gram matrix
is $B^*B$ with
$$
 B_{rk}=\frac{\delta\sqrt k}{\sqrt{r+1}}c_{rk}(\delta),
 \quad
 B_{rk}=\delta^{r+1}
 \left(\frac{\sqrt k\,\partial_\theta^r\cos(k\theta_0)}
  {2^r r!\sqrt{r+1}}+O_J(\delta^2)\right).
 \tag{2}
$$
At a wall keep only even rows and divide each entry by $\sqrt2$,
since the functional has half the integral and the norm squared
has half the factor. The opposite wall adds column signs.
The leading power follows from the leading coefficient $2^r$
of $U_r$ and parity. Taylor remainders also bound the whole tail
in rows $r\ge R$ by $O_{R,J}(\delta^{R+1})$ in norm for fixed $R$.
For example subtract the polynomial through degree $R-1$
before taking the weighted square norm of the coefficients.
The same reasoning applies to tensor products by collecting
the total Taylor degrees.

### Generic interior points

Label row $r$ in (2) by $j=r+1$ and denote its leading coefficient
matrix by $B_0$. For every $h\le J$ its first $h$ rows and columns
have nonzero determinant if $\theta_0\ne\pi/2$ is interior.
Indeed with $x=\cos\theta$, a nonzero combination of
$T_1,\ldots,T_h$ vanishing to order $h$ would be proportional
to $(x-\cos\theta_0)^h$. The first combination has zero arcsine
mean. The latter has nonzero mean for even $h$, and for odd $h$
its mean is strictly decreasing with its centre and vanishes
only at zero.

For $l$ quanta take the symmetric product of (2) and restrict
output lists also to sum at most $J$. The leading matrix
$C_l=B_0^{[l]}$ is invertible. To see it, decompose $B_0$ into
lower and upper triangular factors using the nonzero leading
minors. On an input list of sum at most $J$ the upper factor
does not increase this sum. Thus the intermediate sum restriction
retains the product, and both restricted triangular factors have
nonzero diagonal. The finite map is
$\operatorname{diag}(\delta^{|\lambda|})(C_l+O_J(\delta^2))$.
The omitted output has norm $O_J(\delta^{J+1})$. Let $P_J^{(l)}$
select output lists of sum exactly $J$. Inverting the finite map
and multiplying by $\delta^J$ gives the leading constant
$$
 C_J(\theta_0)=\min_{l\le J}\|C_l^{-1}P_J^{(l)}\|^{-2}.
 \tag{3}
$$
The deleted squared contribution is of higher order even for
the smallest singular value. At $\theta_0=\pi/3$ the constants
for $J=1,2,3$ are $1/4,1/16,1/64$. For example at $J=3$ the
one-, two- and three-quantum constants are
$7/64,27/320,1/64$.

### Centre and wall

At the centre the even harmonics have only even Taylor rows
and the odd harmonics only odd rows. Assign row number $r=k-2$
to even $k$ and $r=k$ to odd $k$, using the rows in order
*within* each parity. Each resulting block has nonzero leading
minors: after factoring the nonzero signs and the extra $k$ in
the odd block, these are Vandermonde matrices in $k^2$.
In a fixed particle count and fixed number of odd harmonics,
the same triangular argument works. The power attached to a
list is $\sum_{k\ \mathrm{odd}}(k+1)+
\sum_{k\ \mathrm{even}}(k-1)$, counting multiplicities.
It differs from the sum of indices by a constant in that block.
Thus the omitted lists are still higher order. The largest power
is $2J$, attained only by $J$ copies of the first harmonic.
The leading one-quantum entry there has modulus $1/(2\sqrt2)$,
so the worst squared projection is asymptotic to
$\delta^{4J}/8^J$.

At a wall take $r=2(k-1)$ in (2). The leading minors are again
Vandermonde after row and column scaling. The power of a list
is $2|\lambda|-l$, uniquely largest for one particle of index
$J$. Thus $C_J^{\rm wall}=\|W^{-1} e_J\|^{-2}$ with
$$
 W_{jk}=\frac{\sqrt k(-k^2)^{j-1}}
 {\sqrt{2(2j-1)}\,2^{2j-2}(2j-2)!},
 \qquad 1\le j,k\le J.
$$
This gives $1/2,1/64,1/6144$ for the first three bands.
These three small-width regimes take the position fixed before
shrinking the support. A centre that moves toward a wall or a node
can give a crossover.

### Where should a short interval be placed?

Hold the total angular length $2\delta$ fixed, including for probes
that touch a wall. It suffices to vary the midpoint from $\delta$
to $\pi/2$ by reflection. For $J=2,3$ the asymptotically best
midpoints in units of $L$ are respectively
$$
          0.19035916\ldots,\qquad 0.26686597\ldots
$$
from the nearer end. The optimum moves when the upper grade changes.

To verify this claim first keep the midpoint fixed, with
$u=\cos^2\theta_0\in(0,1)$. For $J=2$ the two candidate constants
from (3), in particle order, are
$$
 \frac{(1-u)(2u+1)^2}{4(8u^2-7u+2)},\qquad u^2 .
$$
For $J=3$ they are
$$
 \frac{u(1-u)^2(2u+3)^2}{4(48u^4-48u^3+64u^2-26u+7)},
 \quad\frac{u(1-u)(2u+1)^2}{4(16u^2-15u+4)},\quad u^3 .
$$
These follow by inverting matrices of size at most three in (3).
At each grade the first and last entries agree at $u=u_J$, where
$$
 u_2=(1+\sqrt3)/4,\qquad
 32u_3^4-16u_3^3+18u_3^2-u_3-3=0,\quad .447<u_3<.448 .
$$
The second entry for $J=3$ is larger there by direct substitution,
or by bounding its numerator and denominator on this last interval.
Below the crossing the last entry bounds the minimum by a strictly
smaller number. Above it the first entry decreases. For $J=2$
the derivative sign is minus the sign of
$16u^3-36u^2+42u-13$, increasing and positive above $1/2$.
For $J=3$ it is minus the sign of
$32u^6-80u^5+272u^4-144u^3+70u^2+7u-7$ on $(0,1)$.
Expand at $2/5$. All coefficients are positive except that
of the fifth power, which is dominated on this interval above
$2/5$ by the fourth power. Hence $u_J^J$ is the unique optimal
coefficient on this half of the box and the position is
$\arccos(\sqrt{u_J})/\pi$.

It remains to exclude better midpoints approaching the exceptional
positions as the interval shrinks. For any location the $L^2$
norm of a supported profile is bounded by
$C\sqrt\delta\,\|a(f)\|$. Indeed in the even extension retain,
for each point, its interaction in the half-derivative form with
the complement at distance at most $8\delta$. The two arcs have
total length at most $4\delta$. Thus each tested cosine polynomial
has dual norm at most $C\delta$ times its supremum on the interval.
Near the centre the $J$-fold first harmonic gives the upper bound
$C\delta^{2J}(|\cos\theta_0|+\delta)^{2J}$. Near a wall select a
unit one-particle combination whose polynomial in $x=\cos\theta$
has a zero of order at least $J-1$ at $\cos\theta_0$. There are
only $J-1$ conditions, and all its coefficients are bounded for
fixed $J$. Its projection squared is at most
$C_J\delta^{2J}(\sin\theta_0+\delta)^{2J-2}$ by Taylor expansion.
Both bounds are little-oh of $\delta^{2J}$ on the corresponding
moving sequences. Away from the exceptional points the leading
calculation is uniform on compact sets by the same norm comparisons
and nonsingular pivots. This proves the claimed optimum.

![An interval of length one tenth of the box. Dashed curves give the least squared projection at each oscillator count. Thick segments give the minimum over the whole band. Reflection supplies the other half.](local-density.png)

The [position plot](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/local_density_plot.py)
uses the finite-width formula on a grid, independently of the
small-width optimization. On 151 midpoints in this half-box
the sampled maxima occur at $0.191L$ and $0.266L$. The sampled
values do not certify the exact optima at this nonzero width.

## Independent enclosures from the two reflected arcs

We checked the first three grades by solving the boundary problem in
a different coordinate. This also bounds the error from the infinitely
many frequencies outside the measured band. Let $D$ have circle
symbol $|k|$, with even extension of functions from $(0,\pi)$.
Let $u_n$ vanish outside the two reflected arcs and solve
$Du_n=\cos(n\theta)$ there in the weak sense. Parseval and the
Riesz representation of the $n$th coefficient give
$$
 G_{mn}=\frac{2\sqrt{mn}}\pi\int_I u_n(\theta)\cos(m\theta)\,d\theta .
$$
The inverse on supported functions has $L^2$ norm at most
$(1-|I|/\pi)^{-1}$. Indeed $D\ge1$ off the constant mode, and
the squared projection onto that mode is at most $|I|/\pi$ times
the squared norm. This estimate converts a residual on the arcs
into an error bound on $G$.

Put $t=\tan(\theta/2)$. Conformal invariance of the harmonic
extension energy gives $D=(1+t^2)|\partial_t|/2$ on the boundary.
Write the positive arc as $t=c+hx$, $-1<x<1$, and reflect it.
At a wall use the single joined arc $(-h,h)$ and $c=0$.
Take trial functions
$$
 u_n^{\rm tr}(t)=h\sum_{j=1}^N\frac{d_{jn}}{j}\sin(j\arccos x)
$$
on the arc, with even reflection and zero elsewhere. At the wall
use odd $j$ only. Their square-root edge behaviour is admissible
in the supported form domain. For instance the zero extension has
finite half-derivative energy, and shrinking the support slightly
before mollifying approximates it in that norm.

The line derivative of the $j$th basis function, including $h/j$,
is $U_{j-1}(x)$ on its own arc. The reflected arc adds
$$
 \frac{(-1)^j}{\sqrt{y^2-1}(y+\sqrt{y^2-1})^j},
 \qquad y=2c/h+x ,
$$
omitted in the joined case. To obtain these expressions apply the
Hilbert transform to the ordinary derivative and use
$\pi^{-1}\int_0^\pi \cos(jv)/(z-\cos v)\,dv=
(z-\sqrt{z^2-1})^j/\sqrt{z^2-1}$ with the root asymptotic to $z$.
The interior value uses the real principal value.

Collocate at the $N$ roots of $T_N(x)$ with right side
$g_n=2\cos(2n\arctan t)/(1+t^2)$. The polynomial part is exactly
the interpolant of $g_n$ minus the reflected contribution. A function
bounded by $A$ on and inside the Bernstein ellipse of parameter
$\rho>1$ has interpolation error at most $4A\rho^{1-N}/(\rho-1)$,
by summing the Chebyshev coefficient tail and its aliases. For
$\rho=1+1/h$, let $a_\rho,b_\rho$ be the semimajor and semiminor
axes. We use
$$
 A_g=\frac{2(1+c+h a_\rho)^{n-1}}{(1-h b_\rho)^{n+1}},\qquad
 A_{\rm ref}=\sum_{j=1}^N
 \frac{|d_{jn}|}{s^j\sqrt{s^2-1}},\quad s=2c/h-a_\rho .
$$
The first follows by expressing $g_n$ through $1\pm it$.
For the second use $\Re y\ge s>1$ and the root with positive
real part. The program checks the margins and omits the second
term at a wall. Multiply the interpolation error for
$A_g+A_{\rm ref}$ by $(1+(c+h)^2)/2$ for the uniform residual in
the original coordinate.

To integrate the trial function, write $g_{m,j}$ for the coefficient
of $U_{j-1}$ in $g_m$. Orthogonality gives the trial entry
$h^2\sqrt{mn}\sum_j g_{m,j}d_{jn}/j$, halved at the wall.
The same interpolation bound with $A_g$ alone bounds each coefficient
error, by Cauchy–Schwarz in the normalized second-kind weight.
The [interval program](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/local_density_bounds.py)
uses Arb for the linear solve and all bounds. It bisects each
least eigenvalue using signs of leading principal minors.

At $\delta=1/4$ the following are outward intervals for $\beta_J$,
with the column labels indicating the upper grade.
$$
 \begin{array}{c|ccc}
 I&1&2&3\\\hline
 (0,\delta)&[.03084596,.03084597]&[3.84375,3.84376]10^{-6}&[1.57244,1.57245]10^{-10}\\
 \pi/2\pm\delta&[4.83233,4.83234]10^{-4}&[2.33514,2.33515]10^{-7}&[1.12842,1.12843]10^{-10}\\
 \pi/3\pm\delta&[.01595349,.01595350]&[2.54513,2.54514]10^{-4}&[4.06038,4.06039]10^{-6}
 \end{array}
$$
For each $\delta=2^{-j}$ with $j=1,2,3,4,7,10,16$ the minimizing
particle number is one at the wall and $J$ at both interior locations,
for $J=1,2,3$. These are finite checks. The two interior intervals
are twice as long as the wall interval at a common $\delta$.
The interpolation orders are 96 for $j=1,2$ and 56 otherwise.
Use Python with `python-flint` and run `python3 local_density_bounds.py`
in this directory. The option `--gram` prints all one-particle matrices.
With `mpmath` installed the additional option `--compare` evaluates
the elliptic formula independently to high precision. All 189 matrix
entries and 126 particle-sector minima in this scan agree with the
interval calculation. That comparison is numerical. The enclosures
themselves use only the residual method.

## Adding the current at the same time

The [one-slice commutator](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/single-slice-density.md)
shows that $i[H,R(f)]/\omega$ is a limit of nearest-neighbour
currents with support enlarged by at most one bond. At zero mass
its one-particle vector is $i(k a_k(f))_{k>0}$.
Use the bounded exponentials of real linear combinations of that
field and the original smeared densities. Their vacuum span is the
Fock space over the closed complex span of these two kinds of
vectors by the coherent-state argument above.

If $v\in\ell^2$ is orthogonal to that one-particle span, both the
distribution
$$
     u(\theta)=\sum_{k>0}\sqrt k\,\overline v_k\cos(k\theta)
$$
and $|\partial|u$ vanish in the open interval $I$. Differentiate
the first there and combine the two zero distributions to find
$\sum k^{3/2}\overline v_k e^{ik\theta}=0$ on $I$.
This one-sided Fourier series is the boundary value of a
holomorphic function. For a direct uniqueness argument integrate
four times in the angle, dividing the coefficients by $(ik)^4$.
The resulting series is absolutely convergent and continuous up
to the circle. On an interior arc its boundary value is a cubic
polynomial in the angle. Subtract the corresponding local polynomial
in $\log z$ and reflect across the zero arc. Analytic uniqueness
forces the fourth angular derivative to vanish throughout the
disk. Therefore $v=0$. This is a version of the
[anti-locality argument for free fields](https://doi.org/10.2969/jmsj/02540556).

It follows that the one-time span with currents has squared
projection **one** on the charge tower for every nonempty $I$.
This conclusion concerns a closed span. It does not assert that a
single unitary prepares a desired state with high probability.
The current enlarges a real equal-time density algebra to one
whose complex one-particle span is dense.

## What survives on the original mesh

Fix a width and a finite band with a strictly separated colour
threshold. Approximate the projections of a basis of the band onto
the continuum source space by finite linear combinations of the
allowed unitaries. For any tolerance this gives a finite source
list whose worst projection comes within that tolerance of the
continuum optimum. One may discard dependent combinations to
make the source Gram matrix invertible. Under refinement the
[bounded phase convergence](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/single-slice-density.md#4-a-unitary-one-time-probe)
and convergence of the band projections then give the same lower
bound up to arbitrarily small extra error. At fixed width and
tolerance this also persists at sufficiently small positive mass
by form continuity and strong convergence of the phases. At an
upper energy cut choose a strict margin before varying the mass.

This supplies a construction of finite lists by approximation,
and a quantitative upper limit for the continuum density-only
algebra. Passing from this upper limit to all possible singular
sequences of lattice functions would require more than strong
convergence of each fixed field. Neither the finite-list size nor
its coefficient norm has been bounded uniformly in shrinking width.
