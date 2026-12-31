---
title: "Continuum limits of compact pion spins with a shrinking physical interaction range"
subtitle: "A positive bond kernel, the four-component scalar field and a massive interacting example in two dimensions"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

We give a family of actions with one $SU(2)$ pion coordinate
per site, Haar measure and positive pair couplings. The
range of the bonds in lattice units grows while their physical
range goes to zero. At finite stiffness one choice gives a
free massive triplet together with a longitudinal scalar in
every spacetime dimension $D\ge2$. In $D>2$ we determine
a finite mass shift, including when the bare quadratic
coefficient is zero. At fixed measured mass and stiffness
all matched solutions are Gaussian in the range of bond
lengths specified below. In two dimensions another
choice gives the Wick-ordered four-component quartic measure.
We prove the continuum identification for the original pion
coordinates. For small positive coupling at fixed source
we give a convergent expansion on the plane, with exponential
clustering and a strictly negative connected four-pion
correlation on separated supports.

There are no quarks or gauge variables in either construction.
The limiting fields need not satisfy the bare pointwise
constraint. In particular the free construction contains a
scalar of the same mass as the pions. These trajectories change
the microscopic bond kernel. They leave open the fate of
the nearest-neighbour chiral action in four dimensions.

## 1. What is being constructed?

A bare chiral field has three continuous coordinates. It can
be written as
$$
       U_x=\sigma_x\,1+i\boldsymbol\tau\cdot\boldsymbol p_x,
       \qquad n_x=(\sigma_x,\boldsymbol p_x)\in S^3 .
$$
Here $\boldsymbol\tau$ are the Pauli matrices. Each pion
is a transverse coordinate. The dot product
$n_x\cdot n_y=\operatorname{Re}\operatorname{tr}
(U_x^\dagger U_y)/2$ is the usual two-flavour chiral bond.
We ask which continuum theories can actually be obtained from
these variables without any input pion moments inherited from
a microscopic colour theory.

Our change to the standard nearest-neighbour action is
specific. We allow a summable family of longer bonds with
range tending to zero in physical units. We keep the spin
length exactly one on every site, and include only a linear
longitudinal source in addition to the bonds. The continuum
observables are multiplicatively normalized smeared pions.
A Gaussian integral used to evaluate a partition function
will also identify the surviving collective scalar.

There is a substantial literature on weak, extended interactions
of Kac type. [Mourrat and Weber](https://arxiv.org/abs/1410.1179)
derive a dynamical scalar limit for Ising spins, and
[Iberti](https://arxiv.org/abs/1708.00948) treats multivariate
models and higher powers. Our calculation concerns equilibrium
Schwinger functions. The inverse of our chosen interaction
matrix is local. This allows a direct calculation of the
coupling and counterterm, including the normalization of the
**original spins**. For background on Gaussian integration in
vector spin models see also [Bauerschmidt and Bodineau](https://arxiv.org/abs/1712.03676).
The weak-coupling argument on the plane uses the ideas of the
constructive [Glimm–Jaffe–Spencer expansion](https://annals.math.princeton.edu/1974/100-3/p04).
We include the estimates used for the four-component measure
with source.

The directly matched result is Corollary 2.1, with the
larger range in Appendix A. Appendix B computes the first
cutoff corrections in four dimensions. Appendix C treats
other spheres, including the five transverse coordinates
of the two-colour doublet pattern.

### A summary of the trajectories

Length is measured in fixed reference units. Let $a$ be the
lattice spacing and $b$ the range parameter, with typical
bond length of order $a\sqrt b$. Let $m>0$. We first
take $a\to0$ on a periodic box of fixed side $\ell$, then
$\ell\to\infty$.

| Choice | Pion limit | Vacuum information |
|---|---|---|
| $b=a^{-3/2}$, $D\ge2$, positive mass parameter $m^2$ | Three free scalar fields. The full spin law also has an independent scalar. | Gap $m$ and finite longitudinal mean $H/m^2$ for physical source $H$. |
| $b=B/a$, $D>2$, no bare quadratic mass | Three free pions and a scalar, with a mass from the spin constraint. | The entire regulated gap tends to $\sqrt{c_D}/B$. In four dimensions this is $0.39361579\ldots/B$. |
| $b=1/(a\sqrt{24\lambda})$, $D=2$, with the mass adjustment (12) | The three transverse fields of the four-component $\lambda:\!\lVert\phi\rVert^4\!:$ measure. | At small $\lambda>0$ and fixed $H$, an infinite-volume vacuum with a positive gap and a nonzero connected four-pion function. |

The examples give different answers with the same target
space. A positive gap by itself does not select the
short-distance theory. We use “interaction” for a
non-Gaussian field correlation. A construction of scattering
asymptotics is a further question.

## 2. A positive bond kernel and an exact transformation

Take $L=\ell/a$ even. Use the positive lattice Laplacian
$\mathcal L$ with eigenvalues
$4\sum_i\sin^2(k_i/2)$ and define
$$
    K_a=\mathcal L+a^2 m_a^2,\qquad
    J_a=(1+b K_a)^{-1},\qquad s_x=2n_x .
 \tag{1}
$$
The parameter $m_a^2$ denotes a real coefficient and may be
negative. Require $q=1+b a^2m_a^2>0$. This holds on both
trajectories for all small $a$, with $q\to1$.
For a constant source let
$j_x=a^{(D+2)/2}H e_0$, where $e_0$ is longitudinal.
The spin law, up to a constant independent of all spins, is
$$
          \exp\left\{\tfrac12
        (s+\sqrt b\, j,J_a(s+\sqrt b\, j))\right\}
                                  \prod_x d\Omega_3(n_x) .
 \tag{2}
$$
Parentheses are the unweighted lattice sum of Euclidean
dot products. At $H\ge0$ the field on $\sigma$ is
$2\sqrt b\,a^{(D+2)/2} H/q$. Off the diagonal the bond
coefficient for an unordered pair of $n$'s is $4J_a(x,y)$.
The diagonal contributes a constant. The kernel is
ferromagnetic since
$$
             J_a=\int_0^\infty e^{-qt}
                                      e^{-bt\mathcal L}\,dt .
$$
The second factor is the continuous-time random walk kernel.
The probability kernel $qJ_a$ on the covering lattice has
mean squared physical displacement $2D a^2 b/q$. Periodizing
can only decrease the mean squared shortest distance. For a
single coordinate the exponential moment at argument
$c/\sqrt b$ in lattice units is
$q/[q-2b(\cosh(c/\sqrt b)-1)]$ for small $c$, uniformly
bounded on both trajectories. This quantifies the shrinking
range. It also distinguishes (2) from a fixed finite set
of bonds in lattice units.

### The two marginal measures

Introduce a real four-vector $\phi_x$ for the following
Gaussian integration only. The joint weight is
$$
  \exp\left\{-\tfrac12(\phi,(K_a+b^{-1})\phi)
                    +(\phi,j+b^{-1/2}s)\right\}
                 \prod_x d^4\phi_x\,d\Omega_3(n_x) .
 \tag{3}
$$
Completing the square gives exactly (2).
Conversely integrating a spin using normalized Haar measure
gives
$$
    W(2r)=\int e^{2r n^0}\,d\Omega_3(n)
             =\frac{I_1(2r)}r
             =\sum_{k\ge0}\frac{r^{2k}}{k!(k+1)!},
 \qquad W(0)=1 .
$$
Consequently the other marginal has density
$$
       \exp\left\{-\tfrac12(\phi,K_a\phi)
           -\sum_x v(\phi_x/\sqrt b)+(\phi,j)\right\},
       \quad v(z)=\tfrac12|z|^2-\log W(2|z|) .
 \tag{4}
$$
It is integrable even for negative $m_a^2$ in the stated
range, by (3). Reflection positivity across a plane between
time slices follows from the positive nearest-neighbour
cross kernel $\exp(\phi_x\cdot\phi_y)$ in (3), by its
power series. The remaining factors on the two halves
are reflections of one another. Restricting to either set
of fields preserves reflection positivity.

We will use
$$
 \begin{split}
 v(z)&=|z|^4/24-|z|^6/144+O(|z|^8),\\
 c\min(|z|^4,|z|^2)&\le v(z),\qquad
 |v(z)-|z|^4/24|\le C |z|^6 ,\\
           0&\le \nabla^2 v(z)\le C |z|^2\,1 .
 \end{split}
 \tag{5}
$$
Indeed $W(2r)<e^{r^2/2}$ for $r>0$ by termwise comparison
and $\log W(2r)\le2r$. These facts and the expansion give
the scalar bounds. For the Hessian observe that
$\nabla^2\log W(2|z|)$ is the covariance of $s$ tilted by
$z\cdot s$. Its transverse eigenvalue at $|z|=r$ is
$r^{-1}\partial_r\log W(2r)$. This decreases from one.
To see the decrease put $u=r^2$ in the series and write
$G(u)=W(2\sqrt u)$. The ratio $G'(u)/G(u)$ is the
weighted average of $1/(k+2)$ with weights proportional to
$u^k/[k!(k+1)!]$. Increasing $u$ shifts the index upward.
The longitudinal eigenvalue, the derivative of
$2rG'/G$, is at most the transverse one. Both eigenvalues
are nonnegative. This proves convexity and the remaining
bound by expansion at the origin.

### Which fields are recovered?

For a smooth test $f$ put $f_{a,x}=a^{(D+2)/2} f(ax)$,
componentwise. The pion observables belong to the family
$$
                X_a(f)=\sqrt b\,(s,f_a).
 \tag{6}
$$
Given $s$, the field $\phi$ in (3) has covariance $bJ_a$
and mean $\sqrt b J_a s + bJ_a j$. In particular
$$
      (\phi,J_a^{-1} f_a)=X_a(f)+b(j,f_a)+N_f,
 \quad
      \mathbb E(N_f N_g)= b(f_a,J_a^{-1}g_a)
 \tag{7}
$$
with jointly Gaussian noise independent of $s$.
The shift and the noise variance are $O_f(a^2 b)$ on
our trajectories. Also $J_a^{-1}f_a-f_a$ is a rescaled
test tending to zero since it equals $bK_a f_a$ and
$a^2 b(1+|m_a^2|)\to0$. For fixed smooth $f$, the
corresponding unscaled test and every fixed difference
derivative tend uniformly to zero. The moment bounds below
therefore transfer the limits of $(\phi,f_a)$ to the
unsmoothed spin variable (6). The auxiliary vector in (3)
need not be added to the list of microscopic observables.


## 3. Finite stiffness and a Gaussian continuum theory

**Theorem 1.** Suppose $D\ge2$, $m_a^2=m^2>0$ and
$$
     a^2 b\longrightarrow0,\qquad
       \frac{1+|\log a|}{a^2 b^2}\longrightarrow0 .
 \tag{8}
$$
The joint smeared spin moments on every fixed physical torus
converge to those of four independent Gaussian fields of
covariance $(-\Delta+m^2)^{-1}$. Only the longitudinal field
has a mean, equal to $H/m^2$. The subsequent infinite-volume
theory is the relativistic free field with gap $m$.

*Proof.* Write $C_a=K_a^{-1}$ and allow a general tilt $u$
in (4) in place of $j$. For any fixed finite list of smooth
tests and bounded coefficients in such a tilt,
$(u,C_a u)$ is bounded uniformly in $a$, by
$C_a\le (am)^{-2}$. Let $B_u$ be the covariance of $\phi$.
Convexity in (5) and the
[Brascamp–Lieb variance bound](https://arxiv.org/abs/1106.0709)
give the upper inequality in
$$
 \left(K_a+\mathbb E_u\nabla^2 V\right)^{-1}
                  \le B_u\le C_a,\qquad
             V=\sum_x v(\phi_x/\sqrt b) .
 \tag{9}
$$
Here and below the internal identity on four components is
implicit. For the lower bound let $Q$ be the full negative
log density. Integration by parts gives
$\mathbb E(\phi-\mathbb E\phi)(\nabla Q)^T=1$ and
$\mathbb E\nabla Q(\nabla Q)^T=\mathbb E\nabla^2 Q$.
Take the Schur complement of their joint second moment.

At zero tilt the mean vanishes. Integrating its derivative
along $tu$, $0\le t\le1$, and using $B_{tu}\le C_a$ gives
$$
      |\mathbb E_u\phi_x^i|
          \le C_a(x,x)^{1/2}(u,C_a u)^{1/2}.
$$
The diagonal $C_a(x,x)$ is bounded in $D>2$ and grows at
most logarithmically in $D=2$, by summing
$(4\sum_i\sin^2(k_i/2)+a^2m^2)^{-1}$ with weight $L^{-D}$.
Thus (5) gives
$$
       \mathbb E_u\nabla^2 V\le
           C(1+|\log a|)b^{-2}\,1=o(a^2)\,1 .
$$
Since $K_a\ge a^2m^2$, the two bounds in (9) coincide
to relative error $o(1)$ as quadratic forms. Integrating
twice along each source line gives the Gaussian log moment
generating function to $o(1)$. The upper bound supplies
uniform exponential moments, so all joint moments converge.
Fourier convergence gives the claimed free covariance.
Formula (7) proves the same limit for (6). The subsequent
volume limit follows from the massive free kernel. $\square$

The result uses no assumption of uniform spacing dependence
of excited-state residues. The mass of the limiting theory
can be read directly from the limiting propagator.
The two-point stiffness is finite. Indeed write
$\chi_T=V_{\rm sites}^{-1}\langle(\sum p^1_x)^2\rangle$,
$Z_T=\chi_T(a m_2)^2$,
$F_2^2=a^{2-D}\langle\sigma\rangle^2/Z_T$.
The ratio of the zero mode to the lowest nonzero transverse
mode gives $m_2\to m$ using the lattice momentum.
The two limiting smeared readings imply
$$
    4 a^2 b\chi_T\to m^{-2},\qquad
    2\sqrt b\,a^{-(D-2)/2}\langle\sigma\rangle\to H/m^2,
       \qquad F_2^2\to H^2/m^4 .
 \tag{10}
$$
Here $V_{\rm sites}=L^D$. In particular $b=a^{-3/2}$
works in four dimensions. A linear field with fixed
physical source survives while the microscopic alignment
field tends to zero.

Taking only the pion coordinates gives a massive, ultraviolet
complete free triplet. Its Euclidean histories do not span
the surviving scalar excitation, since the four Gaussian
components are independent. If the requirement is a complete
description of the entire spin Hilbert space by those three
fields, that stronger requirement fails on this trajectory.
In $D>2$ one may subsequently take $m\downarrow0$ on all
space with $H/m^2$ fixed. The pion distribution becomes
massless and the gap vanishes.

## 4. A mass from the spin constraint, including in four dimensions

At the borderline $b$ of order $1/a$, dropping the onsite
factor would give an incorrect mass. There is a direct
calculation which also controls the gap before the cutoff
is removed. Define
$$
          c_D=\int_{[-\pi,\pi]^D}
          \frac{d^Dk}{(2\pi)^D}\,
          \frac1{4\sum_i\sin^2(k_i/2)},\qquad D>2 .
 \tag{M1}
$$

**Theorem 2.** Suppose $D\ge3$, $b\to\infty$,
$a^2 b\to0$, $m_a^2\to m_0^2\in\mathbb R$ and
$$
          (ab)^{-2}\to\kappa\in[0,\infty),\qquad
          m_*^2=m_0^2+\kappa c_D>0 .
 \tag{M2}
$$
The conclusion of Theorem 1 holds with mass $m_*$, including
the finite stiffness (10). On a cylinder with fixed physical
spatial periods and infinite time the **full regulated
vacuum gap** converges to $m_*$. The same gap limit holds
if the spatial periods also grow. The vacuum is the one
obtained with ordinary periodic spin correlations.

In particular put $m_a^2=0$, $b=B/a$ for fixed $B>0$.
Then $J_a$ has row sum one at every cutoff, and
$$
               \Delta\longrightarrow\frac{\sqrt{c_D}}B .
 \tag{M3}
$$
At $H=0$ there is no explicit chiral breaking either.
In four dimensions $\sqrt{c_4}=0.3936\ldots$ in these
units. The physical scale $B$ has been supplied by the
trajectory. The mass shift comes from the spin constraint
at this scale. This is a Gaussian continuum theory with
a computable gap. It is not a scale-free derivation of the
mass of a non-Abelian gauge theory.

### The local fluctuation estimate

Denote $v_b(y)=v(y/\sqrt b)$,
$D_x=\nabla^2 v_b(\phi_x)$, a four by four matrix. In
addition to (5) we have
$$
 \begin{split}
   0\le D_x&\le b^{-1}\,1,\qquad
   b^2D_x\ge c\min(|\phi_x|^2,b)\,1,\\
   b^2D_x&=\frac{|\phi_x|^2\,1+2\phi_x\phi_x^T}{6}
                             +O(|\phi_x|^4/b).
 \end{split}
 \tag{M4}
$$
The transverse covariance ratio in the proof of (5)
decreases strictly for positive arguments and tends to
zero, the latter by boundedness of the spin mean.
Thus the smallest Hessian eigenvalue of $v$ is strictly
positive away from zero and bounded away from zero at
infinity. The expansion at the origin and the global
Hessian bound prove (M4).

On a finite torus with arbitrary linear tilt $u$ let $Q$
denote the negative log density in (4), with $j$ replaced
by $u$. Put
$$
          \mathcal A=-\Delta_\phi+\nabla Q\cdot\nabla_\phi
$$
on the probability space of the auxiliary field. Its
Dirichlet form is $\langle|\nabla_\phi f|^2\rangle$.
For every $\varepsilon>0$, all sufficiently small $a$
and boxes large enough in **lattice units**, we claim
$$
       \boxed{\quad \mathcal A\,1_4+D_x
                \ \ge\ (c_D-\varepsilon)b^{-2}\,1_4 .\quad}
 \tag{M5}
$$
The single matrix $D_x$ can vanish at the origin. Its
average on a fixed neighbourhood gives the sharp constant.
The assertion is uniform in $x$, the linear tilt and all
exterior data.

To prove this fix a finite cube $Q_R$ about $x$. Condition
on its exterior. In this cube the Hessian of the conditional
negative log density is between
$$
    K_R=\mathcal L_R^{\rm Dir}+a^2 m_a^2
                     \quad\text{and}\quad K_R+b^{-1}\,1 .
$$
Here the Dirichlet Laplacian retains all bonds to the
exterior on the diagonal. At fixed $R$ this gives a uniform
strictly positive lower bound $\rho_R$ for small $a$.
All dependence on the exterior and on the tilt is linear.
Centre at the unique conditional minimizer. Taylor's integral
formula then bounds the new potential, after subtraction
of its minimum, between the two corresponding quadratic
forms divided by two. The centred law converges in all
moments to the centred Gaussian of covariance
$(\mathcal L_R^{\rm Dir})^{-1}$, uniformly in the
minimizer. This follows by squeezing the unnormalized
densities and using an integrable Gaussian bound.

Write $c_R=(\mathcal L_R^{\rm Dir})^{-1}(x,x)$.
We obtain
$$
             b^2\mathbb E_R D_x\ \ge\ (c_R-o_R(1))\,1_4
 \tag{M6}
$$
where $o_R(1)$ tends to zero at fixed $R$. For a sequence
of exterior data with bounded minimizer coordinate at $x$,
take a convergent subsequence of that coordinate with limit
$y$. By (M4) the limiting expectation is
$$
           c_R\,1_4+(|y|^2\,1_4+2yy^T)/6 .
$$
The factor $c_R$ uses four transverse and longitudinal
coordinates in total, so that $(4+2)/6=1$.
If instead the minimizing coordinate diverges in norm,
the first line of (M4) and tightness of the centred
coordinate force the smallest eigenvalue of the scaled
expectation to diverge. These two alternatives prove
uniformity in (M6).

Let $f$ be a four-vector of functions of the configuration,
and $\bar f=\mathbb E_R f$. The conditional Poincaré
inequality with constant $1/\rho_R$ bounds
$\mathbb E_R|f-\bar f|^2$ by the conditional gradient
energy divided by $\rho_R$. For $0<\delta<1$,
$$
  \mathbb E_R(f^TD_x f)
      \ge(1-\delta)\bar f^T(\mathbb E_R D_x)\bar f
             -(\delta b)^{-1}\mathbb E_R|f-\bar f|^2 .
$$
Take $\delta=b^{-1/2}$. The gradient energy absorbs the
loss and also controls the difference between $|\bar f|^2$
and $\mathbb E_R|f|^2$ at the required order $b^{-2}$.
Average over the exterior to get (M5) with $c_R-o_R(1)$.
Finally $c_R\uparrow c_D$ by the integral of the killed
random walk kernels and monotone convergence, since
$D>2$. First choose $R$, then $a$. This proves (M5).

### From the fluctuation estimate to a spatial covariance bound

Use the following finite-dimensional form of the
[Helffer–Sjöstrand covariance identity](https://arxiv.org/abs/1703.10011),
$$
      \operatorname{Cov}(F,G)
          =\langle \nabla F,\mathcal B^{-1}\nabla G\rangle,
       \qquad \mathcal B=\mathcal A\,1+\nabla^2 Q .
 \tag{M7}
$$
The identity here follows by solving
$\mathcal A w=G-\langle G\rangle$, commuting the gradient
through $\mathcal A$ and integrating by parts.
For each finite box the scalar operator on constants'
orthogonal complement is invertible. Indeed after
conjugation by the square root density it has potential
$|\nabla Q|^2/4-\Delta Q/2$ growing quadratically at
infinity. The leading quadratic form in (3) is positive
and the added log spin integral has bounded gradient
and Hessian at fixed cutoff. Thus the resolvent is compact,
and only constants have zero form. Smooth cutoff
approximation, or the differentiated equation first on
smooth functions, gives (M7) for the smooth observables
with finite gradient norm used here. The positivity of
$\mathcal B$ follows independently from (M5).

Specifically set
$$
     \mu_\varepsilon^2=a^2 m_a^2+(c_D-\varepsilon)b^{-2},
     \qquad C_\varepsilon=(\mathcal L+\mu_\varepsilon^2)^{-1}.
$$
Choose $\varepsilon$ sufficiently small for
$\mu_\varepsilon^2>0$. By (M5),
$\mathcal B\ge(\mathcal L+\mu_\varepsilon^2)\otimes1$.
An entrywise estimate is available as well. Regard the
operator as a matrix on lattice sites with Hilbert-space
blocks. Each diagonal block is at least
$2D+\mu_\varepsilon^2$, and the negative off-diagonal part
is nearest-neighbour adjacency times the identity. Expand
the inverse in adjacency walks, using a factor of the
inverse diagonal block at every visited site. The norm
sum converges because $2D/(2D+\mu_\varepsilon^2)<1$.
Every block norm is bounded by the corresponding positive
entry of $C_\varepsilon$. Thus
$$
  |\operatorname{Cov}(F,G)|
      \le\sum_{x,y}\|\nabla_x F\|_2\,C_\varepsilon(x,y)
                                          \,\|\nabla_y G\|_2 .
 \tag{M8}
$$
For the covariance $B_u$ of the whole field we have also
$B_u\le C_\varepsilon\otimes1$ in quadratic form.
Both estimates hold at arbitrary linear source, because
(M5) was uniform.


### The matching lower covariance bound

Take all physical periods bounded away from zero and
$\|u\|_\infty\le C a^{(D+2)/2}$, allowing the uniform
source plus any fixed physical test sources. Interpolating
from zero, (M8) and the row sum of $C_\varepsilon$ imply
$$
          \sup_x|\langle\phi_x\rangle_u|
                 \le C'\frac{a^{(D+2)/2}}{\mu_\varepsilon^2}
                   =O(a^{(D-2)/2}) .
$$
Also $C_\varepsilon(x,x)\to c_D$ uniformly in those periods.
For a direct proof use the heat representation. The free
torus kernel at zero is bounded by
$C_D\prod_i[(1+t)^{-1/2}+L_i^{-1}]$ at lattice heat time
$t$, by the one-dimensional Fourier sums. At fixed $t$
it converges to the infinite-lattice kernel. Multiplication
by $e^{-\mu_\varepsilon^2 t}$ bounds the tail by a constant
times an integrable power $(1+t)^{-D/2}$ plus a term with
total integral $O(a^{D-2})$, since $L_i^{-1}=O(a)$.
This also covers infinite periods.

The covariance bound at all linear tilts yields sub-Gaussian
centred single-site projections by two integrations. In
particular the fourth moments are uniformly bounded. Apply
(M4) to the unconditional expectation at the chosen tilt.
The second moment matrix is bounded above by
$(c_D+o(1))1_4$ at each site. Thus
$$
              \mathbb E_u D_x\le b^{-2}(c_D+o(1))\,1_4.
$$
The lower inequality in (9) uses only integration by parts
and applies even for negative $m_a^2$ here. Together with
(M7) it gives, for fixed small $\varepsilon$ and all
sufficiently small $a$,
$$
  (\mathcal L+a^2m_a^2+(c_D+\varepsilon)b^{-2})^{-1}
     \ \le B_u\le\
  (\mathcal L+a^2m_a^2+(c_D-\varepsilon)b^{-2})^{-1}.
 \tag{M9}
$$
Integrate this bound along the linear tilts, send $a\to0$
and then $\varepsilon\to0$. On a fixed torus this gives
the massive Gaussian limit as in Section 3.

For compact tests when some periods grow, first integrate
the Hessian of the log generating function for those tests
at the prescribed background source. The error in the
quadratic form is bounded by the difference of the two
free resolvents in (M9). For the mean at a uniform source
use translation invariance. The zero-momentum covariance
per site obeys the corresponding two inverse-mass bounds,
and integrating from zero gives the stated constant mean.
This avoids any extensive error in the background source.
Free covariance convergence on varying boxes follows
also by the heat representation with $t$ scaled by $a^{-2}$.
For fixed positive physical heat time the rescaled walk
converges to the ordinary heat kernel, by Fourier convergence
or the product walk limit. On smooth compact tests the
physical heat integrand is bounded by the product of their
discrete $L^2$ norms times a fixed decreasing exponential.
This proves the required convergence, also if one takes
periodic limits at fixed small cutoff first. Finally (7)
again recovers the spin moments.

### The gap on the approximating cylinders

For bounded observables of spins on disjoint finite slabs,
condition on $\phi$. The spins are independent given
$\phi$ in (3). Their observables can therefore be replaced
in the covariance by their conditional means. The gradient
at a site of such a mean is the conditional covariance
with $s_x/\sqrt b$, and vanishes outside that observable's
support. Apply (M8) and take infinite time. For fixed
spatial size the time limit also follows from the
nearest-neighbour transfer in (3) after integrating out
the spins. This transfer is a strictly positive compact
kernel with positive operator spectrum, by the Gaussian
temporal bond and quadratic confinement at large field.
In infinite space one may take local subsequential limits.
The bounds apply to every such limit.

The spatial sum of $C_\varepsilon$ at temporal distance
$n$ in lattice units is
$$
         \frac{e^{-E_\varepsilon |n|}}{2\sinh E_\varepsilon},
          \qquad
           E_\varepsilon=2\operatorname{arsinh}(\mu_\varepsilon/2).
$$
Hence every fixed spin-history covariance decays at least
this fast in lattice time. Reflection positivity and density
of the positive-time histories give the lower gap bound
$E_\varepsilon/a$ on the whole spin vacuum complement.
For example one may embed these histories into the
auxiliary transfer by conditioning, or apply the spectral
theorem to their reflected correlations. All constants
multiplying the exponential may depend on the observable
and the cutoff here.

For the converse use a fixed smooth pion test in positive
time with nonzero spatial integral and positive time
profile. Its reflected norms and its correlations at each
fixed physical separation converge to those of the
mass-$m_*$ free field. Along a subsequence of regulated
gaps at least $m_*+\delta$ the transfer inequality would
bound the limiting correlation by its reflected norm
squared times $\exp[-(m_*+\delta)t]$ for every $t>0$.
This contradicts the free spectral infimum $m_*$ of the
test, also in infinite space where the infimum need not
be an atom. Taking $\varepsilon\downarrow0$ in the lower
bound proves Theorem 2. $\square$

The estimate concerns a mass in Euclidean **physical**
time. The operator $\mathcal A$ differentiates in field
space. It was used for a covariance comparison, not
identified with the physical Hamiltonian.

### A faster growth of the cutoff relative to the bond range

Suppose instead $D>2$, $b\to\infty$, $a b\to0$ and $m_a^2$
stays bounded. The proof of (M5) still applies. Now
$\mu_\varepsilon^2$ is at least $c b^{-2}$ for some $c>0$.
The variance of each smooth physical smear of the auxiliary
field is $O(a^2 b^2)$ and the mean tends to zero, by (M8)
and the row sum. Higher moments converge to zero by the
all-tilt bound. The same holds for the normalization (6)
by (7), and the regulated physical gap grows at least as
a constant times $1/(ab)$. To retain finite physical
propagation in this regime one must change some assumption,
for instance by a larger negative quadratic adjustment.
The two-dimensional construction below makes just such
an adjustment in its own dimension.


### Matching forces the mass adjustment

There is a converse which eliminates the choice of a
particular tuning branch from the result. Take $D\ge3$,
$a^2 b\to0$, $(ab)^{-2}\to\kappa<\infty$.
Let the physical side $\ell=aL$ tend to a positive
constant or to infinity. At fixed $a,b,L$ allow any
$q=1+b a^2m_a^2>0$ and constant nonnegative source.
Write $X_x=\sqrt b\,s_x$, $M_X=\langle X_x^0\rangle$,
$G_X$ for a transverse covariance, and $\chi_X$ for its
lattice sum. The linear source on $X^0$ in (2) is
$t=a^{(D+2)/2}H/q$. Fix $m>0$ and $F\ge0$. Impose
$$
     \frac{\widehat G_X(k_1)}{\chi_X}
       =\frac{a^2m^2}{a^2m^2+\ell_1},\qquad
      M_X^2=a^D F^2m^2\,\chi_X,\qquad
      \ell_1=4\sin^2(\pi/L) .
 \tag{M10}
$$
Here $k_1$ is the first positive axis frequency.
These are exactly the second-moment and stiffness conditions,
since multiplying a field by a common factor does not
change them with the source transformed inversely.
The Ward identity is $M_X=t\chi_X$.

**Corollary 2.1.** There is a matched solution on each
finite torus. Every matched sequence satisfies
$$
        m_a^2\to m^2-\kappa c_D,\qquad H\to Fm^2,\qquad
              a^2\chi_X\to 1/m^2 .
 \tag{M11}
$$
In particular every such sequence gives the Gaussian law
with mean $F$ and gap $m$ in the vacuum limit of Theorem 2.
In the growing-volume case the longitudinal and transverse
susceptibilities have ratio tending to one. The result
applies at zero stiffness with the source turned off as well.

*Existence.* Tune $tM_X=a^DF^2m^2$ first. For positive
right side this is a strictly increasing continuous
function of $t$ from zero to infinity. For zero use
$t=0$. As $q$ grows to infinity the bond matrix tends
to zero and the frequency ratio tends to one. As $q$
decreases to zero the uniform eigenvalue of $J_a$ diverges,
whereas all the others stay bounded at fixed size.
The spins concentrate on aligned configurations and the
ratio tends to zero. At both ends the field root converges
by bracketing with fixed fields and using the unique limiting
root. Continuity gives the intermediate ratio.

*First estimates.* Put $K=a^2 m_a^2$ and
$\omega(k)=4\sum_i\sin^2(k_i/2)$. The transverse auxiliary
covariance in lattice units satisfies
$$
  \widehat G_\phi(k)=\frac{b}{q+b\omega(k)}
                      +\frac{\widehat G_X(k)}{(q+b\omega(k))^2},
       \qquad
   \langle\phi_x\rangle=\left(\frac1q+\frac b{\chi_X}\right)
                                  M_X e_0 .
 \tag{M12}
$$
This is (7) and the uniform Ward identity. The covariance
relation holds also in the longitudinal direction with
centering.

For every nonzero $k$ and each coordinate,
$$
        \widehat G_\phi(k)\le 1/\omega(k),\qquad
        \widehat G_X(k)\le b q+q^2/\omega(k).
 \tag{M13}
$$
Here is a proof of the first estimate which permits the
nonconvex onsite term. Shift the variables by $d_x$ in
the gradient cost only. The remaining onsite weight is
integrable since $q>0$. The partition function has a
maximizer modulo constant shifts. Indeed along a sequence
of unbounded shift gradients a subsequence has some bond
gradient tending to infinity and dominated convergence
applies. At a maximizer use reflection across opposite
bond planes on the even torus. Cauchy–Schwarz bounds the
square of the shifted integral by the product of those
obtained by reflecting either half to fill the system.
This follows by factoring the crossing Gaussians as inner
products of translated half Gaussians. The two reflected
shifts must both maximize. Pick a maximizer with the fewest
unequal shift bonds. If one unequal bond crosses a reflection
plane, reflecting the half with fewer internal unequal
bonds reduces this number since all crossing shifts now
agree. Thus a constant shift maximizes. Two derivatives
along the real and imaginary parts of a Fourier mode give
(M13) by the lattice Laplacian eigenvalue. The second
bound follows by (M12).

We will use $0\le L_X\le G_X$ entrywise for the centred
longitudinal covariance $L_X$. This is the two-plane
inequality for the positive spin couplings (2), proved
in [Section 2 of the gap paper](https://github.com/arivero/piongap/blob/6272365fbc7ac21863ac747589bd30936a9c9f38/lattice/pion-spin/gap.md#2-two-inequalities-for-the-four-component-measure).
The diagonal at one site and (M10) give
$$
       4b-M_X^2\le4\chi_X,\qquad
                   \chi_X\ge b/(1+a^D F^2 m^2/4) .
 \tag{M14}
$$

*When $q\le1$.* We claim $\chi_X\le C/a^2$. For bounded
physical side this follows from (M10) and (M13). For
growing side, $G_X/\chi_X$ is a probability on physical
displacements in the centred fundamental cube. In each
axis its second moment is at most $\pi^2/(2m^2)$, by the
first cosine condition and
$1-\cos(2\pi x/\ell)\ge8x^2/\ell^2$. Choose a lattice
axis frequency with physical momentum between $m/8$ and
$m/4$. For sufficiently large $\ell$ it exists. Since
$\cos v\ge1-v^2/2$, its Fourier reading is at least half
of $\chi_X$. Use (M13) at this frequency and $a^2 b\to0$
to obtain the bound.

Consequently $M_X^2=O(a^{D-2})$. Sum the second bound
in (M13) over all nonzero modes and all four components,
including separately their centred zero modes bounded by
$\chi_X$. The fixed spin length implies
$$
       b\le b q+q^2(c_D+o(1))+\chi_X/L^D+M_X^2/4 .
 \tag{M15}
$$
The zero-mode term is $O(a^{D-2})$ since the physical
side stays bounded below. The sum of $1/\omega(k)$
with its singular mode omitted, divided by $L^D$, tends
to $c_D$ by the integrable singularity for $D>2$.
Hence $q\to1$ and $K\ge-(c_D+o(1))/b^2$.

*When $q>1$.* By convexity and (9),
$\chi_\phi\le1/K$, so (M12) gives
$\chi_X\le q/K=b+1/K$. We show $K=O(a^2)$. Otherwise
take a subsequence $K/a^2\to\infty$. It has
$\chi_X=o(a^{-2})$, $M_X=o(1)$ and
$\langle\phi_x\rangle=o(1)$ by (M12)–(M14).
By (M13) and $\chi_\phi\le1/K$, all onsite second
moments are bounded. Hence (M4) gives
$\mathbb E D_x\le C b^{-2}\,1_4$ (the global upper
bound $C|\phi_x|^2/b^2$ follows from (5)).
With $e=C b^{-2}=O(a^2)$ the lower part of (9)
and (M12) give
$$
              \chi_X\ge q^2/(K+e)-b q
                         = q(1-b e)/(K+e) .
$$
But (M8) holds with $\mu^2=K$ by onsite convexity alone.
For distinct sites condition on the auxiliary fields
as in the gap proof above. The gradient of the conditional
mean of $X_x$ is the tilted covariance matrix of $s_x$,
whose norm is at most one by (5). Thus
$G_X(0,x)\le(\mathcal L+K)^{-1}(0,x)$ for $x\ne0$.
Multiply by $1-\cos(k_1\cdot x)$ and sum to obtain
$$
        \chi_X\frac{\ell_1}{a^2m^2+\ell_1}
                          \le\frac{\ell_1}{K(K+\ell_1)} .
$$
Since $\ell_1=O(a^2)$ this gives $\chi_X=o(1/K)$,
contradicting the lower bound. Now $q=1+O(b a^2)\to1$.
The same nonzero-frequency argument used for $q\le1$
gives $\chi_X=O(a^{-2})$.


*Forcing a strictly positive effective mass.* The preceding
bounds give $|K|=O(a^2)$ and, by (M12)–(M14),
$\chi_\phi=O(a^{-2})$ and $|\langle\phi_x\rangle|=o(1)$.
The longitudinal zero mode is bounded by the same
susceptibility. Summing (M13) gives the matrix bound
$\langle\phi_x\phi_x^T\rangle\le(c_D+o(1))1_4$ by
residual rotation symmetry. To get the sharp constant
without any prior fourth-moment hypothesis, use the
global inequality
$$
          b^2D_x\le
                     (|\phi_x|^2\,1_4+2\phi_x\phi_x^T)/6 .
$$
Indeed the [Bessel product formula](https://dlmf.nist.gov/10.21.E15)
gives $W(2\sqrt s)=\prod_n(1+\alpha_n s)$ with
$\alpha_n=4/j_{1,n}^2$, where $j_{1,n}$ are the positive
zeros of the ordinary Bessel function $J_1$. Thus for
$w(s)=s/2-\log W(2\sqrt s)$ we have
$w'(0)=0$ and $0\le w''(s)\le w''(0)=1/12$ for $s\ge0$.
Twice differentiating $w(|\phi_x|^2/b)$ proves the bound.

The lower inequality in (9) now implies
$$
        K+(c_D+o(1))/b^2\ \ge\ 1/\chi_\phi\ \ge\ c a^2
$$
for some $c>0$. In particular $\chi_\phi\ge c'/a^2$
as well, since $|K|+b^{-2}=O(a^2)$. Therefore $\chi_X$
is bounded above and below by positive multiples of
$a^{-2}$, and $H=q Fm/(a\sqrt{\chi_X})$ is bounded.
Every accumulation point of $m_a^2$ satisfies the strict
inequality in (M2). We can apply the full Theorem 2
argument on any convergent subsequence of these parameters.

*Recovering the prescribed mass.* The zero-momentum bounds
(M9) and the transformation (M12) give
$a^2\chi_X\to1/m_*^2$ on the subsequence, for both
fixed and growing volumes. With fixed physical side the
first mode then gives $m_*=m$ directly.
For a growing box the first physical frequency tends to
zero. We must control the second moment uniformly.
By (M8) at distinct sites the probability $G_X/\chi_X$
has a bounded exponential moment in each physical axis.
Indeed periodize the kernel $C_\varepsilon$ from the
infinite lattice. Its bilateral exponential sum on an
axis, summing over all other sites, is
$$
          [\mu_\varepsilon^2-4\sinh^2(\alpha a/2)]^{-1}
$$
for a sufficiently small fixed $\alpha>0$. This is
$O(a^{-2})$ before dividing by $\chi_X$. Bounding the
absolute exponential by the two signed exponentials and
using shortest periodic distances proves the assertion.
The diagonal probability costs at most one. By local
covariance convergence this displacement law tends to
$m_*^2$ times the massive free kernel as a measure.
For instance test against convolutions of compact smears
and then use an approximate identity. Its limiting second
moment on one axis is $2/m_*^2$. Expanding the first cosine
in (M10) with the uniform exponential tail also gives
$2/m^2$. Thus $m_*=m$ in both limits.
The formula for $H$ now proves (M11). The covariance
bounds for the longitudinal zero mode are the same in
(M9), so the ratio tends to one as claimed. $\square$

The corollary restricts **all** matched solutions in this
range of bond lengths. For a mass without a bare quadratic coefficient one can
choose $b=B/a$ and $m^2=c_D/B^2$. If the matching is
imposed exactly at each cutoff, the tuned bare coefficient
then tends to zero. If it is instead set to zero identically
the physical mass tends to the same value by (M3).


## 5. A nonzero coupling in two dimensions

Return to (4) at $D=2$ on the torus of side $\ell$. Fix
$m>0,\lambda>0$ and let $G_a=(\mathcal L+a^2m^2)^{-1}$
be the reference covariance per component. Write
$c_a=G_a(x,x)$. The Wick polynomial for four independent
components of common variance $c$ is
$$
       W_c(z)=:\!|z|^4\!:\,=|z|^4-12c|z|^2+24c^2 .
 \tag{11}
$$
For example this follows by applying
$\exp(-c\Delta_z/2)$ to $|z|^4$. Choose
$$
       \boxed{\quad b=\frac1{a\sqrt{24\lambda}},\qquad
                  m_a^2=m^2-24\lambda c_a .\quad}
 \tag{12}
$$
We take the counterterm relative to the free covariance on
the same torus. This specifies the finite-volume prescription.
Since $c_a=O_\ell(1+|\log a|)$, the positivity condition
on $q$ is satisfied.

**Theorem 3.** On each fixed physical torus all smeared
moments in (6) converge to those of the four-component
field with law
$$
       \frac1Z\exp\left(-\lambda\int :\!|\Phi|^4\!:\,dx
                           +H\int \Phi^0\,dx\right)d\mu_m(\Phi) ,
 \tag{13}
$$
where $\mu_m$ is the product of four massive free fields
and the Wick ordering is with respect to $\mu_m$. The
limiting law is reflection positive. For small $\lambda>0$
the pion field has a nonzero connected fourth moment on
separated supports.

The scale in (12) can be understood before the proof.
A lattice field of canonical size
$\phi=a^{(D-2)/2}\Phi$ gives a formal quartic coefficient
$a^{D-4}/(24 b^2)$ in physical units. In two dimensions
the indicated choice keeps it positive. In four dimensions
this coefficient tends to zero with $b\to\infty$.
This count alone does not control the counterterms or
the limit of the measure. In particular (8) gives a
sufficient range of Gaussian behaviour. It says nothing
about all smaller rates of growth of $b$.

### Wick sums and their exponential moments

We give details of the estimates because an expansion
of a single-site integral at small field does not justify
an expansion of the whole normalizing integral. We use
the usual fourth-chaos bound and the low-mode estimate
of Nelson, as developed for instance in
[Hairer's notes on stochastic analysis](https://hairer.org/notes/StochasticAnalysisCourse.pdf).

For the discrete Gaussian define
$$
             V_a^0=a^2\sum_x W_{c_a}(\phi_x).
$$
For the continuum Gaussian define $V^0$ by the analogous
integral with Fourier truncation followed by its $L^2$
limit. These variables converge together with any fixed
list of linear smearings, and
$$
        \sup_a\mathbb E_{G_a} e^{-p V_a^0}<\infty
                    \qquad\text{for each finite }p>0 .
 \tag{14}
$$

To prove this, use Fourier indices in a centred fundamental
cube of integers. In physical units the covariance multiplier
is
$$
        c_a(k)=\frac{1}{m^2+4a^{-2}\sum_i\sin^2(\pi k_i/L)}
                  \le\frac{C_\ell}{1+|k|^2}.
$$
In this paragraph $c_a(k)$ denotes the multiplier and $c_a$
without argument the variance. In position space the Fourier
sum has factor $\ell^{-2}$. Retain modes $|k|\le N$ in
a symmetric convention on the momentum torus. Conditional
expectation of the Wick polynomial given these modes
is the Wick polynomial in the low modes with their own
variance. This follows by averaging the normal-ordered
exponential in the high modes.

Write $G_{a,N}$ for the truncated kernel. For the physical
discrete measure $a^2\sum_x$, Parseval gives
$\|G_a-G_{a,N}\|_2\le C_\ell/N$. The $L^6$ norms of both
kernels are bounded uniformly by Hausdorff–Young and the
summability of $(1+|k|^2)^{-6/5}$. The covariance of two
quartic Wick polynomials of four fields is $192$ times
the fourth power of the cross covariance per component,
by Wick pairings. Thus for the truncated sum $V_{a,N}^0$,
$$
  \|V_a^0-V_{a,N}^0\|_2^2
       =192\ell^2 a^2\sum_x
                  [G_a(0,x)^4-G_{a,N}(0,x)^4]\le C_\ell/N .
 \tag{15}
$$
Use the difference of fourth powers, Cauchy–Schwarz and
the preceding $L^6$ bounds. The continuum estimate is
identical. At fixed $N$ couple the Fourier Gaussians and
use Riemann sums. This proves joint convergence by (15).

The low-mode variance is at most $C_\ell\log(2+N)$.
Completing the square in (11) gives the pointwise lower
bound $-12c^2$. Hence
$V_{a,N}^0\ge-C_\ell\log^2(2+N)$.
For a large number $t$ take $N=\lfloor e^{d\sqrt t}\rfloor$
with $d>0$ small enough to make this bound at least $-t/2$.
If all lattice modes are already included this suffices.
Otherwise the fourth Gaussian chaos estimate
$\|Y\|_p\le(p-1)^2\|Y\|_2$ for $p\ge2$, and (15),
give
$$
     \mathbb P(V_a^0<-t)
         \le\left(\frac{C_\ell p^2}{t\sqrt N}\right)^p .
$$
With $p=t$ this decays faster than any fixed exponential.
This proves (14) and its continuum version.

### Controlling the remainder of the spin integral

Relative to the centred reference measure in (13) at lattice
spacing $a$, the interaction in (4), after adding a constant,
is
$$
   V_a=\sum_x
        [\,v(\phi_x/\sqrt b)-12\lambda a^2 c_a|\phi_x|^2
                                      +24\lambda a^2 c_a^2\,] .
 \tag{16}
$$
On $\max_x|\phi_x|\le a^{-1/8}$ the difference from
$\lambda V_a^0$ is bounded by
$$
          C L^2 b^{-3}a^{-6/8}=O_\ell(a^{1/4})
$$
by (5). Globally $V_a\ge-C_\ell(1+|\log a|)^2$.
Indeed for $|\phi_x|\le\sqrt b$ use the quartic lower
bound in (5) and complete the square in $|\phi_x|^2$.
For larger fields the lower bound proportional to
$|\phi_x|^2/b$ dominates the negative mass adjustment
for sufficiently small $a$.

The Gaussian probability of the excluded set is at most
$C L^2\exp[-c a^{-1/4}/c_a]$. Thus its contribution vanishes
even with any fixed power of the density and with a fixed
exponential of smooth linear tests. For the latter use
Hölder and the bounded covariance of each smear. On the
remaining set (14) supplies uniform integrability. This
proves convergence of the normalized integrals and every
smeared moment, also with the constant source. The error
tests in (7) go to zero by the same uniform bounds. Reflection
positivity follows from (3).

For nonnegative smooth nonzero tests $f_1,\ldots,f_4$
of disjoint support, the derivative at $\lambda=0^+$
of the connected fourth moment of one transverse coordinate
is
$$
             -24\int\prod_{i=1}^4(G_m f_i)(x)\,dx<0 ,
 \tag{17}
$$
where $G_m=(-\Delta+m^2)^{-1}$ on the torus. To see it
differentiate the log generating function once in $\lambda$
and once in each test coefficient. At zero coupling the
Wick polynomial under the source-shifted Gaussian averages
to the fourth power of its vector mean. The coefficient is
independent of the longitudinal shift. The moment estimates
justify the right derivative. This proves Theorem 3. $\square$


## 6. Infinite volume at small coupling

**Theorem 4.** Fix $m>0$, $0<\gamma<m$ and a finite
source bound $H_{\max}$. There is an
$\epsilon>0$ such that for $0\le\lambda<\epsilon$,
$|H|\le H_{\max}$ the expectations in (13) on square tori
of increasing integer side converge on all compact test
polynomials to a translation-invariant, Euclidean invariant,
reflection-positive field on the plane. For centred local
polynomials at distance $d$ the covariance is bounded by
$C e^{-\gamma d}$, with $C$ depending on the observables.
The reconstructed time-translation theory has a unique
vacuum and gap at least $\gamma$. For any fixed nonnegative
nonzero smooth $f_1,\dots,f_4$ of disjoint compact supports,
(17) holds on the plane. In particular at sufficiently
small positive coupling the four-pion correlation on these
supports is non-Gaussian.

We prove the assertions by a local expansion with constants
independent of the volume. There are two issues with the
massive Gaussian field. On neighbouring squares it has
singular short-distance correlations. Couplings between
well separated sets are smooth, but summing their
derivatives costs factorials. We first keep all neighbours
in a common Gaussian group and then localize the derivative
bounds to individual squares.

### Uniform local integrability

First complete the square in the constant source in
(13). Write the physical field as $\Phi=\Psi+F_0 e_0$,
with $F_0=H/m^2$ and $\Psi$ the variable of integration
against the centred free law. The translated interaction
uses the original Wick subtraction at this mean. At a cutoff
its polynomial is $W_c(\Psi+F_0 e_0)$. This is a fixed sum
of Wick powers of degrees zero through four in $\Psi$.

Use unit squares $Q_i$ indexed by their centres, on a
large integer torus or on the plane. Take a union of squares
or arbitrary measurable parts $E_i\subseteq Q_i$.
Let $V_i=\int_{E_i}:\!|\Psi+F_0 e_0|^4\!:$ and
$$
          u_i=\exp\{-\lambda V_i +\Psi(h_i)\}-1 .
 \tag{18}
$$
Here $h_i$ is a local test source. Its deterministic
factor from $F_0$ is restored in the generating function.
For the plane calculation use only finitely
many active squares initially. The reference law is Gaussian
with the mass $m$ covariance of the corresponding space.

For every fixed finite $p$, $\|V_i\|_p$ and
$\|e^{-V_i}\|_p$ are bounded uniformly in $i$, the sets
and the volume. To repeat (15) use the physical Fourier
cutoff $|2\pi k/\ell|\le N$. With frequency measure
$\ell^{-2}\sum_k$ the kernel tail has $L^2$ norm at
most $C_m/N$ and the $L^6$ bound is uniform for $\ell\ge1$.
This follows by counting frequencies in shells of unit
width, or integrating the same multipliers on the plane.
In the variance calculation one position is restricted
to $E_i$ of area at most one. Bound the other integral by
the full absolute integral of the difference of fourth
powers. The lower Wick degrees
use the differences of the corresponding lower powers
of the kernels, integrated over two sets of area at most
one. The constant term cancels. Hypercontractivity with
degree four applies to this finite sum by the triangle
inequality, uniformly for bounded $F_0$.
The truncated variance at a point is bounded by
$C_m\log(2+N)$, so the Nelson estimate applies unchanged.
The resulting Wick integral is measurable in the field
restricted to the open square. For instance, first remove
a thin boundary strip and use compactly supported mollifiers
of smaller radius. The Wick covariance formula gives the
same limit, since mollification converges on the covariance
in $L^4$ and the strip contribution tends to zero in $L^2$
of probability. Smooth linear tests in the square also
approximate the stated $L^2$ sources in mean square.

A Gaussian linear measurement has variance at most
$m^{-2}\|h_i\|_2^2$. Thus for complex sources and
$0\le\lambda\le1$, $\|h_i\|_2\le1$,
$$
        \|u_i\|_p\le C_{m,p,H_{\max}}(\lambda+\|h_i\|_2).
 \tag{19}
$$
Use $|e^z-1|\le |z|(1+e^{\operatorname{Re}z})$ and
Hölder. The same proof bounds the first two right
$\lambda$ derivatives by constants, uniformly on this set.
Derivatives of fixed order in the real shift $F_0$
are bounded as well, since they insert lower Wick powers.
All dependence on the test sources is analytic.

### A bound for Gaussian products

For any finite set of active squares let $\Sigma$ be their
joint Gaussian covariance, viewed as a form on test
sources. The variance of $\Psi(r)$ is the squared dual
norm $\|r\|_{-1}^2$ for the Sobolev norm
$$
              \|f\|_1^2=\int(|\nabla f|^2+m^2|f|^2) .
$$
We take the sum of these norms over components.
There is an absolute volume-independent constant $P=P_m$
such that
$$
       \Big\|\sum_i r_i\Big\|_{-1}^2
                         \le P\sum_i\|r_i\|_{-1}^2
 \tag{20}
$$
for sources in the squares. Indeed use a smooth cutoff
equal to one on each square and vanishing a fixed distance
outside. The sum of the squared $\|\cdot\|_1$ norms of the
cutoffs times one test function is at most $P$ times
its squared norm, by bounded overlap. Duality gives (20).

Partition the active squares into groups $B$. For a positive
semidefinite matrix $R_{BC}$ with diagonal one, multiply
all covariances between different groups by $R_{BC}$,
writing $\Sigma_R$ for the result. Equivalently give
each group a unit vector $e_B$ with that Gram matrix,
and replace the sources by $e_B\otimes r_i$. This preserves
(20). By the [Gaussian Hölder inequality of Chen, Dafnis
and Paouris](https://arxiv.org/abs/1306.2410),
$$
            \left\|\prod_i u_i\right\|_{L^2(\Sigma_R)}
                          \le\prod_i\|u_i\|_{2P} .
 \tag{21}
$$
Indeed the covariance is bounded above by $P$ times the
block diagonal covariance of **individual squares**. Apply
the inequality to $|u_i|^2$ on finite lists of linear
measurements in each square, and pass by approximation in
$L^{2P}$. The one-square marginals have not changed.

### Separating the singular and smooth correlations

Call squares neighbours if their centres have periodic
maximum-coordinate distance at most four, including
coincidence. On the plane use ordinary distance in that
norm. The groups $B$ will be the connected components of
the active set in this neighbour relation. Distinct groups
are separated by a fixed positive distance.

To differentiate a Gaussian integral in a covariance
between two groups, we require a uniform estimate on
directions of translation of the Gaussian field. Choose
a finite or countable family of smooth directions, each
supported within maximum-coordinate distance $3/2$ of
a particular square centre in its group. A direction $f_i$
is used only on the group to which $i$ belongs. For the
covariance $\Sigma_R$ the map
$$
        \bigoplus_i H_i^1\ \longrightarrow\
             \text{Cameron--Martin space of }\Sigma_R,\qquad
          (f_i)\longmapsto
                \left(\sum_{i\in B} f_i\big|_B\right)_B
 \tag{22}
$$
has norm at most a constant $C_m$. Here $H_i^1$ has the
preceding Sobolev norm and the indicated support restriction.
The Cameron–Martin norm measures the size of a translation
in a Gaussian integral. To see the bound, in the independent
Gaussian representation with group vectors $e_B$ use the
single translation $\sum_i e_{B(i)}\otimes f_i$. It induces
the required shifts since different groups' enlarged
squares are disjoint. Its squared Sobolev norm is at most
a constant times the sum of the squared individual norms
by bounded overlap. Restricting the observations cannot
increase a translation norm. This proof works also if the
matrix $R$ is singular.

On distinct groups $B,C$ decompose the cross covariance
into sums of real rank-one kernels,
$$
       G_m\big|_{B\times C}
           =\sum_{i\in B,\ j\in C}\ \sum_\nu
                    c_{ij\nu}\, f_{ij\nu}\otimes g_{ij\nu},
       \quad
       \sum_\nu |c_{ij\nu}|\le C_{m,\gamma'}e^{-\gamma' d(i,j)}
 \tag{23}
$$
for any fixed $\gamma<\gamma'<m$. Here $d(i,j)$ is physical
Euclidean distance between centres, with the shortest
periodic distance on the torus. The factors have norm at
most one in the respective spaces $H_i^1,H_j^1$.
To construct the decomposition use a smooth partition
of unity on each group with support within distance one
of its centres in maximum norm. For example sum translates
of bumps equal to one on the squares and normalize by
this sum on a neighbourhood where it is bounded below.
An additional smooth cutoff of the denominator extends
the functions by zero with uniformly bounded derivatives.
Multiply the covariance by the two partition functions
and take the double Fourier series on fixed enlarged
squares. The kernel and every fixed derivative are bounded
by $C e^{-\gamma' d(i,j)}$ there. This follows by the
massive heat integral away from zero, summing the images
on a torus, with an intermediate rate between $\gamma'$
and $m$ to absorb polynomial factors. Repeated integration
by parts gives arbitrarily many powers of decay in both
frequency labels. Cut the Fourier functions off smoothly
on slightly larger squares within the support in (22).
The $H^1$ cost is at most linear in each frequency. The
absolute coefficients after that cost are summable with
the displayed bound. The four internal components give
four copies.

### Differentiating between groups

Temporarily approximate each $u_i$ by bounded smooth
functions of finitely many smooth Gaussian measurements
inside its square. One derivative in $R_{BC}$ inserts the
cross covariance contracted with one directional derivative
on each of the groups $B,C$. This follows by differentiating
a Gaussian characteristic function. The two symmetric
matrix entries cancel the factor $1/2$. For a tree of
$k$ derivatives expand each edge by (23). There are
$2k$ resulting directions. Denote by $d_i$ the number
assigned to the square $i$.

Integrate the directional derivatives by parts against
the full Gaussian. For the expectation of the differentiated
product the bound, before multiplying by the coefficients
in (23), is
$$
                C_m^{2k}\left(\prod_i\sqrt{d_i!}\right)
                                        \prod_i\|u_i\|_{2P} .
 \tag{24}
$$
Here is the factorial calculation. For $r$ directions
$h_1,\ldots,h_r$ in a Gaussian translation space, the
integration-by-parts polynomial is their Wick product,
of $L^2$ norm
$\sqrt{r!}\,\|\operatorname{Sym}(h_1\otimes\cdots\otimes h_r)\|$.
This follows from the Gaussian exponential identity or
Wick's rule. Use the tensor power of (22) to bound the norm
by the corresponding one in the orthogonal direct sum
times $C_m^r$. In that direct sum only permutations
preserving the square labels contribute to the squared norm.
There are at most $\prod_i d_i!$ such permutations, and
each scalar product has magnitude at most one. This proves
(24) by Cauchy–Schwarz and (21). Keeping the separate
factorials is needed when many groups are involved.

The bounds also justify the use of (23) by absolute
convergence. For general $u_i$, approximate in each
$L^{2P}$ by the smooth cylinder functions just used.
Equation (21) controls the expectations, and (24) applied
to a telescoped difference controls every integrated
derivative in the finite forest identity below. Thus no
pointwise differentiability of a Wick exponential as a
function of distributional fields is required.


### Summing the connected weights

Expand the partition function as
$\sum_S\mathbb E\prod_{i\in S}u_i$, summing over subsets
of the finite set of squares. For each $S$ form its
neighbour components. Apply the
[Brydges–Kennedy forest identity](https://arxiv.org/abs/hep-th/9409094)
to the Gaussian expectation as a function of $R$ on those
components. The identity evaluates the all-ones correlation
matrix by a sum over forests. For a forest, differentiate
once per edge and integrate its edge parameters independently
over $[0,1]$. The matrix used under the integral has entries
equal to the minimum parameter on the path joining the
two groups, zero if disconnected, and one on the diagonal.
It is positive semidefinite because it averages the block
matrices of connectivity above a common threshold. For
smooth cylinder functions one may first use Schwartz
functions and a compact Fourier cutoff, so the Gaussian
characteristic-function formula extends smoothly in every
matrix entry. The estimates above pass the identity to
the stated products.

Different forest components factor exactly. Consequently
$$
     Z=\sum_{\{Y_1,\ldots,Y_r\}\ {\rm compatible}}
                            \prod_j a(Y_j) ,
 \tag{25}
$$
including the empty term. Each $Y$ is a nonempty set
of squares. Its weight is the sum of the **tree** terms
on the neighbour components of $Y$. Compatibility means
that squares in different sets are never neighbours.
These are the usual polymer weights. The grouping depends
only on the active set itself. In particular a component
with no forest edge contributes its original Gaussian
expectation.

For each neighbour component choose a deterministic
spanning tree using the near edges. Each derivative in
a tree term connecting two components chooses two square
labels from (23). Together with the deterministic edges
these choices give a spanning tree on the individual
squares. The original component tree and chosen labels
can be recovered by contracting the near components.
Put $\delta=\sup_i\|u_i\|_{2P}$. Equations (23) and (24)
then imply for $n=|Y|$
$$
 |a(Y)|\le (C\delta)^n
         \sum_{T\ {\rm tree\ on}\ Y}
              \prod_{\{i,j\}\in T}e^{-\gamma' d(i,j)}
                         \prod_{i\in Y}\sqrt{\deg_T(i)!} .
 \tag{26}
$$
Adding exponential factors on the near edges costs at most
a constant per square, and adding near edges only increases
the factorials. Constants may depend on $m,\gamma'$.

For any fixed $p>0$ this gives
$$
       \sup_i\sum_{Y\ni i}|a(Y)|
                    e^{p |Y|+\gamma\,\operatorname{diam}Y}
                  \le C_p\delta
 \tag{27}
$$
for sufficiently small $\delta$. To verify it, bound the
diameter by the sum of the lengths of the tree edges.
Fix the root at $i$, label the other $n-1$ sites and
divide by $(n-1)!$. Drop distinctness when summing their
locations along the labelled tree. The weight
$e^{-(\gamma'-\gamma)d(i,j)}$ has bounded row sum.
For $n\ge2$ the number of labelled trees with degrees
$d_i\ge1$ summing to $2n-2$ is
$(n-2)!/\prod_i(d_i-1)!$ by the Prüfer code. Thus the
remaining factor is bounded by an exponential in $n$,
using
$\sum_{d\ge1}\sqrt{d!}/(d-1)!<\infty$.
The singleton term satisfies (27) directly.

For completeness, in the logarithm of (25) a list of
polymers contributes its product of weights times $1/r!$
times the alternating sum over connected spanning graphs
of its incompatibility graph. This is the exponential
formula for labelled graphs, allowing repeated polymers,
which are incompatible with themselves. The absolute
alternating sum is at most the number of spanning trees.
Indeed fix a strict edge order. Group connected graphs
by their minimal spanning tree. For each tree the remaining
eligible edges can be chosen independently, since each
must exceed every edge on its tree path. Summing their
signs gives zero or a single sign.

Choose $p$ in (27) large enough to pay for
$\gamma\,4\sqrt2$ per incompatibility edge in a tree,
as well as at least two units per square. For small
$\delta$, the sum of the weighted absolute activities of
all polymers incompatible with a fixed $Y$, including
a factor $e^{|Y'|}$ on a child $Y'$, is at most $|Y|$.
This follows by summing (27) over at most $81|Y|$
neighbouring square centres. Iterating the rooted-tree
bound gives at most $e^{|Y|}$ for the descendants of $Y$.
Indeed the sum over unordered children is bounded by
the exponential of the sum of the child weights times
their descendant bounds. Induct first on tree height.
This is the [Kotecký–Preiss convergence criterion](https://www.math.ucla.edu/~biskup/290k.1.24w/PDFs/Kotecky-Preiss.pdf)
in this setting.

It follows that the log series converges absolutely,
locally uniformly in the test sources, with a summable
majorant even after multiplication by the exponential of
$\gamma$ times the diameter of the whole cluster and
by a small exponential of the total size. The diameter
is controlled by the individual diameters and the lengths
of the near connections between incompatible sets. For
the entire log partition function the bound is proportional
to the number of squares. For clusters meeting one fixed
square the bound is uniform in the volume. The summed
series is the logarithm near zero activities by the graph
identity, and throughout the stated small domain by uniform
convergence, or by exponentiating its power series after
scaling all activities by a common parameter.

### Removing the box, preserving rotations and computing the response

Take a test source supported on finitely many squares.
In the difference of log partition functions with and
without it, only clusters meeting those squares contribute.
The large-diameter tail is uniformly small. For a fixed
finite set of squares all the Gaussian expectations
of products of the $u_i$ converge from the torus to
the plane. One proof first smooths the fields at fixed
scale and uses the massive heat kernel and its periodic
images. The uniform Wick estimate above then permits
removal of the smoothing. More explicitly, smoothing at
scale $1/N$ changes the covariance multiplier by a factor
bounded in absolute difference from one by
$C\min(1,|k|^2/N^2)$ for a symmetric mollifier, with
$k$ now physical momentum. The $L^2$ and $L^6$ estimates
in (15) apply to the cross and smoothed covariances as
well. Together with uniform exponential integrability,
or first clipping the exponential as a function of the
Wick integral, this gives the asserted convergence.
The activities on a finite set are determined recursively
by these expectations, since the single-polymer term in
the forest identity for $S$ is $a(S)$ and all other terms
are products for proper subsets. Therefore the local log
series and all its source derivatives converge.

The same limiting functional is obtained if the massive
Gaussian is first taken on the plane with mean $F_0e_0$ and the interaction
restricted to growing bounded regions.
Use (18) on the portions of the squares inside the region.
The argument only requires that every fixed ball eventually
lie in its interior. In particular one may take growing
discs centred at any point. The Gaussian law and Wick
ordering on the plane are Euclidean invariant. Taking
rotated or translated discs therefore gives full Euclidean
invariance. Reflection positivity follows from the torus
construction, and positivity of the probability law from
the finite-dimensional limits. The local exponential bounds
give continuity on test functions. For example the second
moment on a unit cube is bounded by $C\|f\|_2^2$ by
analyticity on an $L^2$ ball there. Summing the bounds for
rapidly decreasing tests gives a continuous characteristic
functional and a tempered random distribution.

For the covariance of two local polynomial observables
use independent test parameters on their supports.
Only connected terms meeting both supports contribute
to mixed derivatives of the log. Their bound is
$C e^{-\gamma d}$ by the diameter weight and Cauchy's
inequality for the test parameters. In a covariance of
polynomials, the expansion in cumulants contains at least
one mixed cumulant in every surviving term. This gives
the stated exponential clustering.

One or two right derivatives in $\lambda$ can be taken
termwise at zero and in a sufficiently small positive
interval. To check this, at a differentiated square use
the uniform bound for the derivative after (19) in place
of $\delta$. In the majorant replace all undifferentiated
norms by a fixed small upper bound $\delta_0>0$ independent
of the varying parameters. Differentiating costs a constant
times $\delta_0^{-2}$ times at most the square of the
total number of square occurrences. The extra exponential
of total size absorbs this factor. Thus (17) passes to
the plane with an $O(\lambda^2)$ remainder for the connected
moment at fixed tests. In taking the derivative itself one
can equivalently use the growing-disc construction, for
which (17) at finite radius integrates over that disc.
The integral converges by exponential decay at large
distance and local integrability of the free propagator.

Finally the time-translation semigroup exists on the
reflection quotient. For local polynomials its reflected
autocorrelations are bounded, nonnegative and log convex by
reflection positivity. Hence translations forward are
contractions. Continuity of translated smooth smearings in
the local norms gives a strongly continuous semigroup,
with a nonnegative self-adjoint Hamiltonian. For each
centred polynomial its reflected autocorrelation at
separation $t$ is $O(e^{-\gamma t})$. Positivity of its
spectral measure excludes energies below $\gamma$ on this
vector. Polynomials are total in the field reconstruction,
by the exponential bounds for finite lists. This proves
uniqueness of the reconstructed vacuum and the claimed
gap, both for the full spin law and its pion restriction.
The nonzero two-point function at separated times persists
from zero coupling by continuity. This proves Theorem 4.
$\square$


## 7. Matching a mass and a stiffness while changing the interaction

For the $D=2$ plane law let $M=\langle\Phi^0\rangle$,
$\chi_T=\widehat C_T(0)$,
$\chi_L=\widehat C_L(0)$, using the centred longitudinal
covariance. Set
$$
   \xi_T^2=-\partial_{p^2}\log\widehat C_T(p)\big|_{p=0},
   \quad m_2=\xi_T^{-1},\quad Z_T=m_2^2\chi_T,\quad
   F_2=M/\sqrt{Z_T} .
$$
Let $\chi_{4,T}$ be the connected fourth moment per
unit area at zero momentum and
$g_4=-\chi_{4,T}/(\chi_T^2\xi_T^2)$. These quantities are
well defined at small coupling. The cluster bounds permit
integration of connected functions after fixing one unit
square. Indeed on a product of squares they bound the
form on local test sources by a constant times an exponential
of the negative diameter, by the mixed derivative argument.
The sum over the other squares converges even with polynomial
weights in their distances. This suffices for Fourier
derivatives and for the same bounds on the first two
coupling derivatives. Using a smooth local anchor of integral
one defines the translation-invariant per-area reading.

For fixed $m,H$ one obtains
$$
 \begin{split}
        M &=F_0-\frac{4\lambda F_0^3}{m^2}+O(\lambda^2),\\
   \widehat C_T(p)&=\frac1{p^2+m^2}
                      -\frac{4\lambda F_0^2}{(p^2+m^2)^2}
                                      +O(\lambda^2),\\
   \widehat C_L(p)&=\frac1{p^2+m^2}
                      -\frac{12\lambda F_0^2}{(p^2+m^2)^2}
                                      +O(\lambda^2),\\
         \chi_{4,T}&=-24\lambda/m^8+O(\lambda^2).
 \end{split}
 \tag{28}
$$
For the derivation add a compact vector source $f$. As in
(17) the first coupling derivative of the normalized log
generating function is
$$
             -\int\left(|F_0 e_0+G_m f|^4-F_0^4\right)dx .
$$
Differentiate in the source and use the Fourier multiplier
of $G_m$. In particular
$$
  m_2^2=m^2+4\lambda F_0^2+O(\lambda^2),\qquad
  Z_T=1+O(\lambda^2),\qquad
  g_4=24\lambda/m^2+O(\lambda^2).
 \tag{29}
$$
The susceptibility ratio is
$1-8\lambda F_0^2/m^2+O(\lambda^2)$.
The constant source is an independent parameter. One
can keep it positive throughout the comparison.

Fix any desired $m_2>0$ and $F_2>0$. Work first at
$m=1$, and take a sufficiently small fixed positive
dimensionless coupling $u=\lambda/m^2$. Vary $H/m^2$
in a bounded interval containing the desired stiffness
in its interior. At zero coupling $F_2=H/m^2$. The
estimates above and continuity therefore give an exact
root at small positive $u$. Its derivative also stays
positive on a small interval by the same expansion.
Now rescale lengths to realize the desired $m_2$.
In two dimensions the field has zero engineering dimension
and Wick ordering is tied to the reference mass. Rescaling
the reference covariance along with the coordinates sends
$m,\sqrt\lambda,\sqrt H$ to the same multiples of themselves,
with $F_2$ unchanged. This gives exactly matched interacting
and free examples with distinct fourth correlations.
Their two-point masses do not need to equal their spectral
gaps.

If one wishes to match the **actual gap** instead,
the interacting theory has a finite gap $\Delta>0$ by
Theorem 4 and its nonzero pion correlation at separated
times. The full gap is seen by a pion as follows. The
microscopic action (2) is a ferromagnetic spin law.
All the hypotheses of
[the smeared gap comparison, Theorem 3](https://github.com/arivero/piongap/blob/6272365fbc7ac21863ac747589bd30936a9c9f38/lattice/pion-spin/gap.md#8-the-gap-of-the-limiting-field-from-one-local-pion)
hold for $H\ge0$. Reflection positivity was proved using
(3), and (7), (13) and the volume bounds give the local
uncentred first and second moments with a common spin
normalization. In the estimate on any fixed pair of slabs
one takes the limits in that order. Thus the pion and
full spin thresholds agree, including at zero field.
Taking $m=\Delta$ and $H=\Delta^2 F_2$ in the free
construction matches that gap and stiffness exactly.
The interaction still distinguishes the theories.
Equivalently one can dilate the interacting example
to any prescribed positive gap after fixing $F_2$.
No assertion of an isolated one-particle pole enters this
matching.

### Where the scalar is visible

The longitudinal excitation in the Gaussian example is
independent of pion histories. At $\lambda>0$ and $F_0>0$
the three-point response for one longitudinal and two
identical transverse tests is
$$
   \langle\Phi^0(v)\Phi^1(f)\Phi^1(g)\rangle_{\rm conn}
     =-8\lambda F_0\int (G_m v)(G_m f)(G_m g)\,dx
                                +O(\lambda^2).
 \tag{30}
$$
For positive tests placing $v$ on the reflected side and
$f,g$ on the positive side, this gives a strictly nonzero
inner product between the centred scalar and a centred
pion pair at sufficiently small coupling. The pair now
measures at least one scalar direction. The [longitudinal reconstruction](../longitudinal-pion/paper.md)
proves density of pion histories in the interacting plane limit
at weak positive coupling and nonzero source.

## 8. Scope in other dimensions

In $D=3,4$ the window (M2) with finite $m_a^2$ supplies
autonomous Gaussian examples, including a positive
mass at vanishing bare quadratic coefficient. In $D=3$
the quartic count in Section 5 would suggest $b$ of order
$a^{-1/2}$ for an interacting alternative. The argument
following (M9) shows that a bounded bare coefficient then
loses finite physical propagation in the normalization (6).
A larger adjustment is needed. The Wick estimate of Section
5 was for two dimensions.

In four dimensions the same count puts a finite bare
quartic at $b$ of order one. Neither the sharp local
estimate (M5) nor the small-argument expansion in (5)
gives the critical law there. A cancellation of the
leading mass in (M2) is another boundary excluded from
that theorem. The unmodified nearest-neighbour action
also has its own problem. The existence of a gap on
the trajectories constructed here has no direct implication
for a prescribed colour theory. Such an implication would
require matching its observables and the spectral sectors
being tested.


## Appendix A. How much can the bonds be shortened?

The constant in (M5) can be controlled quantitatively.
This extends the Gaussian result to a regime in which
the bare quadratic adjustment can diverge in physical
units. Define
$$
     e_D(b)=
          \begin{cases}
           b^{-1/2},&D=3,\\
           (1+\log b)/b,&D=4,\\
           1/b,&D\ge5 .
          \end{cases}
$$
Consider the conditions
$$
          b\to\infty,\qquad a^2 b\to0,\qquad
                   e_D(b)=o(a^2 b^2) .
 \tag{A1}
$$
For the power $b=a^{-\alpha}$ these hold for
$4/5<\alpha<2$ in $D=3$ and $2/3<\alpha<2$ in
$D\ge4$. The bounds on $\alpha$ are sufficient.

**Theorem 5.** Let $D\ge3$ and (A1) hold. In Theorem 2
one may replace (M2) by
$$
                m_a^2+\frac{c_D}{a^2 b^2}\to m_*^2>0 .
 \tag{A2}
$$
All the existence and matching consequences of Corollary
2.1 persist, with the first conclusion of (M11) replaced
by (A2) for $m_*=m$. In particular no non-Gaussian limit
at the prescribed positive mass and finite stiffness can
be obtained on any matched branch satisfying (A1).

### A cube whose width grows with the bond range

Set $K=a^2 m_a^2$. We first show uniformly when
$|K|\le C(a^2+b^{-2})$ that the right side of (M5)
can be replaced by
$$
                     b^{-2}[c_D-C'e_D(b)]\,1_4 .
 \tag{A3}
$$
Fix $R=\lfloor\sqrt b\rfloor$ and take a Dirichlet
cube of side $2R-1$ centred at $x$. It fits inside the
periods by $a^2 b\to0$. Its Dirichlet eigenvalues are
bounded below by $c/b$. Since $K=o(1/b)$, the Hessian
lower bound on the conditional density is at least half
of the Dirichlet Laplacian. Thus its Poincaré constant
is at most $C b$. All centred fourth moments of the
**single central vector** are bounded by a constant.
Indeed (9) in the cube, also under arbitrary added linear
tilts, bounds the central variance by twice the massless
Dirichlet Green function, at most $2c_D$. Integrating
in the tilts proves the moment bound.

For the conditional covariance at the central site the
lower inequality of (9) gives
$$
   \operatorname{Cov}_R(\phi_x,\phi_x)\ge
       (\mathcal L_R^{\rm Dir}+2/b)^{-1}(x,x)\,1_4
                          \ge [c_D-Ce_D(b)]\,1_4 .
 \tag{A4}
$$
Here $D_y\le 1/b$ everywhere. The last estimate has an
elementary lattice proof. The Dirichlet sine eigenfunctions
in each direction vanish at the centre for even indices
and have squared value $1/R$ for odd indices. Thus the
central reading is a product midpoint quadrature on
$[0,\pi]^D$ of the multiplier
$(\omega(k)+2/b)^{-1}$, with step $\pi/R$ and normalized
volume. In the cube nearest the origin the error against
the massless integral is $O(R^{2-D})$. Off that cube the
added mass changes the integrand by at most
$C R^{-2}|k|^{-4}$. The midpoint error on each cell is
bounded by the cell volume times the same bound, by the
second derivatives and cancellation of the linear term.
Summing gives a further
$O(R^{-2}\int_{1/R}^1 r^{D-5}\,dr+R^{-2})$, proving
(A4). The logarithm in $D=4$ comes from this integral.

Put $M_R=\mathbb E_R\phi_x$. If $|M_R|$ stays below a
fixed sufficiently large constant, (M4), (A4) and the
centred fourth-moment bound give
$$
       \mathbb E_R D_x\ge b^{-2}[c_D-C e_D(b)]\,1_4,
           \qquad \mathbb E_R\|D_x\|^2\le C b^{-4}.
 \tag{A5}
$$
When $|M_R|$ exceeds this constant, use in the quadratic
form a smaller nonnegative matrix
$T_x=K_0 b^{-2}\mathbf1_{\{|\phi_x|\ge K_1\}}1_4$.
Choose $K_0>2c_D$, then $K_1$ large enough for
$T_x\le D_x$ by (M4) for all large $b$. Choose the
threshold on $|M_R|$ sufficiently large that the
conditional probability here exceeds $1/2$, using the
uniform centred variance. The same two bounds (A5)
hold for $T_x$. In the bounded-mean case use $T_x=D_x$.

For a vector test $f$, write $\bar f=\mathbb E_R f$.
Then
$$
 \mathbb E_R(f^TD_x f)
   \ge \bar f^T(\mathbb E_R T_x)\bar f
                - C b^{-2}|\bar f|\sqrt{\operatorname{Var}_R f}.
$$
The Dirichlet form contributes at least
$c b^{-1}\operatorname{Var}_R f$. Completing the square
uses half this contribution and costs at most
$C b^{-3}|\bar f|^2$. The remaining half more than
covers the desired coefficient on the variance. This
proves (A3) after averaging over exterior data.

### Error bounds under physical rescaling

Under (A2), $K+c_D/b^2=a^2(m_*^2+o(1))$. By (A1)
and (A3), (M7)–(M8) hold with squared mass
$K+[c_D-C'e_D(b)]/b^2=a^2(m_*^2+o(1))$.
The covariance estimate therefore gives a mean
$O(a^{(D-2)/2})$ and a diagonal covariance bounded
by $c_D+O(a(1+|\log a|))$. To see this latter bound
on cubes, retain the zero mode separately, bound the
other terms by the massless sum, and compare cells by
a first derivative bounded by $C|k|^{-3}$. The first
cell and the zero mode each cost $O(a^{D-2})$. On
rectangles with all physical periods bounded below,
the same bound follows by using the massive multiplier
and cells of maximum width $O(a)$. Integrate the derivative
bound away from an $O(a)$ ball, and use $O(a^{-2})$
in the enlarged central ball. Infinite periods follow
by limits.

The global Hessian bound following (M15) now gives
$$
          \mathbb E D_x
                    \le [c_D+O(a(1+|\log a|))]\,b^{-2}\,1_4 .
$$
Here $a(1+|\log a|)=o(a^2 b^2)$ by (A1).
Consequently (M9) holds with the two squared masses
both equal to $a^2(m_*^2+o(1))$. The transfer of
observables still works because $b|K|=o(1)$. The rest
of the proof of Theorem 2 is unchanged.

### Excluding anomalous tuning branches

Start with (M10). The proof for $q\le1$ of (M14)–(M15)
already gives $K\ge-C/b^2$, $q\to1$ and
$\chi_X=O(a^{-2})$. For $q>1$ first exclude
$K/(a^2+b^{-2})\to\infty$ along a subsequence by the
corresponding argument after (M15). Indeed the only
comparison needed there is $e=C b^{-2}=o(K)$, so the
same lower bound of order $1/K$ contradicts the first
cosine test. This gives
$|K|=O(a^2+b^{-2})$, $q\to1$ and again
$\chi_X=O(a^{-2})$. Hence (A3) is available.

As in Corollary 2.1, the diagonal second moment of
$\phi_x$ is bounded above by
$[c_D+O(a(1+|\log a|))]1_4$ using (M13), including the
mean and zero mode. The lower bound (9) implies that
$u_a=K+c_D/b^2$ satisfies $u_a\ge c a^2$.
The improved lower Hessian estimate then gives (M8)
with squared mass $\mu^2=u_a-o(a^2)>0$.
If $u_a/a^2\to\infty$ on a subsequence, (9) and (M12)
give $\chi_X\ge(1-o(1))/u_a$ since $b u_a=o(1)$.
On the other hand applying (M8) to the difference of the
first cosine and the constant mode as before gives
$$
              \chi_X\le\frac{a^2 m^2+\ell_1}
                                     {\mu^2(\mu^2+\ell_1)}
                          =o(1/u_a).
$$
This contradiction bounds $u_a/a^2$ above. Thus each
accumulation point is finite and strictly positive.
It gives (A2) on that subsequence. The physical source
is bounded as in Corollary 2.1 and the same uniform
second-moment argument recovers $m_*=m$ and $H=Fm^2$.
This proves Theorem 5. $\square$

The range window still requires the bonds to extend over
a diverging number of lattice sites. It does not cover
fixed $b$, the standard nearest-neighbour action, or
arbitrary derivative interactions.


## Appendix B. A finite-cutoff prediction in four dimensions

Here the physical side is one, $H=m_a^2=0$, $a=1/L$,
$b=B L$ with $B=\sqrt{c_4}$. Theorem 2 gives mass one.
The first finite-size effects of the two-point function
can also be calculated. This makes a useful test of the
distinction between the auxiliary field and the original
pion spin.

**Proposition B.1.** At every lattice momentum, uniformly,
$$
 \widehat G_\phi(k)^{-1}
   =\omega(k)+\frac{c_4}{b^2}
       -\frac{2c_4^2}{b^3}
       -\frac{\log L}{8\pi^2 b^2 L^2}
       +O(L^{-4}) .
 \tag{B1}
$$
In particular for the original spin $X_x=\sqrt b\,s_x$
and its second-moment mass on this torus,
$$
 \begin{split}
       a^2\chi_X
          &=1+\frac B L+
                    \frac{\log L}{8\pi^2B^2 L^2}+O(L^{-2}),\\
        m_{2,X}
          &=1+\frac{(4\pi^2-1)B}{2 L}
                    -\frac{\log L}{16\pi^2 B^2 L^2}
                    +O(L^{-2}) .
 \end{split}
 \tag{B2}
$$
These are statements about fixed-volume readings, with
no assertion that the spectral gap has these cutoff errors.

### The fluctuation term in the inverse covariance

In (M7) let $P$ project each vector entry onto constants
in field space and $P^\perp=1-P$. Thus $P\mathcal B^{-1}P$
on constant vectors is precisely the covariance $G_\phi$.
The Schur complement gives
$$
      G_\phi^{-1}=\mathcal L+\langle D\rangle-\mathcal E,\qquad
      \mathcal E=P D P^\perp(P^\perp\mathcal B P^\perp)^{-1}
                                              P^\perp D P .
 \tag{B3}
$$
Here $D$ in operator products is the block multiplication
operator with blocks $D_x$ in (M4). The compression inverse
is on its complementary space. Bound it above in form
by $C_\varepsilon\otimes1$ from (M7), since the comparison
operator commutes with $P$. The form of $\mathcal E$
is therefore bounded above by a matrix with entries
contracting $C_\varepsilon(x,y)$ with covariances of the
entries of $D_x,D_y$.

We need the even-degree improvement for only the leading
quadratic part $T_x=(|\phi_x|^2\,1_4+2\phi_x\phi_x^T)/6$
of $b^2 D_x$. Each covariance between entries of $T_x,T_y$
is bounded in absolute value by $C G_\phi(x,y)^2$.
Here is a short proof. For nonnegative smears $U,V$
of the zero-field spins, the covariance of $U_1^2,V_1^2$
is nonnegative by the two-plane cosine inequalities.
The covariance of $U_1^2,V_2^2$ is nonpositive by placing
the two cosine coordinates in different planes. Their
difference equals $2\langle U_1 U_2 V_1 V_2\rangle$ by
rotation invariance. This is at most
$2\langle U_1 V_1\rangle^2$ by the same opposite-plane
comparison. Reflections eliminate every unmatched
coordinate assignment. Formula (7) writes the auxiliary
field as the positive smearing of the spin field plus an
independent Gaussian with nonnegative covariance. Wick's
rule and expansion preserve the same bounds. This proves
the quadratic estimate. At distinct sites (M8) gives
$G_\phi(x,y)\le C_\varepsilon(x,y)$, and the same diagonal
bound holds.

For the remainder, $\|\nabla_x T_x\|_2=O(1)$ and
$\|\nabla_x(D_x-b^{-2}T_x)\|_2=O(b^{-3})$ entrywise.
Use the Taylor expansion near zero and the bounded fixed
derivatives of the log spin integral away from zero,
together with the uniform local moments. Thus (M8) bounds
the contributions to the entry covariances with at least
one remainder by $C b^{-5} C_\varepsilon(x,y)$. Summing
rows of the resulting form bound gives
$$
  0\le \mathcal E\le
        C\left(b^{-4}\sum_y C_\varepsilon(0,y)^3
                 +b^{-5}\sum_y C_\varepsilon(0,y)^2\right)\,1
                                =O(b^{-4})\,1 .
 \tag{B4}
$$
In four dimensions the sum of squares is $O(\log L)$
by Parseval. The sum of cubes is bounded by Hausdorff–Young
since the Fourier multiplier has uniformly bounded $L^{3/2}$
norm with normalized frequency measure.

### The mean Hessian

Denote $G_*=(\mathcal L+L^{-2})^{-1}$ and $d_L=G_*(0,0)$.
Direct summation gives
$$
              d_L=c_4-\frac{\log L}{8\pi^2 L^2}+O(L^{-2}).
 \tag{B5}
$$
For details first omit the zero mode. The difference
between the massless sum and its integral is $O(L^{-2})$.
Use centred cells of width $2\pi/L$ on the periodic
Brillouin zone. Cells within twice that width of zero
cost $O(L^{-2})$. Elsewhere the second-order term of
the midpoint error is a constant times the Laplacian
of $1/\omega(k)$ times the squared mesh. Its leading
singularity cancels since $|k|^{-2}$ is harmonic off zero
in four dimensions. The remaining Laplacian is
$O(|k|^{-2})$ by the expansion of the sine dispersion.
Fourth derivatives are $O(|k|^{-6})$, giving another
$O(L^{-2})$ after summing the fourth-order remainder.
Odd terms integrate to zero. The change to mass $1/L$
subtracts $L^{-2}$ times the normalized nonzero-mode sum
of $1/[\omega(k)(\omega(k)+L^{-2})]$. The latter equals
$(8\pi^2)^{-1}\log L+O(1)$ by comparison with the
radial integral, since the quartic dispersion error and
the cell errors after a first derivative cost $O(1)$.
The omitted massive zero mode contributes $L^{-2}$.

The local covariance is $d_L+O(L^{-2})$. Indeed (A3)
and the mean Hessian upper bound of Appendix A bracket
the inverse covariance between $\mathcal L+L^{-2}$
with errors of order $L^{-3}\log L$ in the squared mass.
Taking diagonal elements of the bounding resolvents
costs at most an additional factor $C\log L$ by the
sum of squares. For fourth moments at one site, integration
by parts against the reference operator gives for a cubic
coordinate monomial $F_x$
$$
 \langle\phi_x^i F_x\rangle=d_L\langle\partial_i F_x\rangle
      +\sum_y G_*(x,y)
       \left\langle\left(L^{-2}\phi_y^i-
                           \partial_i v_b(\phi_y)\right)F_x\right\rangle .
$$
The second term is $O(L^{-2}\log L)$ by (M8), since the
first factor is centred by symmetry and its gradient
has $L^2$ norm $O(L^{-2})$. In particular
$\langle|\phi_x|^4\rangle=24c_4^2+O(L^{-2}\log L)$.
Now (5) through degree six and rotation invariance give
$$
   \langle D_x\rangle
      =\left( \frac{d_L}{b^2}
                      -\frac{2c_4^2}{b^3}+O(L^{-4})\right)1_4 .
$$
The degree-six coefficient follows from
$\nabla^2(|y|^6)/144=(|y|^4\,1_4+4|y|^2 yy^T)/24$.
The remaining terms are controlled by the local sixth
moment. Equations (B3)–(B5) prove (B1). Finally use
$\widehat G_X=(1+b\omega)^2\widehat G_\phi-b(1+b\omega)$
from (M12) at zero and the first momentum. Expanding their
ratio gives (B2). $\square$


### Numerical tests of the finite-cutoff terms

The script `checks.py` computes
$c_D=\int_0^\infty[e^{-2t}I_0(2t)]^D\,dt$ and separately
the finite sine sums of (A4). It gives $c_3=0.2527310099$
and $c_4=0.1549333902$. For the four-dimensional cube
with $R=8,32,128$ and $b=R^2$, the corresponding diagonal
readings are $0.15323285$, $0.15479260$ and $0.15492245$.
An independent two-site test at nine settings compares
the spin integral, using the single relative angle, to
radial integration of (3) after angular averaging. The
largest difference in the two covariance matrices of
(M12) is below $10^{-12}$.

On four-dimensional tori, `mass.py` uses independent draws
from the free Gaussian with covariance $G_*$, correcting
each by the exact likelihood ratio
$$
      w=\exp\sum_x\left(\frac{|\phi_x|^2}{2L^2}
                                     -v_b(\phi_x)\right).
$$
We record the log weight and the intensities at zero and
the first axis frequencies, averaged over components
and equivalent axes. Divide each intensity by its Gaussian
proposal expectation, giving a random variable $U$ with
known unweighted mean one. Use the variance-reduced estimate
$\overline{wU}/\overline w-(\overline U-1)$, undo the
division, and transform to the original spin using (M12).
This is a numerical integration of the spin law and has no
truncation of $v_b$. The archive also permits the estimate
without the control variate. Standard errors are from a
delete-one-group jackknife with 32 equal groups. The
weight-only effective count divided by sample size exceeds
0.98 at all settings.

For comparison use one trial Gaussian with lattice squared
mass $s$ satisfying
$$
   s=\tfrac14\mathbb E_s\operatorname{tr} D_x
       =\frac1b\mathbb E_s
        \left(\frac{I_2(2|\phi_x|/\sqrt b)}
                         {I_1(2|\phi_x|/\sqrt b)}\right)^2 .
$$
Here the trial covariance is $(\mathcal L+s)^{-1}$.
The second equality follows from the trace of the tilted
single-spin covariance and the exact fixed spin length.
The right side decreases continuously from $1/b$ to
zero with $s$, so the root is unique. Use it in the
Gaussian propagator and apply the **same** transformation
to $X$. This approximation omits the fluctuation term in
(B3) and replaces the onsite law. It has no fitted
parameter. It was compared to the first three sizes before
recording the predictions $1.27777$ and $1.21402$ for
the last two masses.

| $L$ | Samples | $a^2\chi_X$ | Trial | $m_{2,X}$ | Trial |
|---:|---:|---:|---:|---:|---:|
| 8 | 4096 | $0.96920(148)$ | 0.96777 | $1.71487(177)$ | 1.71445 |
| 12 | 4096 | $0.99603(131)$ | 0.99483 | $1.50813(138)$ | 1.50911 |
| 16 | 4096 | $1.00334(130)$ | 1.00300 | $1.39765(110)$ | 1.39748 |
| 24 | 2048 | $1.00741(155)$ | 1.00680 | $1.27800(114)$ | 1.27777 |
| 32 | 1024 | $1.00267(240)$ | 1.00692 | $1.21564(152)$ | 1.21402 |

![The spin readings (dots), the trial Gaussian transformed to the same observables (squares), and the displayed terms of (B2) (dashed). The diamond is the proved limit.](mass.png)

At the simulated sizes the trial propagator predicts the
two-point readings better than dropping the $O(L^{-2})$
terms in (B2). In particular the susceptibility still
has appreciable finite terms of that order. These data
cannot isolate the logarithmic coefficient, which was
obtained above by the inverse-covariance calculation.
A close fit to a two-point function alone would also
leave the higher moments undecided.

## Appendix C. Other numbers of pion coordinates

**Theorem 6.** Replace $S^3$ by $S^{N-1}$ with any fixed
$N\ge2$ and set $s=\sqrt N\,n$. Theorems 1 and 2, the
matched conclusion of Corollary 2.1 and the larger window
of Theorem 5 hold with the same $c_D$. The construction
and clustering results of Theorems 3 and 4 also hold
with the changes in (C2) below. We make no general
$N$ assertion here about the equality of pion and full
gaps at an interacting point, or about the subleading
coefficients of Appendix B.

For example, $N=2$ has one angle and $N=4$ the usual
three pion coordinates. With $N=6$ the sphere is the
$SU(4)/Sp(4)$ target of the two-colour doublet breaking
pattern. Its five transverse coordinates include the
diquark pair in the real basis of the
[two-colour comparison](https://github.com/arivero/piongap/blob/96d39f034acf81c2f7fc9d77461a78e71b0b755d/models/su2_nf2_4d_wilson/fiveplet.md).
No spontaneous breaking in two dimensions is being assumed.
The target-space identification in four dimensions does
not supply a quantized Wess–Zumino term, the gauge charges
or the short-distance quark correlations.

### The direct construction

Use
$$
   W_N(\sqrt N r)=\sum_{k\ge0}\frac{(N r^2/4)^k}{k!(N/2)_k},
   \quad
   v_N(z)=\tfrac12|z|^2-\log W_N(\sqrt N|z|)
        =\frac{|z|^4}{4(N+2)}+O(|z|^6) ,
 \tag{C1}
$$
where $(x)_k$ is the rising factorial. This is the
one-coordinate spherical integral by the beta integral.
All the one-site convexity bounds follow as before,
using $N/[4(k+N/2)]$ in the derivative ratio and zeros
of $J_{N/2-1}$ in the product formula. In (M4) the
quadratic matrix is divided by $N+2$ in place of six.
A centred Gaussian of covariance $c\,1_N$ averages that
matrix to $c\,1_N$ for every $N$. The proofs of the
local lower bound and both covariance comparisons therefore
apply with constants depending on $N$. The factor four
in the susceptibility normalization of (10)
becomes $N$, with $\sqrt N$ in the mean.

For $D=2$ replace (11)–(12) by
$$
 \begin{split}
 W_c(z)&=|z|^4-2(N+2)c |z|^2+N(N+2)c^2,\\
 b&=\frac1{a\sqrt{4(N+2)\lambda}},\qquad
                   m_a^2=m^2-4(N+2)\lambda c_a .
 \end{split}
 \tag{C2}
$$
The Wick variance coefficient becomes $8N(N+2)$ and
the local lower bound for $W_c$ is $-2(N+2)c^2$.
All the Gaussian inequalities and the expansion use only
a fixed finite number of components. The single-transverse
response (17) is unchanged. This proves the claimed direct
limits.

### The matching argument without an assumption about longitudinal susceptibility

The inverse calculation in the main text used the
four-component inequality $0\le L_X\le G_X$. Here is an
alternative for (M10). Denote the number of sites by $V$
and the site average by an overbar. The Ward identity
applied to $X_x^0 X_x^1$ gives
$$
       \langle (X_x^0)^2-(X_x^1)^2\rangle
             =t\sum_y\langle X_x^0 X_x^1 X_y^1\rangle
                         \le\sqrt{Nb}\,M_X .
 \tag{C3}
$$
Indeed, condition on everything except the signs of
component one. They form a zero-field ferromagnetic Ising
model, so each conditional transverse pair mean is
nonnegative, and $X_x^0\le\sqrt{Nb}$. The same argument
applied to $\bar X^0\bar X^1$ gives the same upper bound
on the difference of the two uncentred squared averages.
In particular
$$
    b\le\langle (X_x^1)^2\rangle+\sqrt{b/N}\,M_X
       \le \chi_X+\sqrt{b/N}\,M_X,\qquad
    \langle(\bar X^0)^2\rangle
                 \le\chi_X/V+\sqrt{Nb}\,M_X .
 \tag{C4}
$$
By (M10), $\chi_X\ge b/2$ for all sufficiently small
$a$. For $q>1$ the first exclusion of
$K\gg a^2+b^{-2}$ uses (9) in every component and only
this lower bound in (M12). Thus $q\to1$ on that side.
For $q\le1$ the nonzero-frequency argument applies
unchanged to $G_X$. Hence in either case
$\chi_X=O(a^{-2})$, $M_X=O(a^{(D-2)/2})$.
For $q\le1$ apply (M13) to the first inequality of
(C4) in place of (M15). It follows that
$$
   q\to1,\qquad
   \max(0,-K)\le
      C\left(b^{-2}+a^{(D-2)/2} b^{-3/2}\right)
                 =O(b^{-2}+a^2) .
$$
For the last equality split according to $ab\le1$ or
$ab>1$ and use $D\ge3$.

It remains to bound the longitudinal zero mode of the
auxiliary field. It suffices to show
$$
                     \mathbb E|\bar\phi|^2=o(a^2 b^2) .
 \tag{C5}
$$
Indeed then (M13) for nonzero frequencies, with the
cell error of Appendix A and the global Hessian bound
after (M15), gives
$\mathbb E D_x\le(c_D/b^2+o(a^2))\,1_N$.
All the remaining steps forcing the effective mass were
component-independent.

If $ab\to\infty$, (C5) follows from (C4) and (7)
directly. The largest extra term divided by $a^2 b^2$
is $O(a^{(D-3)/2}(ab)^{-3/2})$. We treat now subsequences
with $ab$ bounded. On them $|K|b^2$ stays bounded.
Also $b^2 |j_x|\le C$, since $t\le C a^{D/2}/\sqrt b$,
and $b^2/V\le C$.

Put $r=\bar\phi$ and $\psi_x=\phi_x-r$. Every fixed
moment of $\psi_x$ is bounded independently of the cutoff.
In fact the Gaussian domination argument for (M13) before
differentiation gives
$$
       \log\langle e^{(\phi,f)}\rangle
                      \le\tfrac12(f,\mathcal L^{-1}f)
                                \qquad (\bar f=0).
$$
Take the shift $d=-\mathcal L^{-1}f$ in the gradient cost.
For a coordinate at a site minus its average the right
side is bounded by the massless sum without its zero mode.

We claim $\mathbb E|r|^6\le C$. Differentiate the density
of (4) along common translations of all sites with test
$|r|^4r$. The gradient cost cancels. Multiplying by
$b^2/V$ gives
$$
 \mathbb E |r|^4 r\cdot
   \left(b^2 K r+b^2 V^{-1}\sum_x\nabla v_b(r+\psi_x)
                         -b^2 j_x\right)
                    =(N+4)b^2 V^{-1}\mathbb E|r|^4 .
$$
Here $j_x$ is constant and $v_b$ uses (C1). The radial
derivative estimates of (M4) imply
$$
       b^2 r\cdot\nabla v_b(r+y)
          \ge c |r|^2\min(|r|^2,b)-C|y|^4 .
$$
For $|y|\le|r|/2$ use the positive angle and the lower
radial bound. Otherwise use the global cubic upper
bound and $|r|\le2|y|$. The left side of the integrated
identity therefore controls
$\mathbb E |r|^6\min(|r|^2,b)$ up to terms bounded by
$C\mathbb E(1+|r|^6)$ and
$C\mathbb E |r|^4 V^{-1}\sum_x|\psi_x|^4$.
Young's inequality bounds the last term by
$C\mathbb E|r|^6+C'$ using the twelfth moments of
$\psi_x$. For sufficiently large fixed $|r|$ threshold
and then large $b$ the coefficient $\min(|r|^2,b)$
absorbs those sixth moments outside the threshold.
This proves the claim.

Finally $\mathbb E|r|=O(a^{(D-2)/2})$. For transverse
components use $\chi_X/V$ and (7). For the longitudinal
spin average, when $F>0$ the two signs at fixed absolute
average are weighted by $\exp(\pm t V|\bar X^0|)$.
It follows that
$\mathbb E|\bar X^0|\le M_X+C/(tV)$.
Since $tV M_X=F^2m^2\ell^D$ stays bounded below, this
is $O(M_X)$. At $F=0$ rotation symmetry suffices.
The deterministic shift and Gaussian fluctuation in
the averaged version of (7) are at most $C M_X$ and
$C\sqrt{b/V}$ in first absolute moment. Interpolation
between the first and sixth moments proves
$$
        \mathbb E|r|^2
               \le (\mathbb E|r|)^{4/5}(\mathbb E|r|^6)^{1/5}
                  =O(a^{2(D-2)/5})=o(a^2 b^2)
$$
by (A1), including $D=3$. This proves (C5) and
Theorem 6. $\square$
