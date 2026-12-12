---
title: "What changes in the fourth spacetime dimension?"
subtitle: "Spin, a separated pseudoscalar measurement and the threshold for binding"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

We distinguish three effects of adding a third spatial direction.
For two equal Wilson flavours, a third spin matrix breaks the
selection rule that can hide states from pion products. Keeping
the same one-particle matrix size, the generated Lie algebra on
a test graph changes from dimension 528 to 1023 for arbitrarily
small nonzero third spin hopping. Yet an orientation signal on a
single lattice cell need not survive the continuum limit. At
zero mass a normalized five-field correlation of free Wilson
quarks falls as $9(a/r)^3/64$ at fixed physical separation $r$.
Finally a diquark channel binding a pair in a plane loses that
bound state at a **finite** interplane hopping ratio in the
leading strong-electric theory. We enclose that ratio between
$0.2657453400$ and $0.2657453401$. The last transition takes
place above a gapped vacuum.

## 1. Three comparisons and their limits

The calculations have different microscopic assumptions. We vary
one feature in each. The first is a statement about what operators
can be constructed. The second compares an all-scale continuum
theory to a particular regulator. The third is a statement about
the bottom of a two-particle spectrum.

| Question | What is held fixed? | What is varied? |
|---|---|---|
| Can pion products recover directed quark hops? | Two equal Wilson flavours, all four sites of a star and the common on-site term | Coefficient of the third spin matrix |
| Does the signed measurement have a nonzero continuum limit? | A physical simplex in four dimensions, its shape and the free pole mass | Number of lattice steps per edge |
| Does a pair remain bound? | The two-colour electric model and its in-plane hopping | Interplane hopping, including both the kinetic and contact terms |

![Left, the separated free-field measurement. Dotted lines indicate the two positive-mass continuum results. Right, the leading two-colour binding test. Binding requires an eigenvalue above one.](dimension.png)

All lengths and masses below use $\hbar=c=1$. The free measurement
has no dynamical links. The electric Hamiltonian has no Dirac sea.
Neither is a simulation of four-dimensional continuum QCD.

## 2. A spin test independent of the number of sites

Use the [spatial Wilson conventions and pion algebra](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/pion-algebra/paper.md#3-from-local-pions-to-oriented-links).
At each vertex the spin-flavour space is
$\mathbb C^2_\rho\otimes\mathbb C^2_f\otimes\mathbb C^2_s$.
The triplet matrices are $\rho_3\tau_a$, the on-site matrix
is $3\rho_1$, and the axes are
$s_1=\sigma_1,s_2=\sigma_3,s_3=\sigma_2$.
Take a star with centre 0 and three different leaves.
The directed matrices in the one-particle Hamiltonian are
$$
     -\rho_1-i\,v_j\rho_2 s_j,\qquad v=(1,1,\eta)
     \tag{1}
$$
on the three edges, with adjoints on the return edges.
Tree gauge removes all links from this test. The scalar Wilson
hop is retained even on the last edge when $\eta=0$.
This comparison holds the graph connected and changes only
one spin coupling. At zero this is not literal dimensional
reduction.

For $J=\rho_3\otimes i\tau_2$ put $\theta X=J X^T J^{-1}$.
Let $\mathfrak k$ be the ten-dimensional $\theta$-odd base
matrices. On each site the pion brackets give flavour rotations.
A double flavour adjoint action at one end and then the other
isolates the individual incident hopping term from the first
time derivatives. Removing those terms from the first derivatives
and using the nonzero mass gives the on-site $\rho_1$. Thus
one obtains $\mathfrak k$ on the first two factors. This
uses only local pions and their first commutators with the
Hamiltonian.

The endpoint brackets multiply the forward matrix on the
left and right by base matrices with full associative span.
The return block remains its negative $\theta$-transpose on
the base. Since $\rho_1$ and $i\rho_2$ are independent,
one may project onto either coefficient separately. A bracket
with the return hop then produces at the centre
$\mathfrak k\otimes v_j s_j$. In detail, choose two base matrices
$X,Y$ with $YX=0$. The centre contributes
$(XY-\theta(XY))\otimes v_js_j$ and the leaf contributes zero.
The resulting base span is $\mathfrak k$, since the products
$XY$ so obtained span the traceless matrices.

The distinguishing identity is
$$
       [X\otimes s_i,Y\otimes s_j]=\{X,Y\}\otimes s_i s_j
                  \qquad(i\ne j).
 \tag{2}
$$
The base anticommutators span the six $\theta$-even matrices.
For example (up to nonzero factors) take the identity,
$\rho_2,\rho_3,\rho_1\tau_a$. At $\eta=0$ the two real
symmetric axes provide the odd base on their own axes,
but the even base only on the remaining antisymmetric axis.
The whole star preserves the bilinear form with matrix
$J\otimes1_s$ at each site. This bounds the Lie rank by
$32\cdot33/2=528$. At $\eta\ne0$, every Pauli matrix is
also a product of the other two up to phase. Both base
parities then occur on every axis. Same-axis brackets complete
the centre's $\mathfrak{sl}_8$.

For clarity about the leaves, a traceless diagonal on the
centre with entries $(1,\dots,1,-7)$ has disjoint weights on
the two orientations. Polynomial interpolation of its adjoint
action separates them. On the centre there is arbitrary left
multiplication. At the leaf right multiplication by the full
base is available. The spin identity in (1) can be selected
by linear combinations of left and right base operations.
The remaining arbitrary centre spin multiplication gives every
oriented matrix unit. Brackets through the centre therefore
generate $\mathfrak{sl}_{32}$. This argument works for every
$\eta\ne0$ and uses division by $\eta$.

The script `star.py` works over the field of 65537 elements,
with the imaginary unit represented by 256. The ranks are 528
at zero and 1023 at $1/1000,1/4,1$. A nonzero modular minor
lifts to a nonzero characteristic-zero minor. Together with
the upper bounds this also proves saturation at zero. These
are spin and flavour ranks. The reconstruction of physical
gauge degrees of freedom in larger boxes needs the separate
[loop and electric argument](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/pion-algebra/paper.md#4-why-this-sees-glue-as-well-as-mesons).

The jump in rank does not mean a finite transition strength
jumps discontinuously. For a fixed finite word at fixed times
and an isolated pair of simple levels, perturbation in $\eta$
is analytic. An amplitude forbidden at zero is $O(\eta)$ or
smaller. There is also no universal four-dimensional selection
rule independent of the source list. In the lower-dimensional
Wilson comparison, splitting the two masses or adding the
singlet can remove the obstruction without another axis.

## 3. Which part survives removal of the Wilson regulator?

Use the five real fields of the [two-colour correlation test,
Eqs. (2)–(4)](https://github.com/arivero/piongap/blob/96d39f034acf81c2f7fc9d77461a78e71b0b755d/models/su2_nf2_4d_wilson/fiveplet.md).
The first three are conventional pion directions, the last
two are the scalar diquark directions. Use **identity links**
and two free flavours. Fix the orientation by the ordered
Euclidean axes $0,1,2,3$ with
$\gamma_5=\gamma_0\gamma_1\gamma_2\gamma_3$.
Let $x_1=0$ and $x_{2+j}=r e_j$ for $j=0,\ldots,3$.
Our dimensionless measurement is
$$
   R_5=-\frac{\operatorname{Im}\langle
          \Phi_1(x_1)\cdots\Phi_5(x_5)\rangle}
          {\langle\Phi_1(0)\Phi_1(re_0)\rangle^{5/2}} .
 \tag{3}
$$
In the doubled $2+1$ Wilson calculation using just the first
three Euclidean gamma matrices,
$i\gamma_0\gamma_1\gamma_2$ commutes with the propagator and
reverses $\gamma_5$. Every odd loop of $G\gamma_5$ vanishes
on each gauge configuration. In four dimensions this
argument is lost, but its loss need not imply a nonzero
measurement in every physical limit.

### A separated continuum formula

For a continuum displacement $v$ of length $l$ use
$$
  G(v)=s(l)+b(l)\gamma\cdot v,\quad
  s(l)=\frac{m^2 K_1(ml)}{4\pi^2l},\quad
  b(l)=\frac{m^2 K_2(ml)}{4\pi^2 l^2}.
 \tag{4}
$$
This follows by applying $m-\gamma\cdot\partial$ to the
massive scalar Green function. Write $s=s(r)$, $p=r b(r)$,
$s'=s(\sqrt2 r)$, $p'=r b(\sqrt2 r)$. Then
$$
 R_5=
 \frac{48\sqrt2\,[2s p(p')^3+3s' p^2(p')^2]}
      {[8(s^2+p^2)]^{5/2}} .
 \tag{5}
$$
To derive it, take the five oriented successive displacements
$v_i$ of a cycle, summing to zero. Move four of the five
$\gamma_5$ factors to cancel in pairs. Only the trace with four
vector factors and one scalar factor survives. When the scalar
is taken from slot $j$, the spin sign is $(-1)^{j+1}$ and
omitting $v_j$ in the determinant gives the compensating sign
$(-1)^{5-j}$. Thus the spin-colour trace is eight times the
oriented determinant of the first four displacements times
$\sum_i s_i\prod_{j\ne i} b_j$. The permutation of the four
outer vertices changes this determinant by exactly the flavour
sign of the cycle. All 24 routes have the same weight for the
right simplex chosen here. There are two legs of length $r$
and three of length $\sqrt2 r$. The coefficient of the cycle
sum in the imaginary part is $-1/(2\sqrt2)$, proving (5).
In particular the amplitude vanishes for a flat simplex.

For $m>0$ the oriented result is positive. At small $x=mr$,
$s(l)/b(l)\sim m l^2/2$ and $b(l)\sim1/(2\pi^2 l^4)$, so
$$
            R_5=\frac{3}{128}x+O(x^3|\log x|).
            \tag{6}
$$
At zero mass there is no scalar propagator entry and the
free continuum measurement is zero. This also follows from
the chiral transformation $q\mapsto\gamma_5 q$, which reverses
the three pions and leaves the two diquark components fixed
in these conventions. Equivalently, the spin trace has an odd
number of vector factors.
An interacting vacuum that breaks the relevant symmetry
requires its own calculation.

### Keeping a physical simplex fixed

Take the infinite hypercubic Wilson regulator of spacing $a$
with Wilson parameter one. At fixed physical pole mass $m$
choose $a m_0=e^{am}-1$ and put $r=na$. The dimensionless
free propagator in momentum space is
$$
      \frac{W-i\sum_\mu \gamma_\mu\sin k_\mu}
                     {\sum_\mu\sin^2 k_\mu+W^2},
      \qquad W=a m_0+\sum_\mu(1-\cos k_\mu) .
 \tag{7}
$$
Reflection and axis exchange ensure precisely the spin structures
of (5) for lattice axis and two-axis diagonal separations.
An overall normalization of the propagator cancels from (3).

At $m=0$ the scalar part is smooth off $k=0$ and has expansion
$$
     \frac12+\frac18\left(\frac{\sum_\mu k_\mu^4}{k^2}-k^2\right)
           +O(|k|^4) .
$$
The analytic polynomial terms give only contact contributions
to the algebraic asymptotics. More explicitly use a smooth
cutoff near zero. The smooth part of the periodic symbol has
rapidly decreasing Fourier coefficients. The remainder on a
dyadic annulus of radius $\lambda$ has derivatives of order $j$
bounded by $C_j\lambda^{4-j}$ by the analytic quotient after
radial scaling. Its Fourier coefficient at a vector $y$ is
bounded by $C_N\lambda^8(1+\lambda |y|)^{-N}$ by integration
by parts. Summation gives $O(|y|^{-8})$ for $N>8$. To evaluate
the homogeneous leading term one may omit the cutoff away
from the origin, since sufficiently many derivatives of the
difference are integrable at infinity.

At nonzero lattice displacement $y$ the leading scalar Fourier
coefficient is therefore
$$
 \frac18\sum_\mu\partial_\mu^4
              \frac1{4\pi^2|y|^2}
   =\frac{6}{\pi^2 |y|^6}
            \left(2\frac{\sum_\mu y_\mu^4}{|y|^4}-1\right).
 \tag{8}
$$
It is nonzero on the axes and **zero on the diagonals** used in
(5). The vector part gives the continuum leading vector with
error $O(|y|^{-5})$ by the same annular estimate. Thus in
lattice units $s=6/(\pi^2 n^6)+O(n^{-8})$,
$s'=O(n^{-8})$, $p=1/(2\pi^2 n^3)+O(n^{-5})$,
$p'=1/(8\pi^2 n^3)+O(n^{-5})$. Substitution gives
$$
          \boxed{\quad R_5(0,n)=\frac{9}{64\,n^3}+O(n^{-5}).\quad}
          \tag{9}
$$
The fixed-cell value can be nonzero at every cutoff while the
fixed-distance result vanishes. The two statements probe
different short-distance questions.

For a numerical test integrate the momentum in the first
displaced direction exactly. For the other three momenta put
$$
    A=e^{am}+\sum_i(1-\cos k_i),\qquad
    \cosh E=\frac{A^2+1+\sum_i\sin^2 k_i}{2A}.
$$
The integral at separation $n\ge1$ replaces the reciprocal
denominator by $e^{-nE}/(2A\sinh E)$ and the scalar and
longitudinal vector numerators by $A-\cosh E$ and $\sinh E$
respectively. This follows by the Fourier coefficients of
$(\cosh E-\cos k_0)^{-1}$. The diagonal also uses a factor
$\cos(nk_1)$. The transverse spin coefficient there provides
an independent equality check. At fixed $x=mr>0$ the change
of variable $k_i=p_i/n$ gives the continuum values after the
common $n^3$ field rescaling. Indeed $nE\to\sqrt{x^2+p^2}$,
$E\ge c|k|$ on the spatial zone for large $n$, and both ratios
of numerators to $\sinh E$ stay bounded. These facts give
integrable domination after rescaling.

| $n$ | $R_5$ at $m=0$ | $n^3 R_5$ at $m=0$ | $R_5$ at $mr=0.1$ | $R_5$ at $mr=1$ |
|---:|---:|---:|---:|---:|
| 1 | 0.00674117 | 0.006741 | 0.006839 | 0.002387 |
| 4 | 0.00075866 | 0.048555 | 0.001015 | 0.000965 |
| 8 | 0.00036882 | 0.188837 | 0.001594 | 0.003680 |
| 16 | 0.00003734 | 0.152925 | 0.002032 | 0.005960 |
| 32 | 0.00000437 | 0.143106 | 0.002204 | 0.006590 |
| 64 | 0.00000054 | 0.141225 | 0.002252 | 0.006753 |
| Limit | 0 | 0.140625 | 0.002269 | 0.006808 |

The script `spacing.py` checks two spatial quadratures and
contracts all 24 spin traces independently for selected rows.
The older gauge measurement used a positive bare mass, finite
periods and fluctuating links. Its one-cell amplitude establishes
a signed finite-geometry effect. Equation (9) is a control for
interpreting it, and makes no subtraction prescription for
those interacting data.

## 4. A different change at finite interplane hopping

Consider the [electric two-pair calculation](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/two-pion-energy/paper.md)
with $SU(2)$ colour and no magnetic term. Use two flavours,
net quark number zero and maximal isospin component two for
four occupied modes. There is one orbital per colour and flavour
for quarks and another for antiquarks. The theory conserves
these particle counts. Each quark or antiquark costs $m>0$,
a fundamental excited link costs $F>0$, and the in-plane
hopping is $t$. Now set $|t_\perp|=\eta|t|$ with $0\le\eta\le1$.
This time both constituents can move between planes only at
$\eta>0$. Define $w=\eta^2$, $Z=4+2w$ and $J=2t^2/F$.

A two-step path out of zero flux and back must use the same
edge twice. Hence the entire bond matrix, including the
diquark transitions and diagonal terms, is multiplied by $w$
on the third axis. The leading shift from twice the one-pair
minimum, in units $2J$ at zero total momentum, has attractive
relative operator
$$
    H_w=D L_w D-\tfrac Z2 P_0-\tfrac12(P_h+w P_v),
    \quad D=1+(\sqrt{3/2}-1)P_0 .
 \tag{10}
$$
Here $L_w$ has Fourier symbol
$4+2w-2\cos k_1-2\cos k_2-2w\cos k_3$, $P_0$ projects onto
the origin and $P_h,P_v$ onto its four horizontal and two
vertical neighbours. The other channels are nonnegative as
in the isotropic calculation. This form uses the actual
enhancement $\sqrt{3/2}$ at coincidence. Omitting the diquark
pair would instead suppress that hop and give repulsion.

Set $\chi=D\psi$. The sign of (10) is the sign of
$$
        L_w-W_w,\qquad
        W_w=\tfrac Z3 P_0+\tfrac12 P_h+\tfrac w2 P_v .
$$
For $w>0$ the zero-energy Green integral at fixed displacement
is finite. By the finite-rank variational test there is a
negative eigenvalue precisely if
$$
       \rho(w)=\|W_w^{1/2}L_w^{-1}W_w^{1/2}\|>1 .
       \tag{11}
$$
Indeed first replace $L_w$ by $L_w+b$ with $b>0$. A trial
with negative expectation for $L_w+b-W_w$ exists exactly
when the corresponding norm exceeds one. Take the monotone
limit $b\downarrow0$ on the finite support. The positive
Green kernel follows from the connected random walk. The
largest eigenvector is positive and constant on each of
the three neighbour classes by symmetry, so the test has size
three. The lowest energy over total momenta is at zero because
taking absolute values removes hopping phases and can only
lower the leading relative form.

### A unique critical ratio

For $w=0$ a planar bound state exists by the divergent
two-dimensional return integral. A finite-support approximation
of its wavefunction gives a negative test also for small
positive $w$. At $w=1$ the cubic calculation gives $\rho(1)<1$,
with largest eigenvalue approximately $0.62622048$. Equivalently
the isotropic Green function $g_3$ satisfies $6g_3<2$.
The [rational return bound](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/two-pion-energy/paper.md#5-dimension-and-binding-at-leading-order)
proves that strict inequality. Continuity for $w>0$ follows
by domination of the Green integrand on compact positive
parameter intervals.

The form $L_w-W_w$ is affine in $w$. If it is nonnegative
at $w_0<1$, interpolation with $w=1$ makes it bounded below by
a positive multiple of $L_w$ for every $w\in(w_0,1]$.
Indeed $L_1\ge L_w$ and the isotropic margin is strict.
Consequently the critical value is unique without any need
to posit monotonicity of the eigenvalues of a discretized
kernel. At this value the zero-energy state is a threshold
resonance. The Green solution has a source with nonzero sum
by positivity. Its Fourier transform behaves as a nonzero
constant divided by the quadratic lattice symbol near zero
and is not in $L^2$ in three spatial dimensions.

For each fixed $\eta$ strictly to either side the sign
classification persists at sufficiently small nonzero $|t|/F$.
The projection expansion and connected-support estimates of
[Sections 6–7 of the two-pair analysis](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/two-pion-energy/paper.md#6-controlling-all-higher-hops-at-fixed-hopping)
apply with no increase of the hopping norm because $\eta\le1$.
In the binding region use the strictly negative trial.
On the other side the leading form controls the weighted
kinetic energy of $\chi$ with positive margin. At fixed $w>0$
this controls the unweighted energy, and in relative coordinates
$|\chi(0)|^2\le g_w(0)\langle\chi,L_w\chi\rangle$ by Fourier
Cauchy–Schwarz. For the two-body form at general total momentum
the same estimate follows by applying the one-coordinate bound
at fixed first site and summing. The zero-momentum form
bound for $W_w$ holds at every total momentum by taking
absolute values in the hopping form. The remainder bounded
by a small multiple of kinetic plus contact energy can therefore
be absorbed. On the nonnegative hard-core and antisymmetric
channels it is absorbed by their kinetic bounds. Separated
wave packets attain the threshold. This does not assert a
uniform hopping bound as $\eta$ approaches the critical ratio.

### A rational enclosure

Let $f=2(\cos k_1+\cos k_2)$, $b=2\cos k_3$ and
$H=Z-w b$. Use normalized zone averages. In the unnormalized
basis $1,f,b$ let $G$ be the Gram matrix with weight
$1/(H-f)$. Test positivity of
$$
                 \operatorname{diag}(3/Z,8,4/w)-G .
                 \tag{12}
$$
This is (11) in the invariant subspace. The squared norms of
the last two basis functions in counting space are four and
two. Define $I_j=\langle b^j/(H-f)\rangle$ for $0\le j\le2$.
Then
$$
 \begin{split}
 G_{00}&=I_0,\qquad G_{02}=I_1,\qquad G_{22}=I_2,\\
 G_{01}&=ZI_0-w I_1-1,\qquad
 G_{12}=ZI_1-w I_2,\\
 G_{11}&=Z^2I_0-2Zw I_1+w^2I_2-Z .
 \end{split}
$$

To compute the moments put $s=\sin^2(k_3/2)$ and $x=ws$.
Then $H=4(1+x)$. The two in-plane integrals give
$2\mathbf K(4/H)/(\pi H)$ in the modulus convention.
One verification is to expand in $f/H$. The planar
$2j$-step closed-walk count is $\binom{2j}{j}^2$, giving
the complete elliptic integral series. The
[complementary expansion of $\mathbf K$](https://dlmf.nist.gov/19.12)
at $q=1-16/H^2=x(2+x)/(1+x)^2$ gives the result as
$$
      \frac{A(x)\log(4/\sqrt{2x})+B(x)}{2\pi} ,
$$
where $A$ is the sum of
$\binom{2j}{j}^2 q^j/[16^j(1+x)]$ and $B$ uses each such
term multiplied by
$\log(1+x)-\tfrac12\log(1+x/2)-2(H_{2j}-H_j)$,
with $H_j$ harmonic numbers. On $|x|=1/5$ one has
$|q|\le11/16$, $|A|\le4$, $|B|\le16$ by geometric and
logarithmic series estimates. For $1/16\le w\le2/25$ use
Taylor coefficients through degree 44 in $x$ and integrate
each term by
$$
 \langle s^j\rangle=\binom{2j}{j}/4^j,\qquad
 \langle -s^j\log s/2\rangle
       =\langle s^j\rangle(\log 2-H_{2j}+H_j).
$$
These follow by the beta integral and its derivative.
The Cauchy tail before division by $2\pi$ for each of the
three averages with weight $1,s,s^2$ is at most
$32(5w)^{45}/(1-5w)$, since the log term averages to
$\tfrac12\log(32/w)<4$. Convert by $b=2-4s$.

The script `binding.py` uses rational intervals, a Machin
formula for $\pi$ and a positive inverse hyperbolic tangent
series for the logarithm. The first two leading minors in
(12) exceed 0.24 and 0.007 at both endpoints below. The third
is less than $-5.24\times10^{-9}$ at the lower end and greater
than $3.93\times10^{-8}$ at the upper end. Hence the leading
critical hopping ratio is enclosed by
$$
                 0.2657453400 < \eta_c < 0.2657453401 .
 \tag{13}
$$
A separate numerical integration of the anisotropic heat
kernel gives $\rho=1.00000888$ at $0.26574$ and $0.99999225$
at $0.26575$. The last digits in (13) refer to the **leading**
operator (10). Higher hops may move the crossing.

## 5. What can be transferred?

The spin algebra in (2) is sensitive to any independent third
axis. The separated correlation in (9) also tests the ultraviolet
realization of chiral symmetry. The finite threshold in (13)
comes from the return probability of relative motion. These
effects are distinct. For the electric comparisons the full
vacuum gap stays at least $\min(F,2(m-6|t|))$ for small hopping,
including at zero interplane hopping. Its positivity decides
none of the three tests. A claim about ultraviolet consistency
of an independent pion action needs its own continuum limit
and field dictionary.
