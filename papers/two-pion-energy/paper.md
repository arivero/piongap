---
title: "When a diquark channel reverses the two-pion energy shift"
subtitle: "A quark to boson map in one, two and three spatial dimensions"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

We construct a pion Hamiltonian for the maximal-isospin one- and
two-pair bands of a number-conserving electric lattice gauge theory.
At weak hopping the band map is unitary at every volume, and
the second-order interaction has a relative error bound uniform
in the side length for fundamental $SU(c)$ with $c\ge3$ and for
$U(c)$ with $c\ge1$. The two-pion energy lies strictly above twice
the one-pion minimum in each finite periodic box.

For $SU(2)$ the same pion space omits a diquark and an antidiquark
at separated sites. Including them reverses the sign of the shift. On a single bond
a tunable central electric cost restores repulsion at a calculable
threshold while the vacuum remains gapped.
At sufficiently small fixed nonzero hopping a bound pair survives
in one and two spatial dimensions. On the cubic lattice the negative
shift instead vanishes as inverse volume and there is no state below
the two-particle threshold in infinite space. All these models have
a positive vacuum gap. The distinguishing scale for the pion
description is the separation from states omitted in the chosen
charge sector.

## 1. Models and claims

We ask for a pion description that predicts an **interaction**
from quark matrix elements. The observable is
$$
     \delta E(L)=E_2(L)-2E_1(L)
$$
where $E_p$ is the lowest energy above the empty vacuum at net
quark number zero and $I_3=p$. The model specializes the
[strong-electric Hamiltonian in Sections 4–5 of the spectral
comparison](https://github.com/arivero/piongap/blob/570766b9b695eecb6f80cbf4f66243b588814cbd/spectral-matching.md).
The relation of strong-coupling gauge dynamics to antiferromagnets
is old. See [Drell, Weinstein and Yankielowicz](https://doi.org/10.1103/PhysRevD.14.1627),
[the colour-rank distinction of Langmann and Semenoff](https://doi.org/10.1016/0370-2693%2892%2991088-Q)
and [Bringoltz and Svetitsky](https://arxiv.org/abs/hep-lat/0209005).
Our calculation concerns the two mobile particles, the exact
band, its errors as the box grows, and the change in binding
when the extra colour contractions are allowed.

Let $\Lambda=(\mathbb Z/L\mathbb Z)^d$, $L\ge4$ even, with
$V=L^d$ sites and degree $z=2d$, $d=1,2,3$. Lengths are in fixed
lattice units. Use independent Haar links in the defining
representation of $SU(c)$ or $U(c)$, and impose local Gauss
invariance without external sources. Each site has one orbital
per colour and flavour for quarks and another for antiquarks.
Take two equal-mass flavours. Write
$$
 \begin{split}
 H&=mN+F\sum_e D_e+tT,\\
 T&=-\sum_{\langle xy\rangle,f}
      (q_{xf}^\dagger U_{xy}q_{yf}
       +\bar q_{xf}^\dagger\overline U_{xy}\bar q_{yf}
       +{\rm h.c.}) .
 \end{split}                                                     \tag{1}
$$
Here $\bar q$ is an independent antiquark annihilator and $N$
counts both species positively. The empty state with constant
link function has energy zero. The parameters $m$ and $F$ are positive and $t$ is real.
The electric Casimir $D_e$ is normalized to one on the fundamental
and its conjugate, with least nonzero eigenvalue one. This
normalization is important when comparing groups.

For clarity, in a trace metric the unscaled $U(c)$ Casimir of
a decreasing integral highest weight $\lambda$ is
$\sum_i\lambda_i(\lambda_i+c+1-2i)$. Apply $\sum_{ij}E_{ij}E_{ji}$
to the highest vector and commute the raising operators to the
right to get this formula. For $SU(c)$ remove
$(\sum_i\lambda_i)^2/c$ and choose $\lambda_c=0$.
A column of height $j$ costs $j(c+1-j)$ in the first case
and $j(c-j)(c+1)/c$ in the second. Cross terms of columns are
nonnegative. For $U(c)$ separate positive entries from the
reflected negative entries, which contribute additively. This
gives the claimed minimum after division by the fundamental cost.

The orbital and its antiparticle may be assigned opposite intrinsic
reflection parities. The local negative-parity isovector in this
model has a highest component
$$
              M_x^\dagger=\sum_a q_{xa,u}^\dagger
                                      \bar q_{xa,d}^\dagger .
$$
We call it a pion. There is no Dirac sea, relativistic spin,
pair creation or magnetic plaquette. This is a controlled model
of a composite pion, with no premise of chiral symmetry breaking.
The results below do not compute physical QCD scattering lengths.

### Results

For fixed $m,F,c$ and sufficiently small nonzero $|t|$ the following
statements hold. The hopping bound can be taken independently of
$L$. Write $J=2t^2/F$.

| Gauge group | Two-pair space at zero flux | Sign of $\delta E(L)$ | Below threshold at infinite volume |
|---|---|---|---|
| $U(1)$ | Two pions at distinct sites | Positive | No |
| $U(c)$, $c\ge2$ | Two pions, coincidences allowed | Positive | No |
| $SU(c)$, $c\ge3$ | Two pions, coincidences allowed | Positive | No |
| $SU(2)$ | Two pions and separated diquark pairs | Negative | Yes for $d=1,2$. No for $d=3$ |

In the first three rows the coefficient of $\delta E(L)/(2J)$
at $t=0$ is a positive number $\lambda_c(L)$. We obtain
$$
 \delta E(L)=2J\lambda_c(L)\big(1+O_{c,d}((t/F)^2)\big)
 \quad\text{uniformly in }L,\qquad
 \lambda_c(L)\sim
 \begin{cases}
  \pi^2/L^2,&d=1,\\
  2\pi/(L^2\log L),&d=2,\\
  [V(g_3+(c/2-1)/6)]^{-1},&d=3 .
 \end{cases}                                                     \tag{2}
$$
The cubic lattice Green function $g_3$ is defined in Section 5.
For $SU(2)$ the corresponding leading coefficient is
$\lambda_{-2}(L)<0$. The negative index labels a coupled channel.
In infinite volume its limits for $d=1,2$ are approximately
$-0.3423292192$ and $-0.0649608552$. In $d=3$ the exact shift
is negative of order $J/V$ even at fixed sufficiently small
hopping. A bare $O(t^4)$ energy error uniform in volume would
be too large to decide this statement. Section 6 controls the
error relative to kinetic and contact terms.

![The bond crossing in (10a) and the attractive root of (14). The right panel uses spatial dimension. The first two curves approach nonzero binding in units of $2J$.](crossing-and-binding.png)

## 2. A unitary map before the expansion

The number-$n$ hopping norm is at most $nz$ by pointwise
unitarity of the links and second quantization. In the sector
of $E_p$, $p=1,2$, the minimal occupation $N=2p$ consists of
$p$ quarks $u$ and $p$ antiquarks $\bar d$. Every other occupation
costs at least $2(p+1)(m-z|t|)$. For definiteness impose
$$
             z|t|<m/6,\qquad 16z|t|<F .
             \tag{3}
$$
The whole band below $2pm+\min(m,F/2)$ in this sector is the
deformation of the zero-flux space at $N=2p$. Indeed the first
hop out of any zero-flux state changes a constant link function
to a fundamental or conjugate matrix element. The compression of
$T$ to zero flux vanishes, and the complement at $N=2p$ costs
at least $2pm+F-2pz|t|$. Min–max gives the count. Independently
the global vacuum is unique and the whole physical excitation
gap is at least $\min(F,2(m-z|t|))$. One fundamental alone is
excluded by a constant central gauge transformation.

### State count

At zero flux Gauss's law acts separately on every site. At a site
with $i$ quarks and $j$ antiquarks the colour modules are exterior
powers. For $U(c)$ we must have $i=j$, and for $SU(c)$ we need
$i-j=0$ modulo $c$. At $i=j$ the singlet is unique by irreducibility
of $\bigwedge^i\mathbb C^c$. Its normalized vector is
$$
             |i\rangle_x=\frac{(M_x^\dagger)^i}
                          {i!\sqrt{\binom ci}}|0\rangle_x,
             \qquad 0\le i\le c .
             \tag{4}
$$
Expansion over $i$ distinct colours proves the normalization.
For $SU(c)$ with $p<c$ there are no other local possibilities.
Consequently the multiplicity is $V$ for $p=1$ and
$V(V+1)/2$ for $p=2,c\ge2$ in the pion-only cases. For $U(1)$
there are $\binom V2$ two-pion states. Isospin rotations supply
the descendants of these highest weights. This count does not
cover the lower isospins at the same occupation.

For $SU(2)$ at $p=2$, two quarks can instead occupy one site
and two antiquarks another. The extra count is $V(V-1)$. At
coincidence the product of those determinants is already (4).
Thus the additional particles in this sector form a pair with
zero total baryon number. They cannot be removed by demanding
net neutrality. Gauging the central phase as in $U(2)$ prevents
their separation at zero flux.

### Exact Hamiltonian and sources

Identify the boson basis, enlarged in the last case, with the
zero-flux space by (4) and the normalized determinants. Denote
its projection by $P$, and let $P(t)$ be the whole interacting
band projection. With inverses on $P$ put
$$
 \begin{split}
 G(t)&=P P(t)P,\qquad W(t)=P(t)P G(t)^{-1/2},\\
 K_p(t)&=W(t)^\dagger H W(t).
 \end{split}                                                     \tag{5}
$$
We verify invertibility below. The equal ranks then make $W(t)$
unitary onto the band. The operator on the boson space is
energy independent. A pion insertion between adjacent projected
bands is $W_p(t)^\dagger M_x^\dagger W_{p-1}(t)$, with the empty
vacuum for $p=0$. At zero hopping its action on pion occupations
is a spin ladder,
$$
            S_x^+|i\rangle_x
                  =\sqrt{(i+1)(c-i)}\,|i+1\rangle_x .
 \tag{6}
$$
Here $S^z_x=i-c/2$ labels occupation. This spin acts on the occupancy space. Quarks have one orbital
and no spin index in (1). The normalization already differs from a free
canonical creation operator. At nonzero hopping the same contour
series as for (5) determines the dressed source. Products with
the specified band projections between insertions agree exactly.
An unrestricted time correlation can visit other bands.

For an algorithm that uses no measured levels, restrict to $N=2p$
and set $A=\sum_e D_e$, $B=T/(2pz)$ and $u=2pz t/F$.
The contour $|\xi|=1/2$ encloses the band of $A+uB$ at the origin.
Expand its resolvent in $u$ there. The coefficient of order $n$
of the contour projection has norm at most $2^n$. In a product
electric basis it is a sum over $n$ elementary quark hops with
the free denominators $(\xi-A)^{-1}$ and matrix elements of the
transporters. Only finitely many representations can be reached
from zero flux at a given order. Contour integration and the
binomial series for $G^{-1/2}$ thus give the bosonic coefficients
from (1).

The parity of the number of fermions on one sublattice reverses
$B$, commutes with $A$ and acts as identity on $P$, including
the extra two-colour configurations. Hence $G$ is even. For
$|u|\le1/4$ we have $\|G-P\|\le\sum_{j\ge1}(2|u|)^{2j}\le1/3$.
In particular the least squared projection of the band onto
the full trial space is at least $2/3$. For complex $u$ continue
the subtracted energy matrix as
$$
       (K_p-2pm)/F=G^{-1/2}P\,uB P(t)P\,G^{-1/2}.
 \tag{7}
$$
Here $PA=0$ and the spectral projection is idempotent and commutes
with the deformed Hamiltonian. Only odd orders of the projection
enter $P B P(t)P$. On the circle $|u|=1/4$ the norm in (7) is
at most $(3/2)(1/4)(2/3)=1/4$. Thus $K_p-2pm$ is even and its
degree-$n$ term including the power of $t$ is bounded by
$$
       b_n=\frac F4 \rho^n,\qquad \rho=16z|t|/F ,
       \qquad p=1,2 .
 \tag{8}
$$
The dressed source also has only even powers, since $M^\dagger$
is even on either sublattice. Its error from (6) at fixed $c$
is $O_{c,d}((t/F)^2)$ in operator norm by the same contours.

## 3. Exchange on a bond

Every intermediate state after a single hop from $P$ has energy
$F$ above the unperturbed band, and the second hop must use
the same link to return to zero flux. The second-order energy
matrix is therefore $-(t^2/F)\sum_e P T_e^2 P$.

### The pion block

On a bond with $i,j$ pions the diagonal of $P T_e^2 P$ is
$2(i+j)-4ij/c$. In fact a quark transfer from the first site
has squared norm $i(1-j/c)$, since the one-body density per
colour at the second site is $j/c$. Add the reverse direction
and the antiquarks. Transport of a quark and an antiquark in
the same direction gives the two orders of the hops and the
coefficient $2/c$ from
$\int U_{ab}\overline U_{cd}\,dU=\delta_{ac}\delta_{bd}/c$.
With the order in (4) the two fermion signs cancel. Thus the
leading Hamiltonian on the pion space is
$$
 K_p^{[2]}=2pm-J\sum_{\langle xy\rangle}
 \left[n_x+n_y-\frac{2n_xn_y}{c}
     +\frac{S_x^+S_y^-+S_y^+S_x^-}{c}\right],
 \qquad J=2t^2/F ,
 \tag{9}
$$
where $n_x$ now counts pions. Rotating $S^\pm$ by a minus sign
on one sublattice turns the interaction into
$(2J/c)\sum(\mathbf S_x\cdot\mathbf S_y-c^2/4)$.
The underlying ladder factors in (6) are essential to the
two-particle energy. In the one-pion band (9) gives
$2m-J(z+\widehat A(k))$ with $\widehat A(k)=2\sum_i\cos k_i$,
so the minimum through this order is $2m-2zJ$.

### Why $SU(2)$ is different

On a bond use the normalized two-pion states $|2,0\rangle$,
$|1,1\rangle$, $|0,2\rangle$, then
$$
 |D_x\bar D_y\rangle
   =-q_{1x}^\dagger q_{2x}^\dagger
       \bar q_{1y}^\dagger\bar q_{2y}^\dagger|0\rangle ,
 \qquad |D_y\bar D_x\rangle .
$$
The flavours $u,\bar d$ are suppressed. The full $P T_e^2 P$ is
$$
 \begin{pmatrix}
 4&2&0&2&2\\
 2&2&2&2&2\\
 0&2&4&2&2\\
 2&2&2&4&0\\
 2&2&2&0&4
 \end{pmatrix}.
 \tag{10}
$$
For the first and third rows use
$(M_x^\dagger)^2/2=-q_{1x}^\dagger q_{2x}^\dagger
\bar q_{1x}^\dagger\bar q_{2x}^\dagger$. Moving either determinant
as a whole gives $2\det U=2$. In the middle row the quark and
antiquark can move in opposite directions. In tree gauge on this
one bond, the two distinct-colour terms in $|1,1\rangle$ give
the same sign with coefficient $1/2$ each, and there are two
orders. The equal-colour terms are blocked. The separated
determinants allow four single hops and cannot interchange with
one another in two steps. These observations give all entries.
Tree gauge is legitimate for computing this bond matrix even on
a lattice with loops, since the external occupations in the
calculation are local singlets and no other link is touched.

On an isolated bond the largest eigenvalues of the pion block
and the full matrix are 6 and 10. The one-pair value is 4.
Consequently the second-order shift from (9) alone is $+2t^2/F$,
whereas (10) gives $-2t^2/F$. The omitted block already couples
with norm $2\sqrt6$ in (10). The number of missing states and
the wrong sign are two different tests.

A single diquark next to an empty site has the same hopping and
diagonal coefficients as the pion. This equality holds for the
whole one-particle dispersion to all orders. Indeed the quark
$u$ and the conjugate representation rotated by
$\epsilon=i\sigma_2$, namely $\epsilon\bar q_d$, transform and
hop identically. Global rotations of these two annihilator species
commute with (1). The three local singlet pairs are their symmetric
triplet. The band projections and (5) respect this symmetry on
taking the three charges together. Thus $2E_1$ is also the
separated diquark–antidiquark threshold in the large box.

### Tuning just the missing channel

There is a way to vary the relevant separation continuously
without taking the vacuum through a transition. On a single open
bond in the equal-number sector, tree gauge leaves only the
global colour singlet constraint. Add the central electric term
$(\Delta/4)(n_{q,L}-n_{\bar q,L})^2$ to the $SU(2)$ electric
energy, where $L$ now labels the left endpoint. This is Gauss's
law for the extra common $U(1)$ charge. The zero-net-number singlet
space on this tree is unchanged. The separated determinants
cost $\Delta$ at zero hopping. A one-hop fundamental costs
$F+\Delta/4$. The $U(2)$ trace metric with fundamental cost
$F_U$ corresponds to $F=3F_U/4$ and $\Delta=F_U$.
There are no independent pure gauge excitations on this tree,
so the vacuum gap is at least $2(m-|t|)$ for $m>|t|$.
For the following comparison fix $N=2p$, or take $m>5|t|$ to
exclude higher occupations for $p=1,2$.

Put $u=|t|/F$, $d_0=\Delta/F$, $D=1+d_0/4$ and
$x=\sqrt{D^2+16u^2}-D$. For $0<u\le1/2$ the **exact** bond
shift $\delta E$ changes from negative to positive once, at
$$
      4d_0(d_0+4)=x(3d_0^2-24d_0+16),\qquad
      \Delta_{\rm crit}=8t^2/F+O(t^4/F^3).
      \tag{10a}
$$
At $u=1/20$ the critical ratio $\Delta/F$ lies between
$0.019058809332$ and $0.019058809333$.
Turning on an arbitrarily small extra electric cost at fixed
hopping need not restore the pion-only prediction.

Here is a finite determinant verification. Subtract $2pm$ and
divide by $F$. For one pair the minimum is $-x/2$ from the
two-level block with diagonal $(0,D)$ and hopping $2u$. For
two pairs let $H'$ denote the resulting ten-dimensional singlet
matrix. Its odd left-occupation block has four states at $D$.
The six even states have energies $0,0,0,d_0,d_0,8/3$ before
hopping. The last state couples a local colour triplet to its
partner on the other site. Hopping has no diagonal parity block,
and the squares of its four singular values between the blocks
in units of $u$ are $16,4,4,0$.

For reproducibility these small matrices may be obtained on
the 36 occupation states by the following rule. Use the colour
generators $E_{ij}=q_i^\dagger q_j-\bar q_j^\dagger\bar q_i$
summed over the sites of interest. For
$h=E_{11}-E_{22}$ use the normalized Casimir
$(h^2+2E_{12}E_{21}+2E_{21}E_{12})/3$.
Take a basis $B$ of the kernel of the two-site Casimir and
restrict any preserving matrix $A$ by
$(B^T B)^{-1}B^T A B$ in a real basis. The one-site Casimir,
the charge square and the one-body hopping give $H'$.
With $16u^2=x(x+2D)$, direct expansion gives
$$
 \begin{split}
 \det(H'+x)&=C\big[4d_0(d_0+4)-x(3d_0^2-24d_0+16)\big],\\
 C&=\frac{x^3(d_0+4x+4)(d_0+6x+4)}{6144}\\
  &\qquad{}\times(2d_0^2+9d_0x+8d_0+6x^2+4x)>0 .
 \end{split}
$$
The script `charge_crossing.py` performs these operations in
rational and polynomial arithmetic. Eliminating the positive
odd block of $H'+x$ subtracts the squared hopping matrix times
$u^2/(D+x)<x/8$ from an even block bounded below by $x$.
Since the second squared singular value is 4, at most one
eigenvalue can be nonpositive. The determinant sign therefore
tests exactly the shift from twice the one-pair minimum.

Up to the first positive zero of $3d_0^2-24d_0+16$, the right
side of (10a) decreases from a positive value to zero and the
left side increases from zero. Between that zero and $4/3$ the
bracket in the determinant is positive. Above $4/3$ use
$x\le\sqrt5-1<4/3$ to see positivity from
$(4-3x)d_0^2+(16+24x)d_0-16x$. Expansion of the small root
gives (10a). The two standard metrics actually have opposite
signs for **all** $u>0$ at fixed particle numbers, by substituting
$d_0=0$ and $4/3$ directly in the determinant.


## 4. A relative-coordinate Hamiltonian

Use symmetric wavefunctions on ordered pairs $(x,y)$ with the
usual counting norm. A unit state at distinct unordered sites
has amplitude $1/\sqrt2$ on the two orderings. Write
$\mathcal L=z-A$ for the graph Laplacian and
$\mathcal E=\mathcal L_x+\mathcal L_y$. Write $P_0$ here for
coincidence and $P_1$ for nearest neighbours, as projections on
pair positions. For a channel parameter $a$ define
$$
 s_a=\sqrt{1-1/a},\quad D_a=1+(s_a-1)P_0,\qquad
 Q_a=D_a\mathcal E D_a+\frac{2z}{a}P_0+\frac{2}{a}P_1 .
 \tag{11}
$$
For $a=1$ restrict to zero diagonal. For the pion-only groups
the second-order shift operator from twice the one-pion minimum
is $J Q_c$. Indeed a hop to coincidence in (9) is reduced by
$s_c$ compared with the free Bose matrix element. The last
diagonal correction at coincidence in (11) keeps the kinetic
diagonal at $2z$.

In the $SU(2)$ theory, at distinct sites denote the pion pair by
$P$ and the symmetric combination of the last two configurations
in (10) by $D$. Relative to independent separated particles the
extra bond matrix in this basis is
$$
        \begin{pmatrix}-2&2\sqrt2\\2\sqrt2&0\end{pmatrix}.
$$
The two eigenvectors $(P+\sqrt2D)/\sqrt3$ and
$(\sqrt2P-D)/\sqrt3$ have eigenvalues 2 and $-4$. Coincidence
couples to the first with matrix element $2\sqrt3$ in (10)
and to the second with zero. The first is therefore (11) with
$a=-2$, for which $s_a=\sqrt{3/2}$. The second is the hard-core
channel $a=1$. The antisymmetric determinant combination has
free antisymmetric motion. The complete shift operator through
this order is
$$
                  J(Q_{-2}\oplus Q_1\oplus\mathcal E_{\rm anti}).
                  \tag{12}
$$
This diagonalization is used for the leading form only. The
subsequent estimates allow mixing at higher orders.

For $a>0$ the forms in (11) are positive definite on a finite
connected box. For $a=-2$ a trial with $D_a\psi$ constant gives
a negative value. The lowest eigenvector can in each case be
taken nonnegative, translation invariant and invariant under
the lattice point group. Taking absolute values lowers the form
because the off-diagonal entries are nonpositive. Average the
resulting ground vector over symmetries. It has a nonzero nearest
neighbour value by connectivity and the eigenvalue equation.

At zero total momentum put $r=x-y$ and write $P_{\rm nn}$ for
the $z$ neighbours of $r=0$. The bottom of $Q_a$ is
$2\lambda_a(L)$, where $\lambda_a(L)$ is the bottom of
$$
             z-D_a A D_a + a^{-1}P_{\rm nn}
             \quad\text{on relative coordinates}.
             \tag{13}
$$
Here $D_a$ multiplies the origin by $s_a$ and is identity elsewhere.

### The exact scalar equation

Set $\ell(k)=2\sum_j(1-\cos k_j)$,
$k_j=2\pi n_j/L$, and
$$
       g_L(\lambda)=\frac1V\sum_k\frac1{\ell(k)-\lambda}.
$$
Then the ground root satisfies
$$
  g_L(\lambda)+\frac{a-1}{z-\lambda}
                          -\frac{a}{2z-\lambda}=0.
  \tag{14}
$$
For the positive channels it lies between zero and the first
positive free eigenvalue, and for $a=-2$ it is negative.

To derive it normalize the relative ground function to one on
the neighbours. Its value at the origin is $s_a z/(z-\lambda)$
or zero for a hard core. Extend the off-origin function to
$\phi_0=s_a\psi_0-1/a$. Then
$$
       (\mathcal L-\lambda)\phi=-\frac{2z-\lambda}{a}\delta_0.
$$
Evaluating at a neighbour gives (14), since the neighbour Green
function is $((z-\lambda)g_L(\lambda)-1)/z$. Conversely the
resolvent with this coefficient gives the indicated eigenvector
upon restoring its origin. These formulas yield a root below the
first free pole for $a\ge1$. The left side tends to opposite
infinities at the two ends of that interval, whose right endpoint
is at most $z$. Its derivative is positive. For $a\ge2$ the two
rational terms together are increasing, and for $a=1$ use
$$
 g_L'(\lambda)\ge[(z-\lambda)^2+z]^{-1}>(2z-\lambda)^{-2}
                  \quad(0<\lambda<z)
$$
by Cauchy–Schwarz and the second moment of the adjacency spectrum.
The root provides an eigenvalue, so the positive ground lies at
or below it and must solve the same equation. For $a=-2$
uniqueness follows from the return calculation below.

## 5. Dimension and binding at leading order

### Repulsion

For $d=1$ write $\lambda=2-2\cos k$. The periodic Green function
is $g_L=-\cot(Lk/2)/(2\sin k)$, obtained by solving the homogeneous
difference equation away from zero and imposing its jump there.
For $a=1$ this gives $k=\pi/(L-1)$. For fixed $a\ge1$ expansion
about $Lk=\pi$ gives
$$
          k=\frac{\pi}{L+a-2}+O_a(L^{-4}).
$$
Indeed the right side for $\cot(Lk/2)$ from (14) is
$(a-2)k/2+O_a(k^3)$.

For $d=2,3$ remove the zero momentum from (14). Its negative
contribution has magnitude $1/(V\lambda)$. The remaining
Green sum at zero is $(2\pi)^{-1}\log L+O(1)$ in two dimensions
and tends in three to
$$
       g_3=\int_{[-\pi,\pi]^3}\frac{d^3k}{(2\pi)^3\,\ell(k)}
                    =0.252731009859\ldots .
 \tag{15}
$$
For these estimates subtract $1/|k|^2$ in a small ball. The
difference stays bounded. Comparing the remaining sum with the
integral outside the central cell costs at most a constant times
$L^{-1}\int_{1/L}^1 r^{d-4}\,dr$ by the derivative bound.
The rational term at zero is $(a/2-1)/z$. Even for $a=1$
the sum with this term is eventually positive in $d=3$, since
$g_3\ge1/z$ by convexity. Evaluating (14) at a sufficiently
large constant times $1/(V\log L)$ in $d=2$, or $1/V$ in $d=3$,
therefore bounds the root above by these scales. The change in
the nonzero-mode sum is $O(\lambda L^{4-d})$ on these scales,
using $\ell(k)\gtrsim|k|^2$ and summing $|k|^{-4}$. It tends to
zero. This proves the asymptotics of the coefficient in (2).

### Attraction

Put $\lambda=-b<0$ and $x=z/(z+b)$. Let $p_{2j}$ be the
return probability at step $2j$ for the simple random walk,
on the box or on the infinite lattice as appropriate. Bipartiteness
and the geometric series for the resolvent give
$$
      (z+b)g(-b)=\sum_{j\ge0}p_{2j}x^{2j}.
$$
For $a=-2$ equation (14) becomes
$$
         \frac{1+x}{2}\sum_{j\ge1}p_{2j}x^{2j-1}=1 .
 \tag{16}
$$
The left side increases strictly from zero. On the finite torus
it diverges at one, so there is always a unique negative root.
In infinite volume the criterion for a negative root is
$z g(0)>2$, allowing divergence. For $b>0$ the resolvent vector
is square integrable. In the converse direction a negative
bottom of (13) on the infinite lattice is a discrete eigenvalue
because the modification of the free operator is finite rank.
A nonnegative ground eigenvector averaged over the finite point
group has positive neighbour values and obeys the same equation.

The infinite Green integral diverges at zero in $d=1,2$.
A negative root therefore survives. The finite roots converge
since each fixed return probability stabilizes and the series
converges uniformly away from one. For evaluating the numbers
in Section 1 one can use
$$
       g(-b)=\int_0^\infty e^{-bu}
                  \big[e^{-2u}I_0(2u)\big]^d\,du
$$
by separating the coordinates in the heat kernel.

The cubic case can be decided without a numerical Green function.
In $d=3$,
$$
 p_{2j}=\frac{\binom{2j}{j}}{6^{2j}}
           \sum_{l=0}^j\binom jl^2\binom{2(j-l)}{j-l}.
$$
This counts equal forward and reverse steps in each direction.
The rational sum through $j=16$, including $j=0$, is less than
$3/2$. For the tail integrate the $2j$-th power of
$\widehat A(k)/6$. By shifting all momenta by $\pi$ double the
integral over the nonnegative part. There
$1-\widehat A(k)/6\ge2|k|^2/(3\pi^2)$. Gaussian integration gives
$$
       p_{2j}\le 2\left(\frac{\sqrt{3\pi}}4\right)^3 j^{-3/2}.
$$
The sum for $j>16$ is less than $1/2$. Thus $6g_3<2$ strictly.
There is no negative infinite-volume root in (16).
The finite binding tends to zero. In (14) at $\lambda=-b$,
move the zero-mode contribution to one side to get
$$
  \frac1{Vb}=\frac3{z+b}-\frac2{2z+b}
                -\frac1V\sum_{k\ne0}\frac1{\ell(k)+b}.
$$
The last sum tends to $g_3$ by the same small-ball bound as in
(15). Hence $V\lambda_{-2}(L)\to-1/(2/z-g_3)$, approximately
$-12.40659$. For comparison $V\lambda_3(L)\to2.97562$.

## 6. Controlling all higher hops at fixed hopping

A uniform *absolute* error in each energy would overwhelm an
inverse-volume difference. We compare the exact two-body shift
with a quadratic form vanishing on slowly varying, separated
particles. All constants in this section are independent of $L$.

### Subtract the entire one-particle dispersion

Let $E_1(0;t)$ now denote the one-pair band energy at momentum
zero. The argument $0$ in this section denotes momentum. Denote the direct sum in (12), without $J$, or
the single $Q_c$ in (11), by $Q$. Use $\mathcal E$ on each
ordered-pair component, extending forbidden coincidences by
zero. The projections $P_0,P_1$ in the following estimates are
position projections, as in (11). We claim
$$
 \left|\left\langle\psi,
      (K_2-2E_1(0;t)-JQ)\psi\right\rangle\right|
       \le J\epsilon\,\langle\psi,(\mathcal E+P_0)\psi\rangle ,
 \tag{17}
$$
where one choice is
$$
     \epsilon=\frac{F}{4J}\sum_{\substack{n\ge4\\n\ {\rm even}}}
                \rho^n(2n+1)^d(n^2/2+6n+6).
 \tag{18}
$$
This is $O_d((t/F)^2)$. The argument uses the *canonical*
identification (5) for both particle numbers.

First, the degree-$n$ one-body energy matrix is translation
invariant, invariant under inversion, and has range at most $n$.
Each hopping insertion moves one fermion by one edge. The free
resolvents and zero-flux projections do not move occupations,
and multiplying terms in (7) adds their orders and range bounds.
Every matrix entry is bounded by $b_n$. For a displacement $v$
of graph distance at most $n$,
$$
     1-\cos(k\cdot v)\le n^2\ell(k)/2
$$
by telescoping phases along a shortest path. Thus subtracting the
degree-$n$ value at zero momentum bounds the remaining multiplier
by $b_n(2n+1)^d n^2\ell(k)/2$. The same estimate after summing
the two one-body operators gives the first term in (18).
For $p=1$ it also proves that the true minimum is at momentum
zero for $\epsilon<1$, since the leading difference is $J\ell(k)$.

Next subtract the two exact one-body matrices, compressed to the
allowed ordered-pair spaces. At coincidence take the symmetric
component of (12) that allows coincidence. In the two-colour
case the one-body matrices are identical on the three species,
so this convention does not affect separated propagation. The
remaining degree-$n$ matrix $R_n$ has norm at most $3b_n$ and
satisfies
$$
     R_n=P_{\le n}R_n P_{\le n},\qquad
     P_{\le n}={\bf1}_{\{{\rm dist}(x,y)\le n\}} .
 \tag{19}
$$

To prove the support assertion give every edge a separate hopping
variable. A monomial of order $n$ is unchanged if all edges outside
its support are switched off. When the initial sites are farther
apart than $n$, no component of that support contains both. The
unused links remain in their constant functions, since their
electric operators preserve them and no hop acts there. On that
subspace Gauss invariance reduces to independent invariance on
the disjoint components. Each occupied component conserves its
own particle counts, and each unoccupied component in the
calculation remains in the empty constant vacuum.

In the block reached from the chosen initial state the small
spectral cluster on this disconnected problem is the tensor
product of the two one-particle clusters. This follows at small
real edge couplings from separation at zero coupling and additivity
of energies. The projection, the positive compression $G$ and its
inverse square root therefore factor on that block. Consequently
(5) gives the **sum** of the two one-particle Hamiltonians there.
For two identical objects in different components the normalized
symmetrization identifies this same tensor product. For separated
determinants use the identical single-particle matrices from
Section 3. This proves equality of the Taylor coefficients on
every such input, including monomials with several disconnected
components. Hermiticity proves (19) on the output too.

For each component and displacement of distance at most $n$, follow
a path in the second coordinate from $x$ to $y$ and use
Cauchy–Schwarz. Summing over $x$ and displacements gives
$$
    \|P_{\le n}\psi\|^2
       \le (2n+1)^d\left(2\|P_0\psi\|^2
                   +2n\langle\psi,\mathcal E\psi\rangle\right).
$$
For fixed $x$ each shortest path uses an edge at most once.
The bound also applies to the zero extensions. With (19) and
the free-dispersion estimate this proves (17).

### Consequences for the positive channels

For $a=c\ge1$,
$$
   \mathcal E\le 2 Q_c,\qquad P_0\le \frac{c}{2z}Q_c
 \tag{20}
$$
as forms on the allowed space. Indeed split
$\psi=D_c\psi+(1-s_c)P_0\psi$. The energy of a diagonal vector
is $2z$ times its squared norm, and $c(1-s_c)^2\le1$.
For $c=1$ the diagonal is absent. Equations (17)–(20) give
$$
   \left|\frac{\delta E(L)}{2J\lambda_c(L)}-1\right|
         \le (2+c/(2z))\,\epsilon
 \tag{21}
$$
when the right side is less than one. This proves (2) with the
volume limit taken at fixed hopping. For example $t/F=10^{-7}$
in $d=3$ gives $\epsilon<0.002942$. The geometric comparison
uses the first term of (18) and a ratio at most
$\rho^2(13/9)^d(9/4)$ for successive even terms. The estimate
is conservative. Section 8 tests larger hoppings separately.

## 7. The negative channel beyond leading order

Write $\chi=D_{-2}\psi$ in the attractive channel. There
$$
 \langle\psi,Q_{-2}\psi\rangle=
       \langle\chi,(\mathcal E-2W)\chi\rangle,\qquad
           W=\frac z3 P_0+\frac12 P_1 .
 \tag{22}
$$
Also
$$
   \langle\psi,(\mathcal E+P_0)\psi\rangle
            \le 2\langle\chi,(\mathcal E+P_0)\chi\rangle .
$$
For the last inequality split off the diagonal as in (20) and
use $4z(1-\sqrt{2/3})^2+2/3<2$ for $z\le6$. For a constant
unit vector $\chi$ on ordered positions, (22) contributes $-5z/(3V)$ and the error costs
at most $2\epsilon/V$. The trial norm squared is $1-1/(3V)$.
This proves negative shift at every volume for small hopping,
without assuming that the leading channels stay unmixed.

### Why there is no bound state on the cubic lattice

For a matching lower bound the other two components in (12)
remain nonnegative after the error in (17), by (20) and
antisymmetry. The attractive component is bounded below, in
units $J$, by the form on $\chi$ of
$$
           (1-2\epsilon)\mathcal E-2(W+\epsilon P_0).
 \tag{23}
$$
The bottom of this scalar comparison operator is at zero total
momentum by positivity of the hopping kernel, as for (13).
It suffices to bound the relative operator
$(1-2\epsilon)\mathcal L-W-\epsilon P_0$ from below by
$-C/V$.

On relative coordinates let $\mathcal L^+$ invert the free
Laplacian off the constant and vanish on the constant. Restrict
$W^{1/2}\mathcal L^+W^{1/2}$ to its support, the origin and its
six neighbours. As $L$ grows its entries converge to those of
the positive lattice Green kernel with the same weights. This
uses the integrable singularity in (15). The limit has positive
entries by the walk expansion. Its largest eigenvector is
invariant under all axis permutations and reflections, so one
only needs the origin and the normalized sum of neighbours.
Writing $S=zg_3$, the matrix on these vectors is
$$
            \begin{pmatrix}
              S/3 & (S-1)/\sqrt6\\
              (S-1)/\sqrt6 & (S-1)/2
            \end{pmatrix}.
$$
For example $\mathcal L g=\delta_0$ gives the neighbour value
$g_3-1/z$ and summing twice gives $z^2g_3-z$. At $S=2$ the
largest eigenvalue is one. Since $1<S<2$ by Section 5 the norm
is strictly smaller than one. Thus for all large boxes and all
sufficiently small fixed hopping,
$$
  \|(W+\epsilon P_0)^{1/2}\mathcal L^+
              (W+\epsilon P_0)^{1/2}\|
                     \le\beta<1-2\epsilon .
$$
On mean-zero vectors this bounds the potential form by $\beta$
times the Laplacian form. On a general vector separate the
constant and use
$\|u+v\|^2\le(1+\sigma)\|u\|^2+(1+1/\sigma)\|v\|^2$
on the two weighted parts, choosing
$(1+\sigma)\beta<1-2\epsilon$. The remaining constant term costs
at most $C\|\chi\|^2/V$ by the fixed support. This proves the
required lower bound for (23). Since $\|D_{-2}\|^2=3/2$, for
some $C_2>C_1>0$ the **exact** shift satisfies
$$
     -C_2 J/V\ \le\ \delta E(L)\ \le\ -C_1 J/V
                 \qquad(d=3,\ SU(2)).
 \tag{24}
$$
Enlarging $C_2$ covers the finite set of smaller boxes. In
particular a negative shift on a sequence of boxes alone would
be ambiguous about binding.

### Infinite space and the lower dimensions

The infinite-lattice assertion refers to the finite-particle
space with the product Haar link vacuum. The electric sum is
diagonal in the finite-excitation Peter–Weyl basis and its closure
has gap $F$ above constant links. Impose invariance at every
site. The hopping is bounded at fixed particle number as in
the box, so (5)–(8) and the component argument for (19) apply.
Equivalently each coefficient on finitely supported pair vectors
stabilizes as a torus grows. A connected set of $n$ hopping edges
touching a given particle fits in distance $n$. Disjoint unused
components cannot contribute because they contain no particles.
The uniform norm tail gives convergence of these matrix elements
and the one-body Fourier series at momentum zero. The same
sector separation excludes higher occupations.

The finite-volume lower bounds in the positive channels and (24)
therefore exclude spectrum below $2E_1$ in the respective infinite
models. Two broad, separated packets attain that threshold in the
limit. At fixed order the interaction remainder between such
packets vanishes by (19), and all higher orders have arbitrarily
small norm. This is a statement about the global two-particle
bottom. Binding relative to a different threshold at large fixed
total momentum is a different question.

For $SU(2)$ in $d=1,2$ the negative root of (16) gives a strictly
negative bottom of (12) in the zero total momentum fibre, separated
from zero in units $J$. The bounded error there divided by $J$
is $O_d((t/F)^2)$. To justify the fibre statement, at each order
the matrix is of finite range, so its total-momentum transform is
continuous in norm and obeys the same bound as the full operator.
The series converges uniformly. The interaction with the two
one-particle dispersions removed is compact in each relative
fibre by (19), since the individual terms have finite relative
support. Deleting a forbidden coincidence also changes the free
comparison by finite rank. Thus the essential threshold at zero
total momentum is $2E_1$, and the negative shift gives a genuine
relative bound state for small enough fixed $|t|>0$. Its
leading binding is
$$
             2J\big(|\lambda_{-2}(\infty)|
                             + O_d((t/F)^2)\big).
$$
The centre of mass remains free to propagate. No assertion about
a normalizable infinite-volume state of sharp centre momentum is
needed.

## 8. Independent checks with quarks and flux

The accompanying `colour_bond.py` uses occupation bit strings, the
left colour Casimir after tree gauge fixing and the global
singlet constraint. It calculates the projected two-hop matrix
before any spin replacement. For $SU(2)$ the raw two-pair space
has 36 states and its zero-flux singlet subspace has five. The
calculation gives (10) with eigenvalues $0,0,4,4,10$. Replacing
the Casimir by the $U(2)$ one leaves three zero-flux states.
The corresponding $SU(3)$ and $SU(4)$ raw counts are 225 and
784, again with just three zero-flux states on this bond.

The independent script `relative.py` compares the Green equation
with position-space matrices for five channels on sides 4, 6
and 8 in all three dimensions. It also checks the rational
return bound and evaluates the infinite Green integrals.
For scale, the following are values of the dimensionless
**leading** coefficient $\lambda_a(L)$.

| $d$ | $L$ | $U(1)$ | $U(2)$ | $SU(3)$ | $SU(2)$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 8 | 0.1980623 | 0.1492189 | 0.1174455 | $-0.3599120$ |
| 1 | 32 | 0.0102614 | 0.0096276 | 0.0090512 | $-0.3423292$ |
| 2 | 8 | 0.0575333 | 0.0397758 | 0.0302864 | $-0.1175153$ |
| 2 | 32 | 0.0020186 | 0.0016086 | 0.0013360 | $-0.0650348$ |
| 3 | 8 | 0.0137064 | 0.0086591 | 0.0063256 | $-0.0178915$ |
| 3 | 32 | 0.0001879 | 0.0001242 | 0.0000927 | $-0.0003478$ |

### All electric fluxes on a ring

The script `ring.py` checks (1) at nonzero hopping in $U(1)$
with $m=F=1$. No small-hopping truncation is used in the energy
intervals. Impose Gauss's law on a ring. For seam flux $l$ and
occupations $u_y,\bar d_y$ the link flux is
$l+\sum_{y\le x}(u_y-\bar d_y)$. The fermion wrap sign
$(-1)^{p-1}$ of either species is cancelled by the basis phase
$(-1)^{(p-1)l}$, since wrapping changes $l$ by one. For $t>0$
all hopping elements are then nonpositive. Subtract $2pm$.

Keep $|l|\le B=2$ for a trial space and call its matrix $A$.
The complement costs at least $(B+1)^2-4pt$. The coupling has
norm at most $2t$ by row and column sums and is supported at
the seam cut on the trial side. The ground energy is at most
zero by a zero-flux trial. Eliminating the complement there or
lower gives the lower comparison
$$
        A-\frac{4t^2}{(B+1)^2-4pt}\,1_{\{|l|=B\}}=A_- .
$$
For a strictly positive integer vector $v$ take
$\min_i (A_-v)_i/v_i$ as a lower bound. This follows by testing
against a nonnegative ground eigenvector of $A_-$. A Rayleigh
quotient for $A$ gives the upper bound. Floating point is used
only to find vectors. The inequalities and outward rounding
use integers and rational arithmetic. The sector count here
uses $4pt<1/2$ and $2(p+1)(1-2t)>2p+1/2$, so both ground
energies are in the intended bands even outside the range of
the error estimate (21).

| $L$ | $t$ | Enclosure of $\delta E$ | Leading $2J\lambda_1$ |
|---:|---:|---:|---:|
| 4 | 0.01 | $[0.0003997603,0.0003997604]$ | 0.0004000000 |
| 6 | 0.01 | $[0.0001526719,0.0001526720]$ | 0.0001527864 |
| 8 | 0.01 | $[0.0000791568,0.0000791569]$ | 0.0000792249 |
| 4 | 0.05 | $[0.0098546525,0.0098546526]$ | 0.0100000000 |
| 6 | 0.05 | $[0.0037505040,0.0037505041]$ | 0.0038196601 |
| 8 | 0.05 | $[0.0019395995,0.0019395996]$ | 0.0019806226 |

## 9. What the gap decides

The separation from electric flux selects a convergent expansion
and a unitary band map. The gap above the **vacuum** is positive
for every group in the comparison. It cannot distinguish (9)
from (10). Nor is there a positive separation between the two
pion and separated determinant configurations before hopping in
$SU(2)$. Excluding the latter changes a physical prediction at
leading order. Enlarging the bosonic model repairs this failure.

The colour distinction first appears here at two pairs because
the model conserves quark and antiquark occupations separately.
In a Dirac theory these restrictions change, and the light
two-colour multiplet can already include scalar diquarks. The
fixed-particle proof also uses a bounded hopping norm independent
of volume. It does not justify a finite-density expansion, a
chiral limit or a removal of the spatial regulator.
