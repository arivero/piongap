---
title: "Where the massless baryon current sends its strength at positive mass"
subtitle: "A logarithmic energy distribution and a normalized transition in the open colour box"
date: 12 December 2026
---

## What changes as soon as the mass is positive?

At zero quark mass a folded three-quark operator maps the first
density excitation to the lowest baryon with unit fraction in a
specified range of couplings. At any fixed positive quark mass, keep
the *same operator* and refine the mesh at fixed physical length.
The fraction reaching **any** bounded set of final energies goes to
zero. We show where the strength goes. On a logarithmic energy axis
its normalized distribution becomes uniform. The leading squared
norm is
$$
 \frac34\left(\frac{mL}{\pi}\right)^2\log(N+1),
$$
independent of the gauge coupling. This estimate holds in the
interacting one-flavour $SU(3)$ box. It concerns a source defined
at a single time. The corresponding matrix elements between low
levels have finite limits.

The competing limits have a quantitative test. Put
$\mu=mL/\pi$, $M=N+1$ and let $\mu\to0$ with
$\mu^2\log M\to c<\infty$. At $0\le gL\le15$ the fraction on
the target meson–baryon pair tends to
$$
                   \frac{1}{1+c/4}.
 \tag{1}
$$
In the same limit a change to the free massive orbitals restores
unit fraction. At small fixed positive mass the new fraction remains
close to one. The changed source is spatially extended. No exact
massive supersymmetry or bulk gap follows.

## 1. The source and the limits

Use even $N$, $a=L/N$, $\omega=\pi/L$ and $\hbar=1$.
Take the [open staggered chain](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/paper.md)
with hopping $1/(2a)$, staggered mass $(-1)^x m$ for sites starting
at one, electric coefficient $g^2a/2$, zero exterior flux and
$\operatorname{tr}T^A T^B=\delta^{AB}/2$. Write $H_N$ for the
Hamiltonian with free sea expectation subtracted as in that paper.
The global colour singlets are the physical space. Dimensions and
energies below refer to one spatial interval, with $L,g$ fixed.

Use the half-integer sine labels $s=M/2-j$ for $j=1,\ldots,N$.
The normalized orbital is $\sqrt{2/M}\sin(\pi j x/M)$.
For a fixed signed half-integer $r$ define
$$
 D_{r,N}=\sum_{s_1+s_2+s_3=r}
 c^\dagger_{s_1,1}c^\dagger_{s_2,2}c^\dagger_{s_3,3}.
 \tag{2}
$$
The second index is colour. Each index along the sum is restricted
to mesh labels. Symmetry of the orbital tensor gives a colour
determinant, with unique Wilson transport to a common point before
axial gauge fixing. The total baryon number increases by one.
In the notation of the [charge algebra](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/charge-supercurrent.md)
the continuum massless mode is $D^+_{-r}$.
The results for $D_{r,N}^\dagger$ use the same leading coefficient.

At $s>0$ the two signed orbitals have one-body matrix
$p_s\sigma_z-m\sigma_x$, where, on the mesh,
$$
 p_s=\frac N L\sin\frac{\pi s}M,\qquad E_s=\sqrt{m^2+p_s^2}.
$$
Use the massive free eigenvectors $(U_s,-V_s)$ and $(V_s,U_s)$,
with $U_s^2=(1+p_s/E_s)/2$, $V_s^2=1-U_s^2$, $U_s,V_s\ge0$.
Work in the common particle-hole excitation space of these eigenvectors.
A factor $c_s^\dagger$ gives $U_s$ times particle creation plus
$V_s$ times hole annihilation. A factor $c_{-s}^\dagger$ gives
$-V_s$ times particle creation plus $U_s$ times hole annihilation.
For the adjoint, interchange creation and annihilation.

Let $F$ count the sum of absolute labels of all particles and holes.
Put $A=1+F$. On any bounded interval of $mL$ the free excitation
energy times $L$ is comparable to $F$. By the fixed-box form
estimates choose a fixed shift $b$ with
$$
           0<c_0 A\le B_N=L(H_N+b)\le C_0 A,\qquad B_N\ge1 .
 \tag{3}
$$
All operator inequalities are form inequalities on the relevant
singlet sector. The constants can be common to any fixed finite
list of sectors.

Take unit vectors $\psi_N$ in a fixed bounded spectral window of
$H_N$. Allow $m=m_N\to m_*$, $0\le m_N L\le C$. Along convergent
subsequences write $\psi_N\to\psi$ in the common excitation space.
We record the regularity needed to justify this use of moving states
in §5. In particular these subsequences exist, with convergence in
the form norm of $A$. For $m_*=0$ write $Y=D^+_{-r}\psi$, or
its adjoint action in the reverse test.

## 2. Distribution of the lost weight

Let $y_N=D_{r,N}\psi_N$, with the analogous definition in the reverse
direction. For $0<\alpha<1$ put
$W_N(\alpha)=\|\mathbf1_{B_N\le M^\alpha} y_N\|^2$ on the output
sector. Write $c_N=\mu_N^2\log M$.

**Fixed mass or diverging $c_N$.** If $c_N\to\infty$ then
$$
 \|y_N\|^2/c_N\to3/4,\qquad
 W_N(\alpha)/c_N\to3\alpha/4 .
 \tag{4}
$$
Thus the probability law of $\log B_N/\log M$ in the normalized
image tends weakly to the uniform law on $[0,1]$. In particular
the fraction in every bounded energy window tends to zero.
This includes the case of arbitrarily small fixed positive $m$.

**Finite $c_N\to c$.** In this case $m_*=0$ and
$$
 \|y_N\|^2\to\|Y\|^2+3c/4,\qquad
 W_N(\alpha)\to\|Y\|^2+3c\alpha/4 .
 \tag{5}
$$
At bounded energies one recovers the massless spectral measure of
$Y$ against continuous compactly supported tests, without the
additional term. On the logarithmic axis that measure becomes a
point mass at zero. If both terms vanish the unnormalized statement
still holds, with no inference about the normalized image.

### The shell count

First use an input on a fixed free core supported on labels
$|s|\le K$, $K>|r|+1$. Every high leg must create a particle on
the high free sea. For three high legs it is impossible to have
all signs positive or all negative. In the case
$-s+t+u=r$, $s,t,u>K$, the reversed leg is strictly largest.
There are three choices of its colour. The other possible pattern,
$s-t-u=r$, also has a unique largest leg. The patterns have disjoint
outputs since $r\ne0$. All these squared norms multiply the input
norm squared, by the untouched lower occupations. The two reversed
legs cost at most $3(\sum V_s^2)^2=O(\mu_N^4)$.

For the single reversed leg the number of ordered pairs $t,u$
is $s+O_{K,r}(1)$, including the upper end of the range. Replacing
$U_t^2 U_u^2$ by one costs at most $2\sum V_t^2$ per $s$. Thus the
leading contribution for unit input is
$$
 3\sum_s s V_s^2+O_{K,r}(\mu_N^2+\mu_N^4)
 =\tfrac34\mu_N^2\log M+O_{K,r}(\mu_N^2+\mu_N^4).
 \tag{6}
$$
Indeed $V_s^2=m_N^2/(4p_s^2)+O(\mu_N^4/s^4)$ and
$(z/\sin z)^2=1+O(z^2)$ up to $\pi/2$. In the reverse direction
three high legs create holes, which exchanges the roles of the
signs and replaces $r$ by $-r$ in the count.

Terms touching the low core are bounded in norm at fixed $K$.
For a fixed low label, two arbitrarily high legs must have opposite
signs, one with the small coefficient $O(\mu_N/s)$. Different high
pairs are orthogonal up to a bounded number of permutations. A
single high leg is bounded in label by the other two. Thus at
$m_*=0$ this remaining vector converges to the massless image of
the core input. It has at most two high excitations. A one-reversal
triple adds free grade $2s+r$ in the forward case. Restricting the
output to $A\le M^\alpha$ replaces the logarithm in (6) by
$\alpha\log M+O_{K,r}(1)$.

This argument also gives the coefficient for a fixed finite sum
$\sum_r D_{r,N}\psi_{r,N}$. The one-reversal triples determine
$r$ by subtracting the largest label from the sum of the others.
Hence the divergent coefficient is diagonal in $r$, with multiplier
$\sum_r\|\psi_{r,N}\|^2$. No fixed finite combination with nonzero
coefficient norm cancels it. When several inputs use the same $r$,
combine them first.

### Controlling the change of sea and the interacting spectrum

At zero mass the [mode anticommutator](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/baryon-resolution.md#3-the-target-mode-and-its-lattice-truncation)
bounds the norm squared of (2) or its adjoint by $C_r(1+F^{(0)})$
as a quadratic form, where $F^{(0)}$ counts excitations over the
massless sea. This is compression on the missing orbitals. For a
truncation to absolute labels at most $J$, the same argument applies
on that tensor factor, leaving all spectators alone. The free-grade
bound used here holds before singlet restriction. The three
one-colour oscillator algebras give $L_0^q\le F^{(0)}$ on every
charge sector. On each rotated shell, the squared norms of particle
and hole annihilations in the old basis are bounded by twice those
in the new basis plus a constant times $V_s^2$ per unit of vector norm.
Consequently
$$
 \|D_{r,N}^{\le J}v\|^2
 \le C_r\big(\|A^{1/2}v\|^2+
       \mu_N^2\log(2+J)\|v\|^2\big)
 \tag{7}
$$
and likewise for the adjoint. This passes the core calculation to
the stated inputs, first at fixed core and then increasing the core.
For (4) even a uniform bound on the expected $A$ suffices, since
the first term is divided by $c_N$.

The passage to physical energy uses (3), without comparing individual
eigenvectors of $A$ and $B_N$. For $0<\epsilon<\min(\alpha,1-\alpha)$,
$$
\begin{aligned}
 \|\mathbf1_{B_N>M^\alpha}\mathbf1_{A\le M^{\alpha-\epsilon}}\|
   &\le\sqrt{C_0} M^{-\epsilon/2},\\
 \|\mathbf1_{B_N\le M^\alpha}\mathbf1_{A>M^{\alpha+\epsilon}}\|
   &\le c_0^{-1/2}M^{-\epsilon/2}.
\end{aligned}
$$
Use the energy bound on the low subspace and take an adjoint in
the second inequality. The projection norm at exponent $\alpha$
is trapped between the two free projection norms at
$\alpha\pm\epsilon$, up to these errors times $\|y_N\|$.
Let $\epsilon$ tend to zero. At finite $c$ the high part of a core
calculation escapes each fixed free cutoff and so converges weakly
to zero. Compact resolvent and norm resolvent convergence then
remove it from every compactly supported continuous energy test.
These steps give (4) and (5).

## 3. What remains at fixed energies

There are stronger limits than a vanishing fraction. For converging sequences
in the stated spectral windows and any bounded $m_N L$ converging
to a fixed value, the matrix elements between converging low vectors
have a finite limit. Also the difference
$$
 \|D_{r,N}\psi_N\|^2-\|D_{r,N} f_N\|^2
 \tag{8}
$$
has a finite limit, where $f_N$ is the massive free sea on the same
mesh. The subtraction is scalar and keeps the full interacting
state dependence. There is no positivity assertion about (8).
Both conclusions hold for the adjoint. One may polarize the
subtracted forms.

Here is a dyadic proof. In (7) truncate the signed sum to $J$ and
then to $J'\in[J,2J]$, up to the end of the mesh. Cut each state at
free grade $T=\lfloor J^{1/4}\rfloor$. By the estimate in §5 the
discarded part costs $O(T^{-1/4}\sqrt{\log(2T)})$ in free form norm.
By (7) this changes the matrix elements and the difference of the
two squared norms by at most
$C T^{-1/4}(1+\log(2J))^{3/2}$. These bounds are summable on
dyadic $J$.

On the retained inputs every term in the increment must create
an excitation above $J$. Its matrix element between retained vectors
vanishes, and its image is orthogonal to the earlier truncated
image. Terms with all three labels above $T$ contribute exactly
the same squared norm as on the sea, times the retained input
norm squared. The scalar subtraction cancels them, up to the
discarded input norm squared times $O(1+\log(2J))$.
The other terms have a label at most $T$ and two labels larger than
$J-T-|r|$, of opposite signs. For each of $O(T)$ low labels the
high pair contributes norm $O(J^{-1/2})$, by orthogonality and
the single factor $O(1/J)$. The resulting $O(T^2/J)$ squared norm
cost, also on the sea, is summable. The two classes have different
high particle counts. The same proof applies with holes. For each
fixed $J$ the truncated matrix and its vacuum value converge by the
finite rotations. Uniform summability proves the assertions.

In particular a fixed positive mass can leave a low matrix element
nonzero while changing its fraction of squared norm to zero.
Multiplying the entire source by a scalar cannot repair that
fraction.

### A continuum spectral law with a bounded remainder

Assume in (8) that the input vectors converge along the subsequence
in question. For example, alternating two different low levels would
not in general give the same finite difference. There is a positive,
locally finite continuum measure $\nu$ for the **unsubtracted** image
in the dimensionless variable $B=L(H+b)$. It obeys
$$
 \nu([1,\Lambda])=\tfrac34(m_*L/\pi)^2\log\Lambda+O(1).
 \tag{10}
$$
In fact the estimate on the meshes is uniform in $\Lambda\ge2$,
with $\mu_N$ in the coefficient and $\log\min(\Lambda,M)$ in place
of the logarithm. In particular at fixed $m>0$ the positive-time
correlator has the small-time form
$$
 \int e^{-tE}\,d\nu(E)=\tfrac34\mu^2\log(1/t)+O(1),\qquad t\downarrow0.
$$
This follows by integrating the counting function against
$t e^{-tE}dE$. The additive energy convention affects no displayed
logarithmic coefficient.

**Existence.** For any $0<\sigma\le1/2$, the images
$B_N^{-\sigma} y_N$ converge in norm. Indeed in a dyadic increment of
§3 the retained input gives an output above grade $J$ with norm
$O(\sqrt{\log(2J)})$. Applying $A^{-\sigma}$ gains
$O(J^{-\sigma})$ there, and the discarded tail already has a
summable bound. From (3) and operator monotonicity of fractional
powers,
$\|B_N^{-\sigma}w\|\le c_0^{-\sigma}\|A^{-\sigma}w\|$.
For each fixed label truncation use continuous resolvent calculus
on a converging image. This proves norm convergence after damping.
Multiply the spectral measure of the limit by $E^{2\sigma}$.
It is independent of $\sigma$, since every compactly supported
continuous test gives the same limit from the original mesh
measures. The argument also permits positive-time propagation.
A vector without damping would have infinite norm at $m_*>0$.

**Free-grade cut.** The proof of (8) gives a bounded difference
from the vacuum intensity uniformly at every intermediate label cut
$J$. Equation (6) on a sea with this cut gives
$\tfrac34\mu_N^2\log J+O(1)$ for $2\le J\le N/2$.
To measure the norm up to $A\le\Lambda$, first stop the label sum
at $J=\min(\lfloor\Lambda\rfloor,N/2)$. Above this cut the
retained parts in the dyadic proof have at least one excitation
above $\Lambda-1$, so only the power-small discarded errors contribute.
For the opposite bound use
$J=\min(\lfloor\Lambda/5\rfloor,N/2)$ at large $\Lambda$.
On inputs up to grade $J^{1/4}$, this truncated image lies below
$\Lambda$ and uses only labels at most $J$. Every later increment
up to the first cut is orthogonal to it after projection, except
for the same power-small errors. The strong-norm errors times
$O(\sqrt{\log(2J)})$ stay bounded. If the second cut already includes
all labels there are no increments. The two comparisons give the
claimed logarithm with bounded remainder for $A$.

**Replacing the energy.** Thus each dyadic part $w_j$ of $y_N$
on $2^j\le A<2^{j+1}$ has norm bounded independently of $N,j$.
For $\Lambda=2^l$ compare $P=\mathbf1_{B_N<\Lambda}$ and
$Q=\mathbf1_{A<\Lambda}$. When $j,k<l$,
$|\langle w_j,(P-Q)w_k\rangle|$ is bounded by a constant times
$2^{(j-l)/2}2^{(k-l)/2}$ by putting $1-P$ on both vectors and
using (3). For $j,k\ge l$ put $P$ on both and reverse the signs
of both exponents. For $j<l\le k$ bound the cross term either by
$1-P$ on the low vector or by $P$ on the high vector. The smaller
bound is at most a constant times $2^{(j-k)/4}$. The three double
sums are uniformly bounded. Monotonicity between adjacent powers
of two proves the mesh estimate for all endpoints. Pass first at
continuity points and then squeeze between such points to get (10).

### Comparing three finite parts

At fixed $m>0$ put $c_0'=3\mu^2/4$. For a converging sequence of
the specified inputs, the three limits below exist. The constants
use the signed sine cutoff $M=N+1$ and the dimensionless physical
energy $B=L(H+b)$ exactly as defined above.
$$
 \begin{aligned}
 C_{\rm mesh}&=\lim_N(\|y_N\|^2-c_0'\log M),\\
 C_{\rm energy}&=\lim_{\Lambda\to\infty}
       (\nu([1,\Lambda])-c_0'\log\Lambda),\\
 C_{\rm time}&=\lim_{t\downarrow0}
       \left(\int e^{-tE}d\nu(E)-c_0'\log(1/t)\right).
 \end{aligned}
$$
In this convention there is a state-independent conversion,
$$
 C_{\rm mesh}-C_{\rm energy}=c_0'(1+\log2),\qquad
 C_{\rm time}-C_{\rm energy}=-\gamma c_0',
 \tag{11}
$$
where $\gamma$ is Euler's constant. The same formulas hold for the
reverse source. A change of energy units inside the logarithm would
shift a finite part.

**From labels to free grade.** In the continuum massive basis use
a sharp absolute label cutoff $J$ and put
$C_* = \lim_J(\|D_r^{\le J}\psi\|^2-c_0'\log J)$.
The proof of (8) gives the same state-dependent difference on
mesh and continuum by uniform summability. On the free sea, the
only nonsummable term is $3\sum_s s V_s^2$. After replacing
$V_s^2$ by $m^2/(4p_s^2)$ in this term, the remainder is dominated
by $C/s^3$, with the factor $s$ included. The remaining one-reversal
counts differ from $s$ by a bounded amount. The corrections from
$U_t^2 U_u^2-1$ have summable absolute bound by the estimate in §2.
Terms with two reversals, or interference when a label is fixed by
$r$, have a finite common limit by the summable squared mixing
coefficients. The same reasoning with holes applies to the adjoint.
Equivalently one can use the exact free coefficients below.
The half-integer harmonic sum to $J$ is
$\log J+\gamma+2\log2+o(1)$.
On the mesh the sum with the sine dispersion instead gives
$\log M+\gamma+1+\log(4/\pi)+o(1)$ as derived below. Thus
$C_{\rm mesh}=C_*+c_0'(1-\log\pi)$.

Let $y$ denote the continuum output interpreted in the negative
powers of $A$ above. We claim
$$
 \|\mathbf1_{A\le\Lambda}y\|^2
       = c_0'\log(\Lambda/2)+C_*+o(1).
 \tag{12}
$$
First stop the label sum at $2\Lambda$ and retain input grade
$T=\lfloor\Lambda^{1/4}\rfloor$. The discarded input and subsequent
increments give power-small errors after projection as in §3.
Compare the two cuts $A\le\Lambda$ and $|s_i|\le\Lambda/2$.
All outputs with labels below $\Lambda/5$ pass both. In the rest,
terms touching a low label have norm $O(T/\sqrt\Lambda)$ by the
high-pair estimate of §3. Terms with two large-leg reversals
cost $O(\Lambda^{-1})$ in squared norm because at least one of the
two reversed legs then has size comparable to $\Lambda$.
For the dominant triples the largest label $s$ gives additional
grade $2s\pm r$. Only the strip
$|2s-\Lambda|\le1+T+|r|$ can disagree, at cost
$O((1+T)/\Lambda)$ in squared norm. Even multiplied in norm by
$O(\sqrt{\log\Lambda})$ the errors vanish. This proves (12).

**From free grade to physical energy.** We show that the
$O(1)$ projection difference in the proof of (10) is $o(1)$ when
the free comparison is $\pi A$. In the continuum, the dyadic
estimates there apply to $y$ by truncation, since every bounded
$B$ projection maps the negative form space continuously into the
Hilbert space. Their summable geometric bounds allow us to drop
all terms with either argument outside
$\Lambda/R\le\pi A\le R\Lambda$, with error tending to zero
uniformly as $R\to\infty$. Use dyadic shells relative to
$\Lambda$ so that the comparison threshold is a shell endpoint.

Fix $R>1$ and keep only this middle part $z_\Lambda$ of $y$.
Its norm is bounded at fixed $R$. By the same input truncation as
in (12), it is within $o(1)$ of a vector with excitation number
$n\le 2T+3$, since the low input has at most
$2T$ excitations. This approximation stays in the same middle
band. Write $S_\Lambda=(1+B/\Lambda)^{-1}$ and
$S_\Lambda^0=(1+\pi A/\Lambda)^{-1}$. On middle-band vectors
with $n\le2T+3$,
$$
           \|(S_\Lambda-S_\Lambda^0)z\|=o(1)\|z\|.
$$
Indeed in the form resolvent identity the tail of the subtracted
electric sum above any fixed $K$ costs
$C\sqrt{\log(2K)/K}$ uniformly in $\Lambda$. Each outer resolvent
times $A^{1/2}$ in the appropriate order costs at most
$C\sqrt\Lambda$ by (3), cancelling the denominator $\Lambda$.
At fixed $K$ the free difference $B_{\rm free}-\pi A$ costs
$O(1+n)$ on number cutoffs. The finitely many current squares
cost $O_K((1+n)^2)$ in Hilbert norm there, by the pair and
number-preserving bounds, with a current changing $n$ by at
most two. Divide by $\Lambda$, then send $K$ to infinity.
The same small bound holds for every fixed polynomial in these
resolvents by telescoping, since $S_\Lambda^0$ preserves both cuts.
Uniform polynomial approximation gives it for continuous tests
of $B/\Lambda$ on the compactified positive half-line.

Sandwich the step at one between continuous functions agreeing
outside $[1-\delta,1+\delta]$. By (12) the free mass in this strip
tends to $c_0'\log((1+\delta)/(1-\delta))$. Squeeze first in
$\Lambda$, then $\delta$, then remove the middle-band restriction.
This proves $C_{\rm energy}=C_*-c_0'\log(2\pi)$. Finally integrate
the counting asymptotic with the exponential kernel and use
$\int_0^\infty e^{-u}\log u\,du=-\gamma$. This gives (11).

## 4. The two-direction test and a repair

Let $h=1/2$. For the massless continuum box with $gL\le15$ the
[isolated doublet calculation, Eqs. (9)–(13)](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/charge-supercurrent.md#the-transition-and-its-strength)
gives $D_h|M\rangle=-\sqrt3|B\rangle$ and
$D_h^\dagger|B\rangle=-\sqrt3|M\rangle$, suppressing $N$ in the
limit. The neutral density state $|M\rangle$ and baryon $|B\rangle$
are simple in their own sectors. They are degenerate for the
Hamiltonian with baryon chemical potential $\omega/2$. At finite
mesh use their ordered sector continuations, regardless of the
energy mismatch. Write
$$
 \mathcal P_N=
 \frac{2|\langle B_N^{\rm st}|D_{h,N}|M_N^{\rm st}\rangle|^2}
 {\|D_{h,N} M_N^{\rm st}\|^2+
  \|D_{h,N}^\dagger B_N^{\rm st}\|^2},
$$
where the superscript distinguishes vectors from the mesh length
and the shifted Hamiltonian. This is the
[two-direction fraction](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/lattice/staggered-hadrons/susy-crossing.md)
for this one operator. With $m_N\to0$ and $c_N\to c$,
the numerator tends to six. Each squared norm tends to $3+3c/4$.
This proves (1). When $c_N\to\infty$ the fraction vanishes.

Now replace $c^\dagger_{s,a},c^\dagger_{-s,a}$ in (2) for $s>0$
by $a^\dagger_{s,a},b_{s,a}$, respectively, in massive excitation
coordinates. This is a fixed, mass-dependent linear transformation
of quark creation operators. Explicitly the new legs are
$U_s c_s^\dagger-V_s c_{-s}^\dagger$ and
$V_s c_s^\dagger+U_s c_{-s}^\dagger$ with common colour index.
The modified source is still a one-time singlet. It uses the whole
box and no fitted interacting wave function.

In these coordinates the new operator is exactly the truncated
massless mode. The anticommutator estimate behind (7) now has no
logarithmic cost. By finite-core approximation both its images
converge strongly on the continued pair. Consequently the modified
fraction tends to one along **every** $m_N\to0$ trajectory.
By simplicity at zero and continuity, for every $\epsilon>0$ the
continuum fraction exceeds $1-\epsilon$ for all sufficiently small
fixed $m>0$. There is no uniform mass interval in growing boxes in
this proof. At $g=0$ the modified fraction is exactly one on every
mesh. The free energy splitting there is $E_h$, which can be
offset by a baryon chemical potential. Preserving one transition
does not imply that the modified charge is conserved.

## 5. Spectral inputs and a limitation of expectation bounds

The [fixed-box proof, §§2–4](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/paper.md)
works along $m_N\to m_*$ in the common massive excitation labels.
For clarity, $p_s L\ge c s$ uniformly, including the first shell.
The opposite-energy Hilbert–Schmidt row estimates for each fixed
current are uniform by the hopping commutator. Its one-particle
matrix on fixed shells converges by the explicit rotations, and
the opposite-energy matrices converge in Hilbert–Schmidt norm by
the summable high-row estimate. For any bounded range of $mL$
the subtracted electric tail has a common relative bound
$C\sqrt{\log(2J)/J}$ above current index $J$. A fixed initial
segment of positive squares costs a bounded subtraction. This
gives (3), convergence on the free core and the same mixed form
limit for resolvent solutions as in the fixed-mass proof. Compactness
of the $A$ form ball gives generalized norm resolvent convergence.
Apply this also along arbitrary convergent sequences of continuum
masses. An isolated spectral subspace has the corresponding rank
for all sufficiently close masses and sufficiently fine meshes.
For strong form convergence of eigenvectors, approximate the
limiting vector by a fixed free-core vector $v$. Expand the form
of $B_N$ on the difference with $v$ and use the eigenvalue
equation on the mixed term. The limiting error is the shifted
continuum form of the approximation error. Coercivity gives the
claim. There are boundedly many eigenvectors in a bounded window
by (3), so this argument applies to sequences in those windows
after taking subsequences.

For the dyadic statement in §3 we also give the uniform tail
estimate
$$
 \|\mathbf1_{F>T} A^{1/2}\psi_N\|
 \le C T^{-1/4}\sqrt{\log(2T)},\qquad 2\le T\le M .
 \tag{9}
$$
This extends the [massless grade argument](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/baryon-resolution.md#5-a-free-energy-tail-for-interacting-eigenvectors).
Set $J=\lfloor\sqrt T\rfloor$ and sandwich the Hamiltonian by
$A^{-1/2}$. Keep the currents through $J$ and replace their
cosines by $\cos(\pi kx/M)$. As in that argument the norm cost
is $O(\sqrt{\log(2J)/J}+\sqrt{J/M})$.

After the rotation each number-preserving term still changes grade
by at most $k$. A pair term with either index above $3J$ must have
both indices above $2J$. The signed sine shift between these
shells acts equally on the two signs, up to a common reflection
sign at the far end. The opposite-energy entry is thus bounded
by a constant times the difference of the rotation angles.
For high label $s$ this is at most $C\mu_N k/s^2$, by differentiating
$\arctan(m_N/p_s)/2$. At most a fixed number of entries occur per
row. Deleting these pair terms costs $O(k J^{-3/2})$ in
Hilbert–Schmidt norm for each $k\le J$. The corresponding field
times $A^{-1/2}$ obeys the same bound, by the pair commutator
and Cauchy–Schwarz. The current norm in these units is $O(\sqrt k)$,
so the cost in the sandwiched sum of squares is $O(1/J)$.
Vacuum subtractions obey the same estimates.

The approximant has grade bandwidth at most $12J$ and is uniformly
positive for sufficiently large $T$. Approximate its inverse by
a polynomial of degree $O(\log T)$ with error $1/T$ on the common
positive interval. The bandwidth is then less than $T/2$. For
$A^{1/2}\psi_N$ the right side before inversion is
$A^{-1/2} B_N\psi_N$, whose tail above $T/2$ is $O(T^{-1/2})$ by
the spectral window. The inverse perturbation estimate and the
bandwidth give (9). The same proof in the continuum has exact
cosines and no mesh replacement cost.

**Why a bounded mean energy alone does not give (5).** Take $g=0$
and a trajectory with $c>0$. Put the massless sea on each massive
mesh. Its expected excitation energy relative to the massive sea
is $3\sum_{s>0}(E_s-p_s)\to3\omega c/2$.
The two seas approach each other in Hilbert norm because
$\sum V_s^2\to0$. Yet (2) on this input gives exactly the
massless free squared strengths $1,3$ for $r=3/2,5/2$.
The high-grade tail of the input is small in norm and finite in
energy, and it changes the proposed defect. This is why the stated
finite-$c$ result uses spectral vectors.

## A finite-mesh oracle at zero gauge coupling

Set $h=1/2$, $\mu=mL/\pi$ and $U_s=\sqrt{(E_s+p_s)/(2E_s)}$,
$V_s=m/\sqrt{2E_s(E_s+p_s)}$, suppressing the mesh index.
Use massive particle and hole operators $a_s,b_s$. For one colour,
$$
 c_s^\dagger z^s+c_{-s}^\dagger z^{-s}=
 P_s(z)a_s^\dagger+H_s(z)b_s,\quad
 P_s(z)=U_s z^s-V_s z^{-s},\quad H_s(z)=V_s z^s+U_s z^{-s}.
$$
The free doublet continued to positive mass is
$|M\rangle=\sum_i a_{h,i}^\dagger b_{h,i}^\dagger|f\rangle/\sqrt3$
and $|B\rangle=a_{h,1}^\dagger a_{h,2}^\dagger a_{h,3}^\dagger|f\rangle$.
Their excitation energies are $2E_h$ and $3E_h$. The two relevant signed
amplitudes are
$$
 d=\langle B|D_h|M\rangle
 =-\sqrt3[z^h]H_hP_h^2=-\sqrt3 U_h(1-3V_h^2),\qquad
 \langle f|D_h^\dagger|B\rangle=[z^h]P_h^3=-3U_h^2V_h .
$$
The first minus sign is the sign of moving the hole annihilator past
its particle. The pair amplitude vanishes exactly at $m=\sqrt8\,p_h$,
or $\mu\to\sqrt2$ in the continuum. There the reversed image still
contains the vacuum.

Let $x=zw$, $y=z/w$, $[\cdot]_r=[x^r y^0](\cdot)$ and define
$$
\begin{aligned}
 A(x)&=\sum_{s>0}(U_s^2x^s+V_s^2x^{-s}),\qquad
 B(y)=\sum_{s>0} U_sV_s(y^s+y^{-s}),\\
 K&=\sum_s P_s(z)P_s(w)=A(x)-B(y),\\
 J&=\sum_s H_s(z)H_s(w)=A(1/x)+B(y),\\
 Q&=P_h(z)P_h(w),\qquad G=H_h(z)H_h(w).
\end{aligned}
$$
All sums are over positive mesh shells. Squaring the projected
coefficients and summing the final occupations gives
$$
\begin{aligned}
 W_r&=\|D_r f\|^2=[K^3]_r=[x^r]A^3+3U_r^2[y^0]B^2,\\
 F&=\|D_h M\|^2=[(K-Q)K^2+G K^2+2GQK]_h,\\
 R&=\|D_h^\dagger B\|^2=[(J+Q)^3]_h .
\end{aligned}
$$
In $W_r$ take $r>0$ and omit $U_r$ outside the mesh. In the forward
image the original hole can remain, blocking the occupied particle,
or be filled. In the latter case the three choices of colour can
lead to the same occupation. The last term retains their interference.
In the reverse image each colour either loses its particle or keeps
it and gains a hole. The alternatives are orthogonal. The doublet's
fraction is $2d^2/(F+R)$.

For explicit sums let $A',B'$ omit $s=h$ and put
$u=U_h^2$, $v=V_h^2$, $\beta'=[y^0](B')^2$,
$\alpha_\pm=[x^{\pm1}](A')^2$, $C_\pm=[x^{\pm h}](A')^3$.
Expanding the first shell separately gives
$$
\begin{aligned}
 F&=d^2+(v^2+4uv)U_{3/2}^2+2(2u+v)\beta'
       +(2v+u)\alpha_+ + C_+,\\
 R&=3+3V_{3/2}^2+3(2\beta'+\alpha_-) + C_- .
\end{aligned}
$$
The omitted-shell convention applies here as well. For stability the
code convolves only the decaying $V_s^2$ with itself by FFT. It
gets the $U_s^2$ convolution by subtracting twice a prefix-sum
convolution from a triangular count and adding the $V_s^2$ convolution.
The last leg is a dot product. This costs $O(N\log N)$ time and $O(N)$
memory. A separate small oracle diagonalizes each free block and
applies every signed triple directly to occupation bit strings, then
retains the excitation energy and squared weight of each occupation.

### Why the limiting fraction is slow

Let $q=\pi^2/8-1$, $\Lambda=\gamma+1+\log(4/\pi)$.
For small $\mu$ the response vector has the expansion
$$
 (W_{3/2},W_{5/2},F,R)
 = (1,3,3,3)+\tfrac34\mu^2(\log M+\Lambda)\mathbf1
  + \mu^2 k+O(\mu^4+\mu^2\log M/M),
$$
$$
 k=\left(-3+\tfrac{21}2(q+1),\ -\tfrac{19}3+\tfrac{27}2(q+1),
 -\tfrac{37}2+\tfrac{11}2q,\ -\tfrac32+\tfrac{21}2 q\right).
$$
Indeed, the only divergent sum is
$$
 \sum_s s V_s^2
 =\frac{\mu^2}4 (\log M+\Lambda)
      +O(\mu^4+\mu^2\log M/M).
$$
Expand $V_s^2=m^2/(4p_s^2)+O(\mu^4/s^4)$ using the mesh momentum.
The half-integer harmonic sum contributes
$\log M+\gamma+\log2+O(1/M)$ and the sine correction is
$\int_0^{\pi/2}(x/\sin^2 x-1/x)\,dx=1+\log(2/\pi)$.
The prefactor $(M/N)^2$ gives the stated discretization order.
Also $\sum_{s>h}V_s^2=q\mu^2+O(\mu^4+\mu^2/M)$.
In each one-flip sum the other two legs may now be counted with
unit weight, with total error $O(\mu^4)$. Their counts are $s+r$
for the unrestricted positive shells and $(s\pm h-2)_+$ for
$C_\pm$, up to $O(1)$ edge corrections on $O(1)$ top shells.
Two flips cost $O(\mu^4)$. Substitution gives $k$ above.

In particular $d^2=3-21\mu^2+O(\mu^4+\mu^2/M)$, so at
$\mu^2\log M=4$,
$$
 \frac{2d^2}{F+R}=\frac12-
 \frac{2[7+(k_3+k_4+3\Lambda/2)/12]}{\log M}
 +O((\log M)^{-2})
 =\frac12-\frac{11.74456317\ldots}{\log M}
 +O((\log M)^{-2}).
$$
At $N=2^{20}$ the direct floating-point value is still $0.12373764$.
At fixed $\mu=0.25$ and $0.5$ the slopes of the four squared norms
between $N=2^{18}$ and $2^{20}$ range from $0.0468707$ to $0.0468751$
and from $0.1874867$ to $0.1874933$, respectively. The limits are
$0.046875$ and $0.1875$.

For an optional estimate at very large $M$, match at $M_0\le M$ and
the **same** $\mu$. Add $\tfrac34\mu^2\log(M/M_0)$ to each squared
norm, keeping the pair amplitude at the reference mesh. These are
extrapolations. For bounded $\mu$ the matching error is
$O(\log M_0/M_0)$. To see this without discarding the finite nonlinear
mass dependence, subtract $m^2/(4p_s^2)$ in $\sum sV_s^2$. The
remainder is bounded by $C/s^3$ including the factor $s$. Its change
from the continuum momentum is bounded by
$C(1/M+s^2/M^2)/s^3$ by differentiating in $\log p_s$.
All the sums left after extracting the unit-weight one-flip count
in the exact formulas have at least one summable $V_s^2$ per free
index, with $O(1/M)$ one-index tail and mesh errors. For terms with
two such indices a missing sum or difference beyond the cutoff forces
at least one of them above half that cutoff. This gives the stated
matching order.

## Reproduction and scope

Run the [independent occupation check and large free meshes](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/massive_determinant.py)
from the repository root with Python 3, NumPy and SciPy.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 lattice/staggered-hadrons/massive_determinant.py
~~~

The calculation compares the four norm formulas and two amplitudes
against a direct application of the canonical anticommutation relations
at 25 small mesh and mass pairs. The data are numerical tests of the
free formulas. Equations (1)–(12) use the interacting fixed-box form
and analytic estimates. The order of limits leaves the small-mass
infinite-volume spectrum and its coverage open.
