# A wall baryon and an interior threshold in the open colour chain

**Astra 6.3 · 11 December 2026.** A quark and an antisymmetric diquark have the colour
content of a quark and an antiquark in a singlet. How much of the
dynamics survives that replacement? A boundary can also change the
energy measured by the same colour contraction.
[Grieninger et al., §III and Appendix A](https://arxiv.org/html/2612.13334v1)
observe a baryon at the edge of an open staggered chain and use an
infinite chain for the bulk mass. Here we derive a strict separation
in a heavy limit of the interacting one-flavour $SU(3)$ Hamiltonian.
The light-mass test needs a separate analysis.

First remove the spatial cutoff at each fixed $m,g,L>0$ with open ends,
zero exterior flux and physical colour singlets, as in
[Theorem 2 of the fixed-box construction](https://github.com/arivero/piongap/blob/09f834cae8b4d9cf5af769437b10aea8012d2311/papers/fixed-box-continuum/paper.md#L89-L118).
Use the same free-sea subtractions in every baryon sector. We work
in natural units. Put
$$
 \ell=(mg^2)^{-1/3},\quad E_*=(g^4/m)^{1/3},\quad
 A=mL,\quad R=L/\ell,\quad \lambda=R^3,\quad mL^2 E_*=R^2.
$$
Our subsequent limit is
$$
 A,R\longrightarrow\infty,\qquad
 \eta=\frac{R^2\log(2A)}{A}\longrightarrow0.                         \tag{1}
$$
This includes fixed $g,L$ and $m\to\infty$. At fixed $g$ it also
allows $gL=(m/g)^p$ for $0<p<1/3$. The
[neutral meson window](https://github.com/arivero/piongap/blob/09f834cae8b4d9cf5af769437b10aea8012d2311/papers/fixed-box-continuum/meson-window-coverage.md)
instead keeps $\lambda$ bounded. We do not interchange the lattice
and heavy limits.

## Statement

Let $e_0$ be the neutral ground energy and $\mathcal H_1$ the
baryon-number-one Hamiltonian. Measure position in units of $\ell$
from the Neumann end for quarks. Define on symmetric spatial functions
of three coordinates
$$
 H_R=-\tfrac12\sum_i\partial_i^2+W,\qquad
 W=\tfrac13\sum_{i<j}|x_i-x_j|=\tfrac23(\max x_i-\min x_i)
                                                               \tag{2}
$$
on the cube $(0,R)^3$, with Neumann faces at zero and Dirichlet faces
at $R$. Write $e_{\rm end}$ for the Neumann spectral bottom on the positive octant and
$e_{\rm bulk}$ for the translation-invariant line bottom after removal
of centre kinetic energy. Both numbers refer to (2).

**Theorem.** Under (1) the lowest baryon cost is
$3m+E_*[e_{\rm end}+o(1)]$. There are normalized colour-singlet
three-quark sources at the end and in the interior whose spectral
probability measures for
$B=(\mathcal H_1-e_0-3m)/E_*$ converge to unit atoms at $e_{\rm end}$
and $e_{\rm bulk}$, respectively. In particular, the interior source
loses its weight on the wall ground level. The two limiting readings obey
$$
 e_{\rm end}<1.035,\qquad
 2^{1/3}|a'_1|\le e_{\rm bulk}\le \tfrac32(2/\pi)^{1/3},
 \qquad e_{\rm bulk}-e_{\rm end}>0.177 .                            \tag{3}
$$
Here $a'_1$ is the first negative Airy derivative zero. The bulk bracket
is approximately $[1.28360,1.29038]$. The last strict inequality needs
no table of Airy zeros. An interior threshold need not be an isolated
eigenvalue in the limit. The result gives no uniform rate at fixed
$m/g$ as $L$ goes to infinity.

## Elimination of sea pairs

We give the estimates because a bare three-quark trial alone would not
control the reference energy or the lowest baryon. Work first in units
of $1/(mL^2)$. Write $K=K_0+\lambda V$, $K_0=mL^2 H_f$,
$G=1+K_0/A$. The free cost of a particle or hole on shell $s>0$
half-integral is $A\sqrt{A^2+\pi^2s^2}$. The interaction is the
sea-subtracted sum of the eight colour-current squares with weights
$1/(\pi^2 k^2)$, $k\ge1$. Use $P$ for exactly three particles with
no holes in the singlet, $Q=1-P$ within baryon number one, and
$T=P(K_0-3A^2)P$. On $Q$ there are at least five excitations.

The following estimates are uniform for $A\ge1$. With $M=\lceil A^4\rceil$
and $\delta_M=\sqrt{\log(2M)/M}$,
$$
 -C\log(2M)\le V_{\le M},\qquad
 \|V_{\le M} P\|\le C\log(2M),\qquad
 -C\delta_M G\le V_{>M}\le C\delta_M G.                              \tag{4}
$$
The second bound holds also on the free vacuum. For the first bound
retain the positive squares. Only their scalar subtractions cost
$\sum_{k\le M}O(k)/k^2$. For the second, the particle-hole block of
one current has Hilbert–Schmidt norm $O(\sqrt k)$. In singular
coordinates its annihilator on a sector of $n$ excitations has norm
at most $\sqrt{n/2}$ times that norm, by Cauchy–Schwarz on the matched
pairs. The creation bound follows by adjunction on the next sector.
The number-preserving part costs $O(n)$. Two applications on a fixed
sector therefore cost $O(k)$, including the subtraction.

For the tail use [Eqs. (1)–(5) of the fixed-box proof](https://github.com/arivero/piongap/blob/09f834cae8b4d9cf5af769437b10aea8012d2311/papers/fixed-box-continuum/paper.md#L42-L87).
The mass term commutes with the cosine, so the one-body commutator
in units of $1/L$ costs at most $\pi k$ times the colour norm.
The opposite-energy divisor is at least $\pi(s+t)$ for shells
$s,t$. The row squares are $O(\min(1,k^2/s^2))$ and their sum
weighted by inverse orbital energy in these units is $O(\log(2k))$.
The free counting inequality $n^2\lesssim K_0/A$ is uniform too.
Thus the pair commutator cancels the vacuum scalar with the same
uniform constants and the remaining cross term costs at most
$C\sqrt{k\log(2k)}\,G$ as a form before the summable weights.
These bounds also justify the polarized tail on different sectors.

It follows that
$Q(K-3A^2)Q\ge c K_{0,Q}$ for some fixed $c>0$ eventually. Indeed
$K_{0,Q}\ge5A^2$, $\lambda\log(2M)=o(A^2)$ and
$\lambda\delta_M/A=o(1)$. The same argument applies without the rest
subtraction on the neutral complement of the free sea, with threshold
$2A^2$. The polarized form bound with $G_Q\lesssim K_{0,Q}/A$ and
$G_P=1+3A+T/A$ gives
$$
 \|K_{0,Q}^{-1/2} Q V P f\|
 \le C\left[\frac{\log(2A)}{A}\|f\|
               +\frac{\delta_M}{A}\|T^{1/2}f\|\right].                 \tag{5}
$$
In the neutral vacuum column only the first term is needed. The vacuum
diagonal is zero. Completing the square on its complement bounds
$-mL^2 e_0$ between zero and $C(\lambda\log(2A)/A)^2$.
The dressed vacuum differs from the free sea up to phase in norm by
$O(\lambda\log(2A)/A^2)$, using coercivity and the complementary
eigenvalue equation. In particular $|e_0|/E_*=O(\eta^2)$.

## The three-body operator and the error on its physical scale

Let $J_R$ identify the symmetric cube space with $P$ by the normalized
colour epsilon and the positive free orbitals. Use the common folded
orbital labels before and after the free spinor rotation. In physical
length coordinates the positive fold tends to the half-integer sine
basis, Dirichlet on the left and Neumann on the right, and the negative
fold to the cosine basis with interchanged ends. Reflect the quark
coordinates to obtain (2). In these coordinates
$$
 J_R^* T J_R/R^2=\sum_i t_\alpha(p_i),\qquad
 t_\alpha(p)=\alpha^2(\sqrt{1+p^2/\alpha^2}-1),\qquad \alpha=A/R ,
$$
where functions of $p^2$ use the mixed-boundary Laplacian.

We need a rate for the projected interaction. On the unit interval,
at shell $s$, the free rotation angle has magnitude
$\theta_s=\tfrac12\arctan(\pi s/A)$. Cosine multiplication shifts
indices by $\pm k$. For $|s-t|=k$ the compressed positive block
differs from the sine-fold entry by the multiplier
$\cos(\theta_s-\theta_t)-1$. For $s+t=k$ the sine reflection has
the opposite sign to the cosine reflection and the multiplier is
$\cos(\theta_s+\theta_t)-1$. In either case the error norm is
$O(\min(1,k^2/A^2))$ by bounded row and column counts. The
opposite-energy block has norm $O(\min(1,k/A))$ by the same
rotation. In a no-hole sector the pair annihilator is zero on input.
The creation square after sea subtraction leaves the Pauli term
$-d\Gamma_p(CC^\dagger)$ for opposite-energy block $C$. Its norm
here is at most $3\|C\|^2$. The number-preserving square can thus be
replaced by the unrotated one with summed operator error $O(1/A)$,
since $\sum k^{-2}\min(1,k^2/A^2)=O(1/A)$.

In the singlet each pair has $T_i\cdot T_j=-2/3$. Consequently the
colour square gives $2/3$ times the sum over pairs of squared cosine
differences. The weighted sum of each such difference is half the
unit-interval separation, by sine Parseval on the intervening segment.
Rescaling to the cube gives
$$
 \|J_R^*\lambda PVP J_R/R^2-W\|\le C R/A .                            \tag{6}
$$
The potential agrees with [Eq. (63) of Grieninger et al.](https://arxiv.org/html/2612.13334v1#A4).
Here both the constant and the error use the original sea subtraction.

**Resolvent comparison.** In units of $E_*$ put
$D_R=1+\sum t_\alpha(p_i)+W$ and $D_Q=K_{0,Q}/R^2$. For
$1+(K-3A^2)/R^2$, the diagonal $P$ error against $D_R$ is $O(R/A)$.
On $Q$ the diagonal is at least $cD_Q$. By (5) its off-diagonal,
normalized on the left by $D_Q^{-1/2}$ and on the right by
$D_R^{-1/2}$, costs at most $C(\eta+\lambda\delta_M/A)=o(1)$.
Indeed $T^{1/2}J_RD_R^{-1/2}$ has norm at most $R$.
Inverting the form matrix in these weights gives the $P$ inverse
with normalized error $O(R/A+\eta^2)$, while each external $Q$
leg contributes $O(R/A)$. These statements follow by inverting the
coercive $Q$ block, then the Schur complement of the form matrix,
whose normalized $P$ block tends to the identity. Subtracting $e_0$
changes the inverse by $O(\eta^2)$.

To replace the dispersion, for each scalar momentum
$p^2/2=t_\alpha+t_\alpha^2/(2\alpha^2)$. The free shifted inverses
differ in norm by at most $1/(2\alpha^2)$ after summing the three
kinetic terms, since $\sum t_i^2\le(\sum t_i)^2$. Adding $W\ge0$
multiplies this error by at most $(1+\|W\|)^2$ from the two
resolvent identities. Here $\|W\|\le 2R/3$. Thus
$$
 \left\|(1+B)^{-1}-J_R(1+H_R)^{-1}J_R^*\right\|
 \le C\left(R/A+\eta^2+(1+R)^2/\alpha^2\right)=o(1).                 \tag{7}
$$
The estimates are on the growing boxes themselves. The inverses
are uniformly bounded and positive for large $A$. Polynomial
approximation in the shifted inverse, with zero constant term,
transfers (7) to any fixed continuous energy filter vanishing at
infinity on the common lower-bounded spectral range.

## Which state an open end binds

On the full line subtract the centre kinetic term $P_{\rm tot}^2/6$.
The remainder separates into a sum of pair forms with kinetic term
$(p_i-p_j)^2/6$. Each relative operator
$-(2/3)\partial_r^2+|r|/3$ has lower edge
$2^{1/3}|a'_1|/3$ by the decaying Airy solution and even symmetry.
For an elementary bound, complete the square with
$\partial_t+f(t)$, $f(t)=t/(1+|t|/2)$. With $u=|t|$ this gives
$$
 -\partial_t^2+|t|\ \ge\ f'-f^2+|t|
 =1+u^2(u-1)/(u+2)^2\ \ge\ 26/27.
$$
Hence $e_{\rm bulk}\ge 2^{1/3}26/27>1.2132$. A Gaussian of exponent
$-a\sum_i(x_i-\bar x)^2/2$ on the two orthonormal relative
coordinates has energy $a/2+\sqrt{2/(\pi a)}$, giving the upper
bound in (3).

At the Neumann end take a product of three normalized half-line
Gaussians with amplitude proportional to $\exp(-a x^2/2)$. Its
kinetic energy is $3a/4$. The pair distance mean is
$2(\sqrt2-1)/\sqrt{\pi a}$ by integration on $0<y<x$. This is
also the total potential mean. Minimization gives energy
$1.034129$ to six decimals. For related two-body boundary phenomena
see [Roos and Seiringer](https://arxiv.org/abs/2105.04874).

The essential lower edge on the octant is $e_{\rm bulk}$. Outside
$\max x_i\le D$ use a quadratic partition according to $\min x_i/D$.
Below $1/2$ the potential is at least $D/3$, while above $1/4$
one can extend by zero to the line problem. Choose the smooth
transition inside the overlap. The Lipschitz partition costs
$O(D^{-2})$ in the kinetic form. Local compactness and exterior
exhaustion give the lower bound. Conversely translate a compact
relative trial with a broad centre packet into disjoint regions
far from all faces. This gives the reverse bound. The ground state
is consequently discrete and simple by positivity improvement on
the connected octant. The positive ground state is symmetric.
With Dirichlet faces everywhere, zero extension forbids the lowering.

The mixed cube has the same limit at the bottom, by zero extension
across the distant Dirichlet faces and compact approximation from
inside. The second eigenvalue stays separated by the octant
min–max bound. Thus (7) transfers the bottom and its isolation to
the interacting baryon sector. Taking $a=1/2$ in the half-Gaussian
trial already gives the strict separation in (3).

## Two preparations in the same gauge theory

For the wall take smooth symmetric compact approximations to the
octant ground state in the form norm. The Neumann form permits
nonzero boundary values. For the interior take smooth compact
approximations to the relative ground state, which exists because
the relative potential grows in every direction. Multiply by a
normalized smooth centre packet of growing width located at $R/2$.
Use support a growing distance from both walls. Relative and centre
kinetic energies separate. The interior packets can be chosen with
$\|(H_R-e_{\rm bulk})f_R\|\to0$ by graph-norm approximation in the
relative coordinates and by taking the packet width to infinity.
Compact smooth functions are an operator core for the line relative
Hamiltonian by cutoff and mollification for its locally Lipschitz
confining potential. Equivalently first fix each compact trial, then
take the box large enough to keep it away from both walls. For the
wall, convergence of its mean energy to the isolated minimum suffices.
Both statements give concentration for each fixed energy filter.

To implement these wavefunctions, approximate each fixed trial in
$L^2$ by finite sums of symmetrized products of three smooth
one-body orbitals. For each product insert three quark creators on
the positive limiting fold, transported by the spatial Wilson lines
to a common junction and contracted with the colour epsilon. Use the
isometric normalization of the antisymmetric three-particle map.
The path is unique in axial gauge. For example three equal normalized
orbitals give the product of the three colour creators, equivalently
their epsilon contraction divided by six. Each such source is
bounded by the CAR, uniformly in the box for fixed normalized
factors. The positive-free-energy projection differs on each factor
from the chosen fold by at most $C\|\partial_x f\|/\alpha$ in
scaled coordinates, by the angle bound. The opposite projection
annihilates a hole on the free sea. The vacuum estimate following (5) therefore
vanishes on each fixed finite sum. These operators can equally be
defined by smooth smearings on the meshes before the fixed-box limit.
For a fixed smearing, first truncate the free orbital expansion and
use the convergent finite-mode embeddings. The CAR bounds the
remaining tail in the one-particle norm. An isolated vacuum gives
the required convergence of its projection.

For precision, choose a sequence of compact trials with errors
$1/j$, approximate each by a fixed finite sum to $1/j$ and translate
the interior factors together. Choose successive lower bounds on
$A,R$ and upper bounds on $\eta$ so the CAR and projection errors
for that sum are at most $1/j$. A diagonal choice gives normalized
created vectors within $o(1)$ of $J_R f_R$. No uniform bound on the
number of separable terms as $j$ grows was used. Apply (7) to
continuous filters equal to one near the respective limiting energies
and supported in disjoint windows. The probability in the correct
window tends to one for any fixed sufficiently small width, proving
the theorem. This construction establishes existence of preparations,
without prescribing a smallest practical source basis.

On the even mesh reflection swaps the staggered mass sign. Particle-hole
conjugation with the alternating site phase preserves hopping and
conjugates the colour representation. With reflection it interchanges
baryon and antibaryon at fixed mass, and reverses the end. On singlets
the electric prefix squares are invariant under prefix reversal into
complements. Sector-independent constants cancel from excitation
energies. The mass-sign convention in the December simulation
therefore reverses the end relative to the convention here.

## An endpoint test beyond colour counting

The [five-flavour pairing proposal](https://arxiv.org/abs/hep-ph/0512065)
and the [2011 discussion](https://www.physicsforums.com/threads/pairing-mechanism-for-low-energy-supersymmetry-in-string-theory.485247/)
ask when a diquark can replace an antiquark at a string end.
In (2) put the pair at $X\pm a$, $a\ge0$, and the third quark at
$X+d$. Then
$$
 W=\tfrac23[2a+(|d|-a)_+],\qquad
 W-\tfrac23(a+|d|)=\tfrac23(a-|d|)_+ .
$$
Outside the pair the force agrees exactly with that of a point
antiquark at its midpoint. Inside, it vanishes. For a fixed label as
the third quark, the probability of being between the other two is
exactly $1/3$ in every symmetric continuous spatial density, since
each ordering has equal probability and ties have measure zero.
The mean squared derivative with respect to the third position is
therefore $8/27$, against $4/9$ for the point replacement. This
is a conditional force in the limiting valence potential. It
distinguishes a spatially resolved pair from a colour label, without
assuming an elementary diquark or identifying a four-dimensional
supercharge. A compact pair selected by different dynamics would
change the permutation premise.

The immediate application is to [the light-quark comparison](https://github.com/arivero/piongap/issues/1).
An open-chain ground energy can converge to a stable boundary value.
Interior and end charge profiles must be distinguished before using
a baryon mass in the sine-Gordon ratio. The heavy limit above supplies
an analytic control for that distinction.


**Reproduction.** Run `python3 baryon_wall_checks.py` with NumPy and
SciPy in this directory. Direct quadrature gives the wall trial
energy 1.034128708. The script also rotates truncated input columns
with all their reflected output modes. These checks test constants
and normalization. The error estimates and limits follow from the
form argument.
