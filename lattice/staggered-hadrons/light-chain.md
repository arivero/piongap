# Light quarks in the open colour chain

**12 December 2026.** On ten sites at $gL=10$, halving $m/g$ twice
from 0.1 gives neutral gap exponents 0.5971 and 0.6083. Both look
close to the sine-Gordon prediction $3/5$. The baryon exponents in
the same calculation are 0.5059 and 0.3368. We certify these energies
and measure how strongly wall and interior sources excite the lowest
two charged states. In the opposite order of limits, a massless
continuum box has an exact baryon gap $3\pi/(2L)$ for every coupling.
This provides a second reason to check the box dependence of a
candidate bulk mass.

The [light-quark test](https://github.com/arivero/piongap/issues/1)
is narrowed. The certificates now reach light bare masses and give
independent counts for the source measurements. They do not yet
separate the bulk masses in the spatial continuum and large-volume limits.

![Finite-box gap ratios and the excess charge of the lowest baryon. The interval widths are smaller than the symbols. Changing the length at fixed site count also changes the spacing.](light-comparison.png)

## Two gaps on the same Hamiltonian

Use even $N$, $a=L/N$, the open singlet chain with zero exterior flux
and one staggered fermion in the fundamental of $SU(3)$. Sites are
numbered from one. With $n_i=c_i^\dagger c_i$ summed over colour,
$B=(\sum_i n_i-3N/2)/3$, $\operatorname{tr}T^A T^B=\delta^{AB}/2$,
$$
 H=m\left(3N/2+\sum_i(-1)^i n_i\right)
 +\frac1{2a}\sum_{i<N}(c_i^\dagger c_{i+1}+\mathrm{h.c.})
 +\frac{g^2a}{2}\sum_{i<N,A}\left(\sum_{j\le i}c_j^\dagger T^A c_j\right)^2 .
$$
Let $E_{b,r}$ start at index zero in sector $B=b$. Measure
$\Delta_0=E_{0,1}-E_{0,0}$ and $\Delta_B=E_{1,0}-E_{0,0}$,
$R=\Delta_0/\Delta_B$, and
$\alpha_i(x)=\log_2[\Delta_i(2x)/\Delta_i(x)]$ at fixed mesh and
length, with $x=m/g$. Throughout the numerical calculations $g=1$.

The [energy certificates](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/results/light-chain.json) cover $N=6,8,10$
at both $gL=8,12$ and on the fixed-spacing line $ga=1$. At each of
the 24 parameter points the lowest two levels in each of $B=0,1$
are separately enclosed, with a lower bound for each third level.
All $|B|\ge2$ states lie above both target energies. Hence the full
first gap is $\min(\Delta_0,\Delta_B)$, with the opposite baryon
charge supplied by symmetry. On ten sites at $gL=10$ we obtain

$$
\begin{array}{c|ccc}
 x&\Delta_0/g&\Delta_B/g&R\\\hline
 .100&[.634826,.634833]&[.661534,.661541]&[.959619,.959638]\\
 .050&[.419664,.419670]&[.465873,.465878]&[.900804,.900823]\\
 .025&[.275291,.275296]&[.368881,.368886]&[.746278,.746298]
\end{array}
$$

The neutral slopes lie in $[.597110,.597141]$ and $[.608256,.608294]$,
the charged slopes in $[.505864,.505892]$ and $[.336765,.336794]$.
Even the near agreement in the neutral channel changes with resolution.
At $gL=8$, going from eight to ten sites changes the lower-mass neutral
slope from $[.50260,.50262]$ to $[.36974,.36978]$. At fixed $ga=1$,
increasing $gL$ from 6 to 8 to 10 at $x=.025$ increases $R$ from
$[.65188,.65190]$ through $[.68887,.68888]$ to $[.74627,.74630]$.
Along this line the shortest chain is closest to the conjectured bulk ratio.

## Where the baryon charge goes

In cell $j=1,\ldots,N/2$ take the expectation of
$(n_{2j-1}+n_{2j})/3$ in the charged eigenstate minus that in the
interacting vacuum. This sums to one. The local determinant
$D_i^\dagger$ creates three colours at site $i$. Use
$$
 O_f=\frac{\sum_j(-1)^{j-1}f_j D_{2j}^\dagger}{\|f\|_2},
 \quad Z_r(f)=|\langle 1,r|O_f|0,0\rangle|^2,\quad
 W_r(f)=Z_r(f)/\|O_f|0,0\rangle\|^2 .
$$
The alternating phase removes the two-site carrier. The end source
uses the last site. The interior source omits the first and last cells
and uses the weights $(1)$, $(1,1)$, $(70,99,70)$ on those remaining
for six, eight and ten sites, respectively. These approximate the
first Dirichlet sine. We also include a point source at the positive-mass
site of the middle cell, choosing the left one in a tie.

At $N=10$, $gL=12$ the last-cell excess $q$ of the lowest charged state
and fractions of the two sources satisfy the following outward bounds.
Subscripts 0 and 1 refer to the first two levels **within** $B=1$.

$$
\begin{array}{c|ccccc}
 x&q&W_0(\mathrm{end})&W_1(\mathrm{end})&W_0(\mathrm{int})&W_1(\mathrm{int})\\\hline
 .100&[.688,.689]&[.715,.716]&[.147,.148]&[.046,.047]&[.546,.548]\\
 .050&[.431,.432]&[.424,.425]&[.275,.277]&[.133,.134]&[.335,.336]\\
 .025&[.297,.298]&[.259,.260]&[.287,.289]&[.200,.201]&[.163,.165]
\end{array}
$$

At the largest mass the end source favours the lowest level, while
the interior source favours the next. At the smallest mass the
ordering of these two fractions reverses for each source and much
of the strength lies elsewhere. The [full bounds](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/results/light-profiles.json)
include both $Z$ and $W$, the source norms, and site and cell excesses
for both eigenstates. For example $Z_1(\mathrm{int})$ at $x=.1$
lies in $[.31295,.31345]$.

A fixed-size source moved inward provides a separate measurement.
At $ga=1$ on six and ten sites, the point source moves from site 4
to site 6. The distances from the two walls increase from $(3.5,2.5)$
to $(5.5,4.5)$ in units $1/g$. At $x=.1$ its $W_0$ falls from
$[.13944,.13945]$ to $[.02348,.02351]$, while the end value falls
from $[.54921,.54923]$ to $[.43074,.43078]$. At $x=.025$ the central fraction changes from $0.20329$
to about $0.077$. These are finite-chain measurements. A level can
couple to both sources.

The zero-extended envelope has cell-Laplacian momentum
$p_{\rm lap}=\|\nabla f\|_2/(2a\|f\|_2)$. With $k$ interior cells
the minimum is $a p_{\rm lap}=\sin[\pi/(2(k+1))]$.
Even with three interior cells this is $0.38268$, giving
$p_{\rm lap}/g\simeq0.319$ at $gL=12$. This is an envelope diagnostic.
Converting a source to a normalized interacting state changes its
momentum distribution. The second charged level has no established
interpretation as a bulk rest mass.

## Why the ordered levels and residues are enclosed

The [energy verifier](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/light_chain.py) uses the complete
[Gauss-singlet tableaux](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/gauss_chain.py). A sublattice sign makes all
hops nonpositive. Round each magnitude down using its rational square
and an integer square root on grid $G=2^{27}$. Round the mass and
electric diagonal terms down separately. A bound on the matrix norm of
the total error is $(2+\text{maximum row count})/G$ by row sums.
The sparse solver only proposes vectors. Round each after rescaling
its maximum entry to $2^{28}$, then enclose an eigenvalue by the
integer residual norm divided by a lower bound on the vector norm,
plus the matrix error. Disjoint intervals prove existence.

To prove ordering, shift the rounded Hamiltonian by a grid value just
above the second interval, with the matrix error allowed. The following
tests prove that at most two eigenvalues are nonpositive.

1. Keep all coordinates for six and eight sites, and the 27,000 largest
   summed squared amplitudes of the two candidates for ten sites.
   For an omitted block $C$ with coupling $-B$, verify a strictly
   positive vector $v$ with $Cv>B\mathbf1\ge0$. Scaling by
   $\operatorname{diag}(v)$ gives strict diagonal dominance. Thus $C$
   is positive definite with nonnegative inverse, by the nonpositive
   off-diagonals and a convergent diagonal splitting. The entrywise
   nonnegative response $B^TC^{-1}B$ is bounded as a quadratic form
   by the diagonal of its row sums, hence by $\operatorname{diag}(B^Tv)$.
   Subtract the latter with upward rounding of the cost.
2. Within the resulting lower matrix retain a core of $k=24,100,300$
   coordinates respectively. For the remaining block $D$ certify
   $D>\delta I$, $\delta=1/256$, by the same positive-vector test.
   With coupling $-J$, take a rounded approximate solve $Y$ and
   $R_D=DY-J$. Exactly,
   $$
   J^TD^{-1}J=J^TY-Y^TR_D+R_D^TD^{-1}R_D .
   $$
   Use the symmetric part of $J^TY$ and subtract a scalar allowance
   $\|Y\|_F\|R_D\|_F+\|R_D\|_F^2/\delta+k/G$
   from the proposed Schur complement, including entry rounding.
3. Test positivity by congruence on $k-2$ rounded columns using
   Gershgorin with the product rounding allowance. Positive definiteness
   there also proves column independence. Inertia under block elimination
   and the lower comparisons give the count. Subtract the matrix error
   from the shift for a lower bound on the exact third energy. At higher
   charge the positive-vector test alone works above both targets.
   Particle-hole conjugation with alternating sign followed by reflection
   preserves the mass, hops and link Casimirs on singlets and sends
   $B$ to $-B$. For logarithms use the positive odd series of
   $2\operatorname{atanh}((x-1)/(x+1))$ with geometric tail.

The [profile verifier](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/light_profiles.py) reads these intervals as
rational endpoints. A fresh rounded vector with residual bound $r$
at energy $e$ has sine of the angle to its target ray at most
$d=r/\operatorname{dist}(e,\text{other levels})$. Use the other interval
and the third-level floor. Undo the sublattice sign. A site has
occupation divided by three in $[0,1]$, so the error of the subtracted
density is at most $d_0+d_b$ using the vacuum and charged ray errors.
Double this bound for a cell.

The determinant in the positive tableau basis maps an empty digit to
a full one with sign $(-1)^{\text{occupation to the right}}$ up to
an overall sector phase. Fix the phase at the last site. To move an
empty site past a neighbour with $k$ quarks, the divided power
$E_{i,i+1}^k/k!$ exchanges $(0,k)$ with $(k,0)$. After insertion the
reverse hop of $3-k$ quarks exchanges $(3,k)$ with $(k,3)$.
Each exchange is an isometry on these occupations, with a unique
intermediate colour shape at the exchanged cut and positive tableau
coefficient. The determinant crosses $k$ fermions, giving $(-1)^k$.
Iteration yields the stated sign.

Distinct determinants anticommute, and at one site their
anticommutator is the sum of the empty and full projectors. Hence
$\|O_f\|\le1$. Varying one ray at a time bounds the residue error
by $d_b+d_0$, since each resulting expectation is of a positive
contraction. For the fraction, if the rounded vacuum gives squared
image norm $I$, the image ray changes by sine at most
$\sqrt{2/I}\,d_0$ by projecting onto the complement of the true image.
Add $d_b$. All scalar products in these tests use integers with
range guards. The output ends are rounded outwards.

## An exact control in the massless box

Take the [continuum box](https://github.com/arivero/piongap/blob/2d529405ceb6c9fd481dc8900499b7717996d3e7/papers/fixed-box-continuum/paper.md)
first, at mass zero. Signed orbital labels are $r\in\mathbb Z+1/2$,
with negative modes filled. The simultaneous translation $U_b$ of
all three colours by the integer $b$ is unitarily implementable
because only finitely many modes cross the sea. It commutes with
global colour and changes quark number $Q$ by $3b$. Normal ordering
on the finite excitation core gives
$$
 U_b^\dagger H_f U_b=H_f+\frac{\pi}{L}(bQ+3b^2/2).
$$
For $b>0$ the additional sea energy per colour is the sum of the
first $b$ positive half-integers in units $\pi/L$. Holes give the
same cost for negative $b$.

The one-body cosine currents are symmetric sums of signed shifts with
a colour generator. They commute with the translation, and the
normal-ordering change vanishes by tracelessness. Thus the
vacuum-subtracted electric form is unchanged. The translation between
fixed sectors preserves the free form domain by the displayed identity,
so the core calculation passes to the closed forms. The **entire**
sector $b$ spectrum is a translate of the neutral spectrum by
$3\pi b^2/(2L)$. For paired states, nonconstant smooth quark-density
cosines also have zero change because nonzero shifts have no diagonal.
The excess baryon density is $b/L$ in these modes. This statement does
not fix a staggered site profile.

In particular $\Delta_B=3\pi/(2L)$ for all $g$. The
[neutral density line](https://github.com/arivero/piongap/blob/2d529405ceb6c9fd481dc8900499b7717996d3e7/papers/fixed-box-continuum/massless-charge-tower.md)
at $\pi/L$ has ratio $2/3$ to this gap. It gives
$\Delta_0/\Delta_B\le2/3$ since other neutral levels may intervene.
Both energies scale as inverse length. This comparison is distinct
from taking $L\to\infty$ at fixed positive mass.

### A baryon source with exact massless residues

The same translation gives an observable on the folded continuum
interval. Fix the phase by creating the three colours in order at
$r=1/2$ on the free sea. With dimensionless mode normalization,
consider the chiral determinant
$$
 \mathcal D(z)=\prod_{a=1}^3\left(\sum_{r\in\mathbb Z+1/2}
 c^\dagger_{r,a} z^r\right).
$$
Interpret it first coefficient by coefficient on finite excitations.
Write $A_{k,a}$ for the normally ordered lowering shift by $k>0$
of colour $a$ and $A_k=\sum_a A_{k,a}$. For a neutral interacting
ground state $\Omega$,
$$
 \mathcal D(z)\Omega=z^{3/2}
 \exp\left(\sum_{k>0}\frac{z^k}{k}A_k^\dagger\right)U_1\Omega ,
 \qquad 0<z<1 .
$$

Indeed the commutators with $A_{k,a}$ and $A_{k,a}^\dagger$ are
$z^k\mathcal D(z)$ and $z^{-k}\mathcal D(z)$, respectively. On the
free sea the leading term is the filled $r=1/2$ triple. Factoring
out the exponential leaves a vector killed by every lowering shift.
The individual charges are one, so by oscillator completeness its
only possible component is the translated sea. Free energy grading
fixes its power of $z$. Now commute through polynomials in the
differences of the colour raising shifts. They commute with the
determinant, the common exponential and the sea translation. A
neutral singlet has zero individual charges by the Cartan constraints.
The massless factorization puts its ground state in the common
oscillator vacuum, so these relative polynomials on the free sea
approximate it in norm. The formula extends on that subspace since
the squared norm factor at fixed $z$ is finite.

The common oscillator grades above $U_1\Omega$ have energies
$(n+3/2)\pi/L$ relative to $\Omega$. Using
$[A_k,A_l^\dagger]=3k\delta_{kl}$, their squared residues relative
to the leading coefficient have generating function
$$
 \sum_{n\ge0}w_n u^n=\exp\left(3\sum_{k>0}u^k/k\right)
 =(1-u)^{-3},\qquad w_n=(n+1)(n+2)/2 .
$$
Thus the lowest mode has unit weight in this normalization. This is a
distributional chiral source with radial smearing. Identifying its modes
with the lattice determinants above would require a matching calculation.

## The bulk comparator and the absolute scale

Consider one flavour on the infinite line in the continuum, $x\ll1$,
with a gapped colour sector that decouples at the charge scale and
a regular expansion in the quark mass spurion.
[Anand et al., Eqs. (2.1)–(2.10)](https://arxiv.org/pdf/2111.00021#page=4)
match the axial anomaly to $4f^2=3/\pi$. The canonical charge field
$\Phi$ has a leading cosine of frequency $\beta=1/f$.
The quark current is $\sqrt{3/\pi}\,\epsilon^{\mu\nu}\partial_\nu\Phi$
up to orientation. A kink of size $2\pi/\beta$ carries three quarks.
The vertex dimension $\beta^2/(4\pi)=1/3$ gives exponent
$1/(2-1/3)=3/5$.

Normalize $V=\exp(i\beta\Phi)$ by its conformal two-point function
$|r|^{-2/3}$. Write the Euclidean interaction as $-\mu(V+V^\dagger)$,
$\mu=A m g^{2/3}$ to leading order, with the sign chosen by a field
translation. In [Lukyanov and Zamolodchikov, Eqs. (5)–(12)](https://arxiv.org/pdf/hep-th/9611238#page=4)
the field is $\sqrt{8\pi}\Phi$ and the squared frequency is $1/6$,
so $\xi=1/5$. Their exact sine-Gordon mass relation gives
$$
 \frac{M_B}{g}\sim
 \underbrace{\frac{2\Gamma(1/10)}{\sqrt\pi\,\Gamma(3/5)}
 \left[\frac{\pi\Gamma(5/6)}{\Gamma(1/6)}\right]^{3/5}}_{5.4999834358\ldots}
 A^{3/5} x^{3/5},\qquad
 \frac{M_n}{M_B}\to2\sin\frac{n\pi}{10},\quad 1\le n<5 .
$$
In particular $M_1/M_B\to0.61803398875\ldots$.
The same normalization predicts from their Eq. (14) that
$-m\partial_m f_{\rm sing}/M_B^2\to(3/10)\tan(\pi/10)=0.09747591\ldots$
for the singular bulk vacuum energy density after subtracting analytic
terms. This is a separate test without $A$.

**What fixes $A$?** For $O=\sum_c\bar\psi_{Lc}\psi_{Rc}$ normalized
by the microscopic mass term $m(O+O^\dagger)$, an independent matching
measurement is
$$
 A^2=\lim_{g|r|\to\infty} |r|^{2/3}g^{-4/3}
 \langle O(r)O^\dagger(0)\rangle_{m=0,\,\mathrm{bulk}} .
$$
It requires the mass operator in the same normalization on both sides.
The anomaly fixes the frequency and leaves this amplitude undetermined.

One can quantify the extra assumption in a common estimate.
[Frishman and Sonnenschein, Eqs. (4.22)–(4.26)](https://arxiv.org/pdf/hep-th/9207017#page=40)
replace the normal-ordered colour field by the identity. With
$-\operatorname{tr}F^2/(2g^2)$ and the coupling absorbed into the
connection, the electric coefficient is $g^2a/2$ in our trace
convention. Using [Blas, Eqs. (2.1)–(2.4)](https://arxiv.org/pdf/hep-th/0702197#page=4)
gives colour dimension $2/3$ and the prescription
$s^{5/3}=3d m(g/\sqrt{2\pi})^{2/3}$ for a potential
$2s^2 N_s\cos(\beta\Phi)$ in magnitude. Since
$K_0(sr)\sim-\log(csr)$ with $c=e^\gamma/2$, the normal-ordered
vertex is $(cs)^{-1/3}V$. This gives
$A=3d/(2\pi c)^{1/3}$. Taking the scale formula literally with $d=c$
gives $M_B/(g x^{3/5})\simeq7.02844$. Keeping instead the free
chiral-bilinear factor $d=c/(2\pi)$ of the review's Eqs. (2.1) and
(3.23) in the same replacement gives $2.33319$. Both numbers depend
on the frozen-colour prescription. Neither measures the long-distance
correlator above. See also [Kochergin, §3](https://arxiv.org/pdf/2405.04031#page=19)
on the normalization problem.

Power counting alone gives no error bar proportional to $x$.
For example the second harmonic has dimension $4/3$ and coefficient
of order $g^{2/3}x^2$. At the gap scale $g x^{3/5}$ its dimensionless
strength is of order $x^{8/5}$. A dimension-four derivative term
with coefficient of order $g^{-2}$, if present, would give $x^{6/5}$.
With analytic axial spurions the first harmonic's next analytic
coefficient is proportional to $m|m|^2$, a relative $x^2$.
These estimates assume regular matching and no additional soft sector.
They neither bound the coefficients nor control a wall contribution.

## A registered test for the bulk regime

[Grieninger et al., Fig. 1 and Appendix A](https://arxiv.org/html/2612.13334v1#S5.SS1)
report an extrapolated infinite-chain comparison and an end-bound
baryon on an open chain. Reflect their staggered convention to compare
the ends. The following targets are for a future certified calculation.
The rough coefficient $M_1/g\simeq1.9x^{3/5}$ read from the scale of
their figure is used only to size the boxes.

* Use $x=.1,.05,.025$ at common $gL=40,60$ as an initial volume
  screen, starting at $ga=1/4$ and halving the spacing at each length.
  Check $LM_1\ge8$ from the energies independently. At the smallest
  mass the planning estimate gives $LM_1\simeq8.31$ at $gL=40$.
  This screen confers no bound on finite-size effects.
* For a rest-energy comparison use $gL=96,144$, with a central sine
  packet of width $48/g$ held fixed as the walls recede and a separate
  end packet. Repeat with increased width and wall distance. Count levels,
  measure both residues and the excess profiles. Resolve the isolated
  interior branch and measure its dispersion and momentum distribution.
  For a relativistic one-particle branch the fractional mean energy
  excess is bounded by $\langle p^2\rangle/(2M_B^2)$. Require
  $p_{\rm rms}/M_B\le0.2$ for a 2% kinematic budget. An ideal
  zero-extended sine of width $\ell$ has $p_{\rm rms}=\pi/\ell$,
  suggesting $g\ell\ge46.73$ at the lightest mass. This does not
  control dispersion errors or leakage to other states.
* Compare the two separately enclosed bulk masses, their ratio and
  both adjacent log slopes with $0.618034$ and $0.6$. Report the
  finite-$x$ drift. A plateau in the lowest open-chain energy alone
  cannot establish a bulk limit. Require independent bounds for the
  remaining mesh, volume and state-selection errors before interpreting
  a discrepancy. For instance, fractional errors bounded by $\eta<1$
  on each mass allow a slope error of
  $\log_2[(1+\eta)/(1-\eta)]$.
* Only after this identification test the neutral poles.
  In the integrable limit the four masses in units of $M_1$ are
  $1,1.902113,2.618034,3.077684$. Only the first two are below $2M_1$.
  Stability above threshold requires separate evidence at finite $x$. To resolve the
  second one, keep the combined level and threshold uncertainty
  below the actual separation, asymptotically $0.097887 M_1$.
  A two-flavour isotriplet requires a different calculation.

The smallest proposed screen already uses $N=160$. The Weyl product
$\prod_{i=0}^{N/2-1}\prod_{j=N/2}^{N-1}(j-i+3)/(j-i)$
gives about $2.26\times10^{136}$ neutral singlets there, compared
with 731,808 at ten sites. Even one full comparison vector makes
the present method infeasible. A compressed positive supersolution
with a verified componentwise inequality could replace the full
ground-state vector. The excited level would still require an index
or complement bound. An accurate matrix-product residual alone only
locates some eigenvalue. The [fixed-box continuum theorem](https://github.com/arivero/piongap/blob/2d529405ceb6c9fd481dc8900499b7717996d3e7/papers/fixed-box-continuum/paper.md)
also leaves the needed quantitative large-box error open.

## Reproduction

Use Python 3, NumPy and SciPy, plus Matplotlib for the figure.
Reproduce the counts first. The profile calculation uses their
outward decimal intervals.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 light_chain.py --output results/light-chain.json
OPENBLAS_NUM_THREADS=1 python3 light_profiles.py > results/light-profiles.json
python3 light_comparison.py
~~~
