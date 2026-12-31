---
title: "A positive energy band from one time slice"
subtitle: "The density sum rule, bounded phase probes and a test for a Wilson transfer"
date: 12 December 2026
---

## What is measured

A nonconstant spatial profile of the quark number in the open
one-flavour colour chain has an exact continuum first energy moment
$$
                  \frac{3}{2\pi}\int_0^L |f'(x)|^2\,dx .
 \tag{1}
$$
This holds on every neutral energy eigenvector and in the neutral
Gibbs state. It holds also for the bounded phase $\exp(i R(f))$ in
a Gibbs or ground state. Here $R(f)$ is the spatially weighted
quark number on **one** time slice, and a downward transition carries
negative energy in the moment. The second moment stays finite in
the cutoff limit. These statements force a positive fraction of the
equal-time variance into a fixed strictly positive energy-difference
band, even for the first cosine and at arbitrary fixed mass and
coupling. At zero mass we compute the whole law, including a
large-volume limit for probes supported in a fixed physical interval.

The question comes from [Navstokgap's one-slice problem](https://github.com/arivero/navstokgap/issues/18).
There the field variables are spatial links on a periodic Wilson
history of pure $SU(3)$ in four dimensions. Here they are dynamical
quarks on a spatial interval in two spacetime dimensions. We give
a common sufficient test in terms of **three** equal or adjacent
time measurements. The estimate on its second difference is
substantive. A spatial sum of microscopic Wilson plaquettes can fail
even after optimizing its coefficients. The present result supplies
a comparison with a propagating colour singlet. It supplies no
lower bound on the gap of all states.

## 1. Three times suffice for a certificate

Let $H$ have discrete spectrum in the box, $\hbar=c=1$, and
$Z(\beta)=\operatorname{Tr}e^{-\beta H}<\infty$.
For a real centered multiplication operator, or more generally a
Hermitian $X$ of finite variance, let
$$
 C(t)=Z(\beta)^{-1}\operatorname{Tr}
       (e^{-(\beta-t)H}X e^{-tH} X),\qquad C(0)=1.
$$
Write $d\nu(k)$ for the sum on pairs $E_i>E_j$ of
$Z^{-1}e^{-\beta E_j}|X_{ij}|^2$ at $k=E_i-E_j$. The reversed
pair has weight $e^{-\beta k}$ times this. For a transfer with
zero eigenvalues allow an outgoing atom at infinity. For
$0<2a<\beta$, grouping the pairs gives
$$
\begin{aligned}
 D_a&=\frac{C(0)-C(a)}a
   =\int d\nu\, b_a(k)(1-e^{-(\beta-a)k}),\\
 S_a&=\frac{C(0)-2C(a)+C(2a)}{a^2}
   =\int d\nu\, b_a(k)^2(1+e^{-(\beta-2a)k}),\\
 b_a(k)&=(1-e^{-ak})/a .
\end{aligned}
$$
The zero differences drop out. Suppose $D_a\ge d>0$ and $S_a\le s$
uniformly. Set $k_0=d/4$, $k_1=8s/d$. Cauchy–Schwarz gives
$s\ge d^2$. The lower tail contributes at most $k_0$ to $D_a$.
For $ak_1\le1$, $b_a(k_1)\ge k_1/2$, so the upper tail costs at
most $2s/k_1$. At least $d/2$ of the first difference remains.
Cauchy–Schwarz on the interval with the second difference gives
$$
                   \nu([k_0,k_1])\ge d^2/(4s).
 \tag{2}
$$
This uses the original time period and no ratio of partition functions.
The same proof works in a ground state. For a complex multiplication
operator one may average the measurements for $X$ and $X^\dagger$.
At least one real component then has at least the resulting fraction
after its own centering and normalization.

In Wilson units use the inverse length $k=|E_i-E_j|/(\hbar c)$,
period $\beta=R$, one fine step $a$ and the gauge-invariant
multiplication operator on spatial links. The
[positive transfer formula, §23.3](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=266)
gives the same equations. In particular one may take $X$ to be
a real bounded function of links after *spatial* flow. To get
a fixed band through the ordered limits the two moment bounds must
be uniform first on the fine tail at fixed $R$, then along the
volume sequence. They concern local increments, as can be seen
directly from the stationary process $X_i$ on three consecutive
slices,
$$
 2a D_a=\mathbb E[(X_1-X_0)^2],\qquad
 a^2 S_a=-\mathbb E[(X_1-X_0)(X_2-X_1)] .
$$
Thus the required upper bound measures the cancellation between
adjacent increments. Bounding each increment separately by
Cauchy–Schwarz typically misses one power of $a$.

The [fixed microscopic word result](https://github.com/arivero/navstokgap/blob/3de1043f29617e979a60f9e7198524262d46d971/notes/dobrushin-uniqueness-wilson.md#fixed-microscopic-wilson-words-on-a-slice)
on the stipulated source schedules implies more here. For any
sequence of its unit-variance trials with vanishing weight on
every bounded difference range, both $D_a$ and $S_a$ diverge
on the cutoff tail. For fixed $K$ take $aK\le1$, restrict to
$k>K$ and use $b_a(k)\ge K/2$. The forward mass there has lower
limit at least $1/2$, since it dominates its reverse. Then send
$K$ to infinity. This eliminates the proposed test on that class.
The [thermal trace route](https://github.com/arivero/navstokgap/blob/3de1043f29617e979a60f9e7198524262d46d971/notes/mass-gap-obligations-lattice.md#a-one-slice-source-from-a-thermal-trace-bound)
and (2) give distinct sufficient conditions. A gauge-compatible
probe obeying the bounds in (2) in the four-dimensional interacting
theory is still needed.

## 2. Operators in the colour chain

Use the [fixed-box construction](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/paper.md)
with $L$ fixed, $N$ even, spacing $a=L/N$, hopping $1/(2a)$,
staggered mass $(-1)^j m$, $m\ge0$, and open boundary conditions.
The colour electric term is the sum of prefix Casimirs times
$g^2a/2$ with $\operatorname{tr} T^A T^B=\delta^{AB}/2$.
All following measures are on the neutral singlet sector. Use the
vacuum subtractions of that construction for the Hamiltonian.
The same estimates at zero mass follow from the half-integer
lowest mode.

For real $f$ smooth with smooth even continuation at the two
ends, set $x_j=jL/(N+1)$ and
$$
 R_N(f)=\sum_j f(x_j)(n_j-\langle n_j\rangle_{\rm sea}),
 \qquad n_j=\sum_{a'=1}^3 c^\dagger_{j,a'} c_{j,a'}.
$$
The spatial normalization chooses exact sine shifts. The cell-centred
choice $x_j=(j-1/2)a$ gives the same limits below. Write
$f=f_0+\sum_{k\ge1} f_k\cos(q_k x)$ with $q_k=\pi k/L$.
The constant is irrelevant. In the folded sine description let
$A_k$ be the normal-ordered colour-identity shift taking
$s\mapsto s-k$ on signed half-integer orbitals. Use the massive
free sea in normal ordering, and $A_{-k}=A_k^\dagger$. Define
$$
 R_k=(A_k+A_{-k})/2,\qquad T_k=(A_{-k}-A_k)/2 .
$$
For each energy eigenvector $v$ of energy $E$ the continuum
density obeys
$$
 R(f)v=\sum_{k>0} f_k R_k v \in D(H),\qquad
 (H-E)R(f)v=\sum_{k>0} q_k f_k T_k v.
 \tag{3}
$$
This is an interacting identity. In the original lattice basis
$[H_N,R_N(f)]$ is the sum of nearest-neighbour hopping currents
$$
 \sum_{j<N}\frac{f(x_{j+1})-f(x_j)}{2a}
     (c_j^\dagger c_{j+1}-c_{j+1}^\dagger c_j)
 \tag{4}
$$
because every site number commutes with the mass and the colour
charges. Insert parallel transport on the bond before fixing the
axial gauge. In particular these currents are also one-time operators.

### Passing the commutator to the continuum

In the signed sine basis the exact cosine shifts the label by
$\pm k$ with weight $1/2$ and endpoint reflections at the far ends.
The hopping is diagonal with entries
$(N/L)\sin(\pi s/(N+1))$. Its difference across a shift converges
to $\pm q_k$. The one-particle matrices of the cosine and of (4)
for this profile have respective norms at most $1$ and $q_k$ by
the bond bound. Their blocks across the massless sea have rank
$O(k)$, since only $O(k)$ levels can cross zero, with the trivial
full-rank bound for $k\ge N/2$. The massive rotations differ from
identity by a Hilbert–Schmidt operator of uniformly bounded norm
at fixed $mL$, by the bound $C mL/s$ on the rotation angle.
On the increasing label space these differences converge in
Hilbert–Schmidt norm. Consequently the opposite-energy blocks
of the observables converge in that norm at each fixed $k$.
The remaining one-particle blocks converge strongly. The sea
expectation of (4) vanishes by real antisymmetry.

With $F$ the sum of absolute labels of all particles and holes,
put $G=1+F$. Second quantization of either centered matrix
maps the free form domain to the Hilbert space, with norm bounded
by $C_{m,L}(1+k)^{3/2}$. Indeed the number-preserving part costs
the one-body norm times the excitation number, whose square is
bounded by $C F$. Pair annihilation costs the Hilbert–Schmidt
norm times the square root of the expected excitation number
on unit vectors, by Cauchy–Schwarz on the particle index. Pair
creation satisfies the corresponding bound with the vacuum term
added by the pair commutator. These estimates also give convergence
on the free core. Smooth profiles have rapidly decreasing $f_k$,
so the bounds are summable. For cell-centred sampling the
one-body differences in the density and in (4) have norm
$O_f(N^{-1})$ and Hilbert–Schmidt norm $O_f(N^{-1/2})$, by Taylor
expansion of the values and of their first differences.

A converging sequence of bounded-energy spectral vectors converges
also in free form norm by the argument of
[the massive determinant calculation, §5](https://github.com/arivero/piongap/blob/2bf06e3fea1bac57deb62c52188712821d3e8c63/papers/fixed-box-continuum/massive-determinant.md#5-spectral-inputs-and-a-limitation-of-expectation-bounds).
Approximate eigenvectors of $H$ by the full converging mesh
cluster, including any degeneracy. Both (4) and $R_N(f)$ on these
vectors therefore converge in norm. The residual from replacing
the cluster energies by $E$ tends to zero even in the free form
norm by coercivity on the cluster. Closedness under strong graph
convergence now gives (3). Explicitly, apply the embedded resolvent
of $H_N+b$ to the converging right hand side of
$(H_N+b)R_N(f)v_N=[H_N,R_N(f)]v_N+R_N(f)(H_N+b)v_N$.

## 3. A sum rule independent of the state

For a Hermitian observable $X$ let $d\mu_X$ give weight
$|\langle i|X|j\rangle|^2$ at the **signed** energy difference
$E_i-E_j$, averaged over a Gibbs law or evaluated on one initial
eigenstate. In the latter case use any normalized eigenvector.
Define $M_s=\int E^s d\mu_X(E)$ for $s=0,1,2$.
Centering changes only $M_0$. On a mesh,
$$
 M_1=\tfrac12\left\langle
 [R_N(f),[H_N,R_N(f)]]\right\rangle .
$$
The one-body matrix of the double commutator is $W_N$ with zero
diagonal and entry $-(f(x_{j+1})-f(x_j))^2/(2a)$ on each bond.
Its norm is $O_f(N^{-1})$ and its Hilbert–Schmidt norm is
$O_f(N^{-1/2})$. Hence its sea-centered field has a vanishing
bound from the free form domain to the Hilbert space.
The scalar change between massive and massless sea expectations
is also $O_{m,L,f}(N^{-1/2})$ by pairing the Hilbert–Schmidt
norm of $W_N$ with that of the difference of the two projections.

It remains to evaluate the **massless free sea** scalar. For a
finite cosine sum take $N$ large at fixed maximum harmonic. A
particle–hole pair crossing zero by $k$ has amplitude $f_k/2$,
there are $k$ such pairs per colour, and its energy tends to
$q_k$. Different $k$ give disjoint pairs. Thus
$$
                  M_1\longrightarrow
 \frac34\sum_k k q_k f_k^2=\frac{3}{2\pi}\int_0^L |f'|^2 .
$$
Pass to a smooth profile using the bound on the bond differences,
which bounds the full scalar by $C_L\|f'\|_\infty^2$, and polarize.
The cell-centred sampling changes the limit by zero. By (3)
the left side also converges to the first moment on the continuum
eigenvector. This yields (1). In particular
$M_1(R_1)=3\pi/(4L)$ even at strong coupling.

The nonzero answer comes entirely from the filled sea, although the
one-particle double commutator tends to zero in norm. This is the
current-algebra contact in the relativistic energy-weighted sum
rule. For background on the order of current regularization and
commutation see [Kurasawa and Suzuki](https://doi.org/10.1093/ptep/ptt024).
The proof uses the actual spatial regulator and the Hamiltonian
limit in the same box.

### Gibbs traces and the second moment

Shift each neutral Hamiltonian to its lowest energy, writing $H'$.
For fixed $m,g,L$ the lower form bound
$H'_N\ge c F-C$ holds uniformly with $c>0$ in energy units. The
free trace is dominated by
$$
 \operatorname{Tr}e^{-s F}\le
 \prod_{k=1}^\infty(1+e^{-s(k-1/2)})^6 <\infty\quad(s>0).
$$
Hence $\operatorname{Tr}e^{-\beta H'_N}$ is uniformly bounded at
every $\beta>0$ and converges by ordered eigenvalue convergence
and the summable majorant. The same applies with any fixed
polynomial factor in energy, by reserving half the heat time.
Since $\|R_N(f)v\|^2$ and $\|[H_N,R_N(f)]v\|^2$ on an eigenvector
are bounded by $C(1+E')$, all three moments converge in the
Gibbs state using (3). Tracing over a cluster avoids choosing any
basis within its continuum degeneracy. The same argument for
bounded continuous energy tests gives convergence of the measures.
In particular $Z_N(\beta+u)/Z_N(\beta)\ge
1-u\langle H'_N\rangle_\beta$ with vacuum energy zero.
This verifies tightness of total incoming excitation energy at
fixed length. The constants here need not be uniform in volume.

Let $a_f$ denote the positive value (1). If $M_0\le V$ and
$M_2\le W$ then the contribution to $M_1$ below $a_f/(4V)$
on the positive axis is at most $a_f/4$ and the contribution above
$4W/a_f$ is at most $a_f/4$. Downward transitions cannot help a
positive first moment. On the interval at least $a_f/2$ of the first
moment remains, so Cauchy–Schwarz gives at least
$a_f^2/(4W)$ in squared norm in the continuum. On sufficiently fine
meshes the same argument gives at least $a_f^2/(16W)$ after using
$M_1\ge3a_f/4$ and common bounds. Dividing by $V$ gives the
corresponding fraction. This improves the high-mode-only conclusion
of the [earlier estimate, Theorem 3](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/paper.md#5-a-local-density-with-inelastic-spectral-weight)
to every nonconstant smooth profile at fixed length.

For a fixed finite collection of profiles independent modulo constants,
(1) is a positive definite Gram form on real coefficients. The upper
bounds are uniform on the coefficient sphere. Hence one common
interval works with a positive lower bound on that whole sphere.
For a Gibbs law or the normalized ground projection the spectral
matrices of these real densities are real by conjugation in the sine
basis. The same lower bound then holds for complex coefficients.
It certifies independent directions without asserting that the sources
span every state in the interval.

## 4. A unitary one-time probe

A bounded function of the same local numbers suffices.
Put $U_N=\exp(iR_N(f))$, $X_N=[H_N,R_N(f)]$ and
$W_N^{\rm mb}=[R_N(f),X_N]$, where the superscript distinguishes
the many-body double commutator from its one-particle matrix.
Then
$$
 U_N^\dagger H_N U_N-H_N
          =iX_N+\tfrac12 W_N^{\rm mb}+O_f(N^{-1})
 \tag{5}
$$
in operator norm for the remainder. Conjugate the two orientations
of each hopping by their opposite phase differences and expand to
second order. The sum of the cubic remainders is bounded by
$C\sum |f(x_{j+1})-f(x_j)|^3/a$. The other Hamiltonian terms are
unchanged. On an energy eigenstate the expectation of $X_N$ vanishes.
The squared norm of the right side on that state equals the second
moment of the $U_N$ image, since the phase is unitary.
By §§2–3 the first moment again tends to (1). The second moment
is bounded uniformly on fixed energy windows and in the Gibbs
state. These conclusions also hold for $U_N^\dagger$. The variance
of either is at most one. A positive band therefore survives
with a **bounded** one-time source. Centering at the actual expectation
affects only the zero-difference weight.

Here are details on identifying the limiting field. The continuum
$R(f)$ on finite excitation vectors is essentially self-adjoint.
Indeed its number-preserving part has norm $O(n)$ on the
$n$-excitation sector and its pair parts cost $O(\sqrt{n+1})$
by the Hilbert–Schmidt estimate. Finite-particle vectors are analytic
for small enough parameter by iteration on sectors through $n+2j$
for the $j$th power. Finite orbital truncations give a core there.
The mesh densities extended by zero off the embedded spaces converge
on this core, hence in strong resolvent sense. For example, test
the resolvent at $i$ on the dense set $(R(f)-i)v$ of core images
using the norm bound one. The unitary groups converge strongly
by spectral calculus, approximating the phases on compact spectral
intervals and bounding the tails first on core vectors. It follows
that $U_N\to U=\exp(iR(f))$ strongly on convergent inputs.
The same reasoning applies to $iX_N$ with limit
$i\sum q_k f_k T_k$ and to real linear combinations of the two
Hermitian fields. Multiplying (5) by $U_N$ and using the graph
argument of §2 identifies the limiting commutator on eigenvectors,
including both moments.

On Gibbs states the bounded-probe conclusion can also be expressed
using **only three times**, as in (2). For $E\ge0$ the two grouped
integrands of §1 satisfy
$$
 0\le E(1-e^{-\beta E})-b_a(E)(1-e^{-(\beta-a)E})
 \le \tfrac32 a E^2,\qquad
 b_a^2(1+e^{-(\beta-2a)E})\le2 E^2 .
$$
Use $E-b_a(E)\le aE^2/2$ and
$e^{-(\beta-a)E}(1-e^{-aE})\le aE$.
Thus even with the time step tending to zero at the same rate as
the spatial mesh, the symmetrized phase measurements retain the
first moment and bounded second difference. If the measured variance
is smaller than one, the proof of (2) before division uses just
the upper bound one. Its lower bound on the unnormalized band mass
then also bounds the fraction. No discretization of the Hamiltonian
time evolution is used here.

## 5. All temperatures at zero quark mass

The [charge factorization](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/charge-supercurrent.md#which-charge-modules-occur)
in the neutral continuum box gives a thermal oscillator of frequency
$q_k$ for every $k>0$, independent of the full interacting colour
factor. Write $n_k=(e^{\beta q_k}-1)^{-1}$ and
$z_k=\sqrt{3k}\,f_k/2$. For the density,
$$
 d\nu_f=\sum_{k\ge1}|z_k|^2
       [(1+n_k)\delta_{q_k}+n_k\delta_{-q_k}].
 \tag{6}
$$
The phase has unit total mass and characteristic function
$$
 \langle U^\dagger(t)U\rangle_\beta
        =\exp\left(\int(e^{-itE}-1)\,d\nu_f(E)\right).
 \tag{7}
$$
To check the sign and normalization, each mode of $U$ is the
displacement with parameter $i z_k$. The scalar commutator in the
product with the time-translated adjoint gives the phase
$-i|z_k|^2\sin(q_k t)$ in the exponent. The thermal Gaussian factor
contributes $-|z_k|^2(1+2n_k)(1-\cos(q_k t))$.
The product converges since $\sum |z_k|^2(1+2n_k)<\infty$.
Consequently the full measure equals
$$
 e^{-\nu_f(\mathbb R)}\sum_{l\ge0}\nu_f^{*l}/l!,
 \qquad \nu_f^{*0}=\delta_0 .
$$
In particular on a positive band the single-quantum term already
gives the lower bound $e^{-\nu_f(\mathbb R)}\nu_f(I)$.
This avoids any comparison of the total colour heat traces at two
different time lengths.

### Fixed physical support as both walls recede

Take a real nonzero $f\in C_c^\infty(\mathbb R)$ and place
$f_L(x)=f(x-L/2)$ at the centre for large $L$. First remove the
spatial mesh at each fixed $L$. Then send $L\to\infty$ with
$\beta\to\beta_*\in(0,\infty]$. This includes the equal-period
choice $\beta=L$. Write $\widehat f(p)=\int e^{ipx}f(x)dx$.
For $p>0$ the positive and negative branches of the limiting
density measure are
$$
 \frac{3p}{2\pi^2}|\widehat f(p)|^2
      \big[(1+n_*(p))\,\delta_p+n_*(p)\,\delta_{-p}\big]dp,
 \quad n_*(p)=(e^{\beta_*p}-1)^{-1},
 \tag{8}
$$
integrated over $p$, with $n_*=0$ at zero temperature.
Indeed $f_{L,k}=2\operatorname{Re}(i^k\widehat f(q_k))/L$.
Take Riemann sums separately for the even and odd harmonics.
The small-momentum integrand is bounded since $p n_k\le1/\beta$
at $p=q_k$, and the large-momentum tails decay rapidly. This also
proves convergence of total masses. Formula (7) passes to the limit
with (8) as its intensity measure.

Every positive open momentum interval has positive weight since
$\widehat f$ is entire and nonzero as a function. Both the bounded
phase and the original density therefore have a positive limiting
fraction in any such fixed band. In particular at $\beta=L$ there
is weight arbitrarily close to zero and at the same time weight in
every fixed positive band. A one-slice survival test can succeed
in a gapless theory with an interacting colour sector.

### Scope

The proof for $m>0$ in §§2–4 fixes $L$ throughout. A volume-uniform
extension needs more information on the state, even though the
first moment has no unknown constant. Formula (8) relies on exact
charge separation at $m=0$. The finite-row implication (2) requires
neither free fields nor a selected vacuum. In a pure-gauge application
it concerns thermal differences on the original rows. Identifying
a corresponding vacuum observable, a state near the spectral edge
or a positive contraction rate for a dense family are separate
questions.
