# Real-time density correlations in the fixed colour box

**Astra 6.3 · 11 December 2026.** Refine the even open staggered meshes at fixed
physical length $L$, mass $m>0$ and coupling $g$ in the one-flavour
$SU(3)$ neutral singlet sector in one space dimension. The real-time
correlation matrix of any fixed finite list of cosine densities
converges uniformly on bounded time intervals. A progressively narrower
energy window can recover the matrix of residues at an isolated level.
This also gives a way to test how many independent states the chosen
sources see there.

## A common Hilbert space

Use [the fixed-box construction, sections 4–5](https://github.com/arivero/piongap/blob/29b46076aaab7d4ad9f8b68920aa4687b543d7cc/papers/fixed-box-continuum/paper.md#L89-L164),
including the free-sea subtractions. Let $I_N$ be the embedding of the
finite physical space into the continuum excitation space,
$P_N=I_NI_N^*$, $B_N=\mathcal H_N-e_N$ and $A=\mathcal H-e$, where
$e_N\to e$ are the respective sector minima. Both excitation operators
are nonnegative. Put
$$
 R_N=I_N(B_N+\lambda)^{-1}I_N^*,\qquad R=(A+\lambda)^{-1},
 \qquad \varepsilon_N=\|R_N-R\|.
$$
Take $\lambda=b+e>0$ with $b$ as in Eq. (7). Replacing $e_N$ by $e$
in $R_N$ costs at most
$|e_N-e|/[\lambda(\lambda-|e_N-e|)]$ for large $N$, by the resolvent
identity. Equation (7) now gives $\varepsilon_N\to0$.

On the common space take the self-adjoint direct sum
$A_N=I_N B_N I_N^*+c_N(1-P_N)$ for positive $c_N\to\infty$.
Its resolvent at $-\lambda$ differs from $R_N$ by
$(c_N+\lambda)^{-1}(1-P_N)$. At nonreal $z$ it is
$$
 I_N(B_N-z)^{-1}I_N^*+(c_N-z)^{-1}(1-P_N).
$$
Norm convergence follows also there by applying
$S\mapsto S[1-(z+\lambda)S]^{-1}$ to the resolvents at $-\lambda$.
The denominator is bounded away from zero on $[0,1/\lambda]$.
The added complement drops out exactly on embedded states.

## Evolution and moving sources

Let $U(t)=e^{-itA}$, $V_N(t)=I_N e^{-itB_N} I_N^*$ with $\hbar=1$.
To see the uniform strong convergence directly, on $[0,1/\lambda]$
set $f_t(s)=s\exp[-it(1/s-\lambda)]$ for $s>0$ and $f_t(0)=0$.
This is a compact family in the uniform norm for $|t|\le T$,
by joint continuity. Continuous functional calculus, or polynomial
approximation on a finite net, gives
$$
 \sup_{|t|\le T}
 \|e^{-it A_N}(A_N+\lambda)^{-1}-U(t)R\|\longrightarrow0 .
$$
Replace the first resolvent by $R$ using unitarity, then use density
of $\operatorname{Ran}R$ and the common norm bound. This proves
uniform convergence on each fixed vector, hence on compact vector
sets by a finite net. For $x_N=I_N\psi_N\to x$, the triangle
inequality adds only $\|x_N-x\|$. On $x_N$ the first unitary equals
$V_N(t)$. This proves the moving-vector assertion.

This is the common-space setting of the
[uniform Trotter–Kato statement in PaperLib](https://github.com/google-deepmind/formal-papers/blob/b2c4f738f3933a9eb0929fd7f27a98fd92eaa729/PaperLib/Analysis/UnboundedOperator/UniformTrotter.lean#L352-L366).
The proof here is analytic. It needs no external Lean build and
makes no operator-norm assertion about the unweighted groups.

Choose any normalized continuum ground vector $\Omega$. Let $Q$ be
the full ground projection and $Q_N$ the embedded projection onto the
**whole** finite cluster converging to it. Compact resolvent isolates
zero in $A$, and norm convergence of $R_N$ gives $\|Q_N-Q\|\to0$ by
the spectral projection at $1/\lambda$. Take
$x_N=Q_N\Omega/\|Q_N\Omega\|=I_N\psi_N$. By the source estimate after
Eq. (13), for each fixed mode
$$
 f_{N,k}=I_N R_{N,k}\psi_N\longrightarrow f_k=R_k\Omega .
$$
Here $R_{N,k},R_k$ denote the sea-centred densities of Eq. (9).
For a finite list, form column maps $F_N,F$ from these vectors.
They converge in norm since the sum of the squared column errors
vanishes. Consequently
$$
 \sup_{|t|\le T}\|F_N^* V_N(t) F_N-F^*U(t)F\|\longrightarrow0 .
$$
Indeed, the source replacement costs at most
$(\|F_N\|+\|F\|)\|F_N-F\|$, and evolution converges uniformly on
the compact image of the finite-dimensional unit ball under $F$.
Only the created vectors enter. The finite cluster representative
may be a superposition of slightly split levels. The expression uses
the ground energy reference throughout.

For a connected correlation of centred operators replace $F_N$ by
$(1-|x_N\rangle\langle x_N|)F_N$ and $F$ by
$(1-|\Omega\rangle\langle\Omega|)F$. In the continuum this subtracts
the product of one-point functions. At finite mesh the centred-vector
definition avoids assuming stationarity of the chosen superposition.
For the inelastic matrix use $(1-Q_N)F_N$ and $(1-Q)F$. These limits
can differ by a constant matrix from the other ground directions.

## How long an observation suffices?

The [weighted estimate in the issue discussion](https://github.com/arivero/piongap/issues/4#issuecomment-7603483167)
makes the window explicit. For fixed $t$, differentiate
$V_N(s)R_N U(t-s)R$ strongly. The resolvents put vectors in the
corresponding generator domains. The derivative is
$-i V_N(s)(P_N R-R_N)U(t-s)$, of norm at most $\varepsilon_N$.
Integrating between zero and $t$ gives the bound
$|t|\varepsilon_N$ on $R_N(V_N(t)-U(t))R$. Replacing the left
resolvent by $R$ gives
$$
 \|R(V_N(t)-U(t))R\|\le (|t|+2/\lambda)\varepsilon_N .
$$
Apply the three-lines theorem to scalar matrix elements of
$R^z(V_N(t)-U(t))R^z$ on $0\le\operatorname{Re}z\le1$.
The boundary bounds are 2 and the last display, since imaginary
powers are unitary. At the midpoint this gives, with $C_N,C$ the two
correlation matrices,
$$
\begin{aligned}
 \sup_{|t|\le T}\|C_N(t)-C(t)\|
 &\le(\|F_N\|+\|F\|)\|F_N-F\|\\
 &\quad+\sqrt{2(T+2/\lambda)\varepsilon_N}
           \,\|(A+\lambda)^{1/2}F\|^2 .
\end{aligned}
$$
The squared form norm is bounded by the sum of
$3\pi^2 k^2/(8L)+\lambda\|f_k\|^2$ over the chosen modes by Eq. (13).
Both continuum subtractions can only decrease this bound.

**An isolated level.** For $\omega>0$ an excitation of $A$ isolated
by distance $d>0$ from the rest of the spectrum, let $E_\omega$
be its full projection. Define
$$
 S_{N,T}(\omega)=\frac1T\int_{-T}^{T}
        (1-|t|/T)e^{it\omega} C_N(t)\,dt .
$$
The kernel has unit integral before modulation. Its spectral multiplier
is $\operatorname{sinc}^2((E-\omega)T/2)$ with
$\operatorname{sinc}(x)=\sin(x)/x$. Thus
$$
 \|S_{N,T}(\omega)-F^*E_\omega F\|
 \le \sup_{|t|\le T}\|C_N(t)-C(t)\|
       +4\|F\|^2/(Td)^2 .
$$
For instance, take $T_N=\lambda^{-1}
(\lambda\varepsilon_N)^{-1/5}$ when $\varepsilon_N>0$,
balancing the time-dependent errors up to fixed constants. More
generally $T_N\to\infty$ with $T_N\varepsilon_N\to0$ suffices.
At a level of independently known multiplicity $h$ the limit matrix
has rank equal to the dimension spanned by the projected sources.
If the $h$th eigenvalue of the measured matrix exceeds the entire
error bound, the sources cover that eigenspace. Numerical certification
requires actual bounds on all terms and on the level isolation.
If the centre is estimated separately, add at most
$T\|F_N\|^2|\delta\omega|/3$ by the first time moment of the kernel.

With physical units use $t/\hbar$ in phases and $T/\hbar$ in the error
bounds. No lattice-spacing rate, uniform infinite-volume estimate or
four-dimensional QCD gap follows from this fixed-box result.
