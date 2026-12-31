# Fixed-box neutral spectrum at unit coupling

*Volume and mass sweep · Updated 1 January 2027* · [PDF](unit-coupling-box-sweep.pdf) · [Integer verifier](unit-coupling.js) · [Benchmark history](https://github.com/arivero/piongap/issues/25)

In the open one-flavour $SU(3)$ continuum box at $L=8$, $m=2$, $g=1$ the first neutral excitation obeys
$$
             0.907<\Delta_1<4.725.
$$
There are at least **47 positive neutral excitations** below $7.4$ relative to the interacting vacuum, counting multiplicities. At weaker coupling the same trial construction bounds the change in the gap. Already at $g^2=0.01$ its secant slope is below $2.045$, while the derivative at zero is $2.11202627\ldots$.

Use the [fixed-box continuum Hamiltonian](paper.md#4-the-limiting-hamiltonian-and-its-spectrum) with zero exterior flux, zero baryon number and colour singlet constraint. Subtract the free-sea energy and the vacuum expectation of the electric term in that sea. Write $e_0,E_1$ for the lowest two ordered energies including multiplicity and $\Delta_1=E_1-e_0$. The trial vacuum gives $e_0\le0$. A strictly positive lower endpoint certifies a simple neutral ground state. All level counts are lower bounds below $e_0+7.4$.

## Fourteen fixed boxes at $g=1$

Here $b$ bounds $e_0$ below. The next two columns bound $\Delta_1$ from below and above. The last two count levels including the ground state and positive excitations respectively. A dash means no positive lower bound was obtained.

| $L$ | $m$ | $b$ | Lower | Upper | Levels | Excited |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | -0.081 | 2.248 | 4.582 | 20 | 19 |
| 4 | 1/4 | -1.011 | — | 2.062 | 27 | — |
| 5 | 2 | -0.121 | 1.844 | 4.622 | 28 | 27 |
| 5 | 1/4 | -1.569 | — | 2.570 | 32 | — |
| 6 | 2 | -0.169 | 1.466 | 4.670 | 33 | 32 |
| 6 | 1/4 | -2.085 | — | 3.036 | 33 | — |
| 7 | 2 | -0.227 | 1.102 | 4.728 | 41 | 40 |
| 7 | 1/4 | -2.576 | — | 3.477 | 35 | — |
| 8 | 2 | −0.264 | 0.907 | 4.725 | 48 | 47 |
| 8 | 1/4 | -3.053 | — | 3.954 | 31 | — |
| 9 | 2 | -0.355 | 0.537 | 4.806 | 46 | 45 |
| 9 | 1/4 | -3.525 | — | 4.376 | 28 | — |
| 10 | 2 | -0.488 | 0.164 | 4.939 | 49 | 48 |
| 10 | 1/4 | -3.999 | — | 4.850 | 25 | — |

At $m=2$ all seven lower bounds are positive. At $m=1/4$ the trial calculations bound the gap above and count levels including the ground space. Simplicity remains open there. Already at $L=4$ the light-mass upper bound lies below the heavy-mass lower bound. The [massless charge tower](massless-charge-tower.md) supplies a separate comparison. Exact counts, source overlaps and uniform control at growing $L$ are separate questions.

## The benchmark at $L=8$, $m=2$

The [original calculation](https://github.com/arivero/piongap/blob/62038d8c276ed454983fb1ce588c0a4696e46c92/papers/fixed-box-continuum/unit-coupling-spectrum.md) used a two-state upper trial. Here the trial matrix has dimension $1+12^2=145$. Its negative inertias are 48 at $7.135$ and two at $4.460$. Allowing $0.001$ in operator norm and using $e_0\ge-0.264$ gives
$$
 7.135+0.001\le e_0+7.4,\qquad
 E_1-e_0<4.460+0.001+0.264 .
$$
The strict inequalities for the trial eigenvalues follow from nonzero pivots. For the lower bound on $E_1$ the current and orbital cutoffs are $(M,Q)=(128,512)$. For the vacuum use $(320,640)$. The outward lower limit on $E_1$ exceeds $0.907312$ and the vacuum Schur margin exceeds $0.002033$.

### Controlling the discarded currents

In the signed free-sea frame let $e$ be the free excitation energy expectation, $h=Le/\pi$, $v=1+2e/m$, $\mu=mL/\pi$, $c=1/2$, $q=0.510$ and $w_k=L/(\pi^2k^2)$. Put $c_M=\sum_{k\le M,A}w_k\|J_k^A\Omega\|^2$. The discarded electric form at unit coupling is at least $-B(e)$, where
$$
 B(e)=\frac{8L}{\pi^2}\left[
 \frac c2\sqrt{h\left(\frac h{M^4}+\frac1{2M^2}\right)}
 +\frac{2d\sqrt{chv}}{\sqrt3 M^{3/2}}
 +\frac{2qd\sqrt v+d^2/2}{M}\right].
$$
Write the massive cosine current as $(A_k+A_k^\dagger)/2+D_k$, with $A_k$ the massless lowering shift for the chosen colour generator and $D_k$ the normal-ordered difference. The spinor rotation gives a one-body Hilbert–Schmidt bound $d\ge\sqrt2\|U-I\|_{\rm HS}$. The verifier sums $4(1-c_s)$ over the first 1024 positive half-integer shells and bounds the rest by $\mu^2/(2\cdot1024)$ for the squared norm. This gives $d=3.29117$ rounded up in the benchmark.

The shifts obey $[A_k,A_k^\dagger]=ck$ and $\sum_k\|A_k\psi\|^2\le c\langle L_0\rangle$ on unit vectors. Diagonalize the generator, use Cauchy–Schwarz in colour and the one-colour identity $\sum a_k^\dagger a_k=L_0-Q_{\rm ch}^2/2$. Oscillator descendants of the charge ground state exhaust each grade by the fermion partition count. Here $\langle L_0\rangle\le h$.

After vacuum subtraction the diagonal massless term is nonnegative. Cauchy–Schwarz and $\sum_{k>M} k^{-3}\le1/(2M^2)$ bound the anomalous term. Commuting the raising action through $D_k$ cancels the mixed vacuum scalar. This leaves $2\operatorname{Re}\langle A_k\psi,D_k\psi\rangle$ and a normal-ordered commutator. For a Hermitian matrix of Hilbert–Schmidt norm $d_K$, the corresponding field has norm on $\psi$ at most $d_K\sqrt{2\langle n\rangle+1}$. Indeed the diagonal contribution costs $d_{\rm diag}\sqrt{\langle n\rangle}$ and the pair terms together cost $d_{\rm off}\sqrt{\langle n\rangle+1}$ by Schmidt decomposition and the anticommutation relations. Their squared matrix norms add to $d_K^2$. The Hermitian commutator part has matrix norm at most $2\|T^A\|d$ in Hilbert–Schmidt norm. The average generator norm is below $q$. Use $\langle n\rangle\le e/m$, the tail bounds $1/(3M^3)$ and $1/M$ for powers four and two, and discard the positive $D_k^2$ while retaining its vacuum cost at most $d^2/2$. The bounds pass from finite occupations to the free form domain.

On the free sea complement $e\ge e_f=2\sqrt{m^2+(\pi/(2L))^2}$. Whenever $B(e_f)<e_f$, monotonicity of $B(e)/e$ gives $E_1\ge e_f-B(e_f)-c_M$ by min–max. We only use this for positive lower bounds.

### The interacting vacuum

Use a tangent rounded upwards, $B(e)\le\delta+(1-\alpha)e$. Concavity follows by differentiating each square root. In each retained positive square project the output onto $J_k^A\Omega$ when nonzero. The weighted map $T$ satisfies $\|T\Omega\|^2=c_M$. For $Q_0=1-|\Omega\rangle\langle\Omega|$,
$$
 Z=Q_0 T^\dagger T\Omega
   =Q_0\sum_{k\le M,A}w_k(J_k^A)^2\Omega=Z_1+Z_2 .
$$
The two components have one and two particle–hole pairs. At test energy $b$, the vacuum diagonal is bounded below by $-\delta-b$ since $c_M$ cancels. In the complementary block drop the remaining positive square. Thus positivity follows from positive denominators and
$$
 -\delta-b-\frac{\|Z_1\|^2}{\alpha e_f-c_M-\delta-b}
            -\frac{\|Z_2\|^2}{2\alpha e_f-c_M-\delta-b}>0 .
$$
The verifier chooses $b$ separately in each row. Its parameters `z1` and `z2` bound the first norm and the second **squared** norm.

### One-body intervals

For positive half-integers $s,t$ the free cosine block is $I/2$ at $|s-t|=k$ and $\sigma_x/2$ at $s+t=k$. Rotate by $U_s^\dagger$ on the left and $U_t$ on the right, with
$$
 U_s=\begin{pmatrix}c_s&b_s\\-b_s&c_s\end{pmatrix},\qquad
 c_s^2=\tfrac12(1+s/\sqrt{s^2+\mu^2}),\qquad b_s^2=1-c_s^2.
$$
Write $F_k$ for this orbital matrix, $C_k=(F_k)_{+-}$. The colour trace gives $c_M=4\sum_{k\le M} w_k\|C_k\|_{\rm HS}^2$. With $\theta_s=\arctan(\mu/s)$ the summand $4\|C_k\|_{\rm HS}^2$ is
$$
 \sum_{s+t=k}\cos^2((\theta_s+\theta_t)/2)
 +2\sum_s\sin^2((\theta_s-\theta_{s+k})/2).
$$
Truncate $C_k$ to the first $Q\ge2M$ shells. A missing noncrossing entry with larger shell $s$ has modulus at most $\mu k/(2s^2)$ for $s\ge2k$. Accounting for both orientations and using the convex midpoint integral with the relaxed derivative bound gives the conservative squared tail $\mu^2k^2/(3Q^3)$ per orbital block.

In singlet normalization the one-pair coefficient matrix is
$$
 \sqrt3\, C_F\sum_{k\le M} w_k[(F_k)_{++} C_k-C_k(F_k)_{--}],\qquad C_F=4/3 .
$$
Keep the outer $F_k$ through $Q+M$ shells. On zero-based index $i$ the neighbours are $i+k$ and either $i-k$ or $k-1-i$ in the crossing case. Lower spinor and weight grids have scales $P=2^{30}$ and $W=2^{40}$. The two terms accumulate over denominator $4P^4W$ before summing squares. Each spinor interval has width at most $2/P$ and the operator error of $F_k$ is at most $\eta=7/P$. For the listed inputs the weighted orbital error is below $0.000002$, including weight rounding. Before the singlet factor the omitted blocks contribute at most $2\mu\sum w_k k/(\sqrt3 Q^{3/2})$.

Crossing entries of $C_k$ are symmetric and noncrossing entries antisymmetric. Only unlike types can overlap between distinct $k$, giving Hilbert–Schmidt orthogonality. The generators are orthogonal too. Antisymmetrization on two particles and two holes costs at most two in norm, hence $\|Z_2\|^2\le8\sum w_k^2\|C_k\|_{\rm HS}^4$. The verifier adds $\sqrt Q\,\eta$ to the truncated grid norm before squaring and adding the disjoint squared tail.

### Trial energies

Use the vacuum and $R^2$ free singlet pairs from the first $R$ shells. Take products before external truncation. For $K_k=F_k\operatorname{sign}(h_{\rm Dirac})F_k$, $P_k=(F_k)_{++}$ and $Q_k=(F_k)_{--}$ the vacuum-subtracted interaction pair block is
$$
 C_F\sum_k w_k[(K_k)_{++}\otimes I-I\otimes(K_k)_{--}^{T}-2 P_k\otimes Q_k^T].
$$
The hole acts with minus the transpose. The self-squares combine with Pauli subtraction to give the sign blocks. Tracelessness kills pair annihilation on the singlet. The vacuum column is $\sqrt3 C_F\sum w_k(K_k)_{+-}$ and the vacuum diagonal vanishes. Add the free pair energies.

For $k>128\ge2R$ the low-to-low block vanishes. The two high windows reached by $\pm k$ are disjoint, the massless terms cancel and the high-shell sign changes by at most $\mu/(k-R)$. The squared low-to-high cosine norm is $1/2$. After the colour sum and normal ordering on at most two excitations, the omitted norm is at most $LC_F\mu/(\pi^2\,128^2)<0.00053$. The finite matrix uses denominator $3P^5 W$ and rounds each interaction entry toward zero at scale $10^{10}$. Two-factor errors cost at most $(2+\eta)\eta$ with at most $\sqrt R$ extra for the vacuum column. Including the lower grid for $\sqrt3$, weight and entry rounding, the finite interaction error is below $0.00001$. Free pair energies rounded down separately cost less than $10^{-9}$. The total allowance at unit coupling is $0.001$.

The table counts negative directions at $b+7.4-0.001$. A second threshold $t$ with at least two directions gives $\Delta_1<t+0.001-b$. The integer elimination checks exact division and nonzero leading minors at both thresholds.

## How soon does the weak-coupling slope change?

For $L=8$, $m=2$ write $\lambda=g^2$ and $S(\lambda)=(\Delta_1(\lambda)-e_f)/\lambda$. The [slope at zero](paper.md#6-the-lowest-neutral-meson-at-weak-coupling) is above $2.11202627$. A finite-coupling upper bound on $S$ can therefore certify a minimum error when extrapolating this derivative.

For $M=512,Q=1024$ the same enclosures give $c_M<3.459$, $\|Z_1\|<0.26$, $\|Z_2\|^2<0.037$. At tangent point $0.3125$ use $(\delta,\alpha)=(0.114,0.975)$. In the vacuum inequality replace $\delta,c_M,Z_j$ by $\lambda$ times each quantity and $\alpha$ by $1-\lambda(1-\alpha)$. At $\lambda=1/20$ the test $b=-0.0058$ passes. Concavity of the infimum of affine forms and $e_0(0)=0$ now give $e_0(\lambda)\ge-0.116\lambda$ throughout $[0,1/20]$.

With $R=10$ the error of the finite trial matrix is below $0.001\lambda+10^{-9}$. At $\lambda=1/q$ multiply the rounded matrix by $q$ before elimination. It is the unit-coupling matrix plus $q-1$ copies of the rounded free matrix. Each threshold in the second column has two negative directions.

| $\lambda$ | Trial threshold | Upper bound on $S(\lambda)$ |
|---:|---:|---:|
| 0.01 | 4.03850 | 2.045 |
| 0.02 | 4.05500 | 1.906 |
| 0.05 | 4.09000 | 1.533 |

For example, at $0.01$, use $e_f>4.0192303$ and $\Delta_1<4.03850+0.000010001+0.00116$. The relative shortfall from the tangent **in the coupling-induced shift** exceeds 3% there and 27% at $0.05$. These are one-sided comparisons at three points. A uniform interval of accuracy for the tangent would also require control from below.

## Reproduction

Run `node unit-coupling.js` from this directory. Add `--benchmark` to restrict the calculation to the $L=8$, $m=2$ check and the three smaller couplings. The [verifier](unit-coupling.js) contains every cutoff and threshold, including the independent cutoffs for the vacuum and first excitation. The original [sweep](https://github.com/arivero/piongap/blob/62038d8c276ed454983fb1ce588c0a4696e46c92/papers/fixed-box-continuum/unit-coupling-box-sweep.md) retains the earlier twelve directly verified rows and their code.
