---
title: "Two folded baryon modes on four open colour chains"
subtitle: "Certified spectral weights in the massless box at $gL=8$"
date: 12 December 2026
---

## Which source concentrates more of its strength on the first two levels?

On **eight and ten sites**, each of two chiral baryon sources puts a
larger fraction of its strength on the intended level than a calibrated
on-site determinant does. On four and six sites the on-site sources win
both comparisons. The distinction between a fraction and an absolute
squared matrix element matters here. With both sources calibrated to
the same free pole, the on-site determinant gives the **larger absolute
residue on every mesh**. Its image also carries substantial additional
strength.

We use the [open-chain Hamiltonian and sector conventions](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/light-chain.md#two-gaps-on-the-same-hamiltonian)
with one staggered flavour, $SU(3)$, zero exterior flux, $m=0$, $g=1$
and $L=8$. With $a=L/N$ the positive hopping is $1/(2a)$ and the
electric coefficient is $g^2a/2$ for
$\operatorname{tr} T^A T^B=\delta^{AB}/2$. Write $|b,j\rangle$ for
the ordered states within baryon sector $B=b$, starting at $j=0$,
and $\Omega=|0,0\rangle$. For a source $O_r$ define
$$
 I_r=\|O_r\Omega\|^2,\qquad
 Z_r=|\langle 1,j|O_r|\Omega\rangle|^2,\qquad W_r=Z_r/I_r ,
 \qquad j=r-3/2 .
$$
Thus the $r=3/2$ test concerns the lowest charged state and $r=5/2$
the next one. The calculation fixes these indices independently of
the source measurements.

The following intervals are rounded outwards from the
[verified fractions](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/results/folded-bounds.json).
$D$ denotes the folded source and $S$ the on-site source.
$$
\begin{array}{c|cc|cc}
 N&W_{3/2}(D)&W_{3/2}(S)&W_{5/2}(D)&W_{5/2}(S)\\\hline
 4 &[.6200,.6202]&[.9145,.9148]&[.6543,.6545]&[.8495,.8497]\\
 6 &[.6848,.6850]&[.7060,.7062]&[.7853,.7856]&[.8715,.8717]\\
 8 &[.8176,.8180]&[.5061,.5064]&[.9038,.9042]&[.6503,.6506]\\
 10&[.8966,.8974]&[.3667,.3671]&[.9524,.9532]&[.4773,.4779]
\end{array}
$$

## The two calibrations

Use the signed [sine orbitals of the fixed-box construction, §2](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/paper.md)
with site $x=1,\ldots,N$, half-integer $|s|\le(N-1)/2$ and
$$
 j_s=(N+1)/2-s,\quad
 \phi_s(x)=\sqrt{2/(N+1)}\sin(\pi j_s x/(N+1)),\qquad
 c^\dagger_{s,a}=\sum_x\phi_s(x)c^\dagger_{x,a}.
$$
Negative $s$ are filled in the free sea. Define
$$
 D_{r,N}=\sum_{s+t+u=r}c^\dagger_{s,1}c^\dagger_{t,2}c^\dagger_{u,3},
 \qquad
 S_{r,N}=\sum_x w_r(x)c^\dagger_{x,1}c^\dagger_{x,2}c^\dagger_{x,3}.
$$
The sum in $D$ includes all signs. The symmetric orbital kernel
makes the colour contraction a determinant. In axial gauge all
quarks can be compared at the same endpoint. Restoring links uses
Wilson transport on the unique paths. The source $D$ uses the whole
physical box. In the [supercurrent convention](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/charge-supercurrent.md)
it truncates $D^+_{-r}$, without the additional factor $\sqrt{2/3}$
of the supercurrent.

On the free sea only positive triples survive. For $r=3/2$ there is
one triple of $1/2$ modes. For $r=5/2$ there are three orthogonal
terms, one for each colour occupying $3/2$ instead of $1/2$.
The folded intensities and the two free pole residues are therefore
$1,3$. For the site comparison take
$$
 f_{3/2}=\phi_{1/2}^3,\qquad f_{5/2}=\phi_{1/2}^2\phi_{3/2},
 \qquad w_r=f_r/\|f_r\|_2^2 .
$$
These are the minimum Euclidean norm weights giving coefficient one
for each selected triple. They reproduce both free pole residues.
There is no optimization against the interacting eigenvectors.

The on-site free intensity is $w_r^T P_+^{\circ 3} w_r$ by the
three independent colour contractions, where $P_+$ is the positive
orbital projector and the cube is entrywise. Already at ten sites
these free intensities are $6.91$ and $11.4444\ldots$.
In fact no choice with $w^T f_r=1$ can keep the free intensity bounded.
The diagonal of $P_+$ is $1/2$, and the off-diagonal entries in each
row have squared sum $1/4$. Summing the sine kernel gives, for $x\ne y$
and $\alpha=\pi/(2(N+1))$,
$$
 |P_+(x,y)|\le
 \frac{\csc\alpha+\csc(3\alpha)}{2(N+1)}\le\frac1{\sqrt5}
 \quad(N\ge4).
$$
Indeed $|x-y|\ge1$, $3\le x+y\le 2N-1$, and the bound is largest
at $N=4$ by monotonicity of $z/\sin z$ on $(0,\pi)$.
The row-sum bound for the entrywise cube and
$\|f_r\|^2\le4/(N+1)^2$ imply
$$
 w^*P_+^{\circ 3}w\ge
 \left(\frac18-\frac1{4\sqrt5}\right)\|w\|^2
 \ge \left(\frac18-\frac1{4\sqrt5}\right)\frac{(N+1)^2}{4}.
$$
See the [source-resolution analysis](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/baryon-resolution.md)
for strong convergence of the folded source and the role of the
spatial radius at fixed coupling.

## Absolute weights, gaps and reflection

The absolute squared matrix elements at $gL=8$ satisfy
$$
\begin{array}{c|cc|cc}
 N&Z_{3/2}(D)&Z_{3/2}(S)&Z_{5/2}(D)&Z_{5/2}(S)\\\hline
 4 &[.8624,.8628]&[5.9622,5.9651]&[1.0377,1.0381]&[11.3395,11.3434]\\
 6 &[.9425,.9431]&[5.7609,5.7632]&[2.4371,2.4381]&[10.9453,10.9491]\\
 8 &[.9759,.9770]&[4.7342,4.7371]&[2.8320,2.8341]&[9.5714,9.5770]\\
 10&[.9887,.9909]&[4.0883,4.0957]&[2.9402,2.9447]&[8.4553,8.4702]
\end{array}
$$
For example at $N=10$ the corresponding total intensities are in
$[1.1026,1.1042]$, $[11.1487,11.1572]$, $[3.0868,3.0894]$ and
$[17.7134,17.7241]$ in the same column order.

With $X=(H_{B=1}-E_{0,0})L/\pi$, let $x_0,x_1$ be its two lowest
eigenvalues. The last two columns give **numerical** defects
$\epsilon_r=\|(e^{r-X}-1)D_{r,N}\Omega\|/\|D_{r,N}\Omega\|$.
They use the full source image.
$$
\begin{array}{c|cc|cc}
 N&x_0&x_1&\epsilon_{3/2}&\epsilon_{5/2}\\\hline
 4 &[.32544,.32546]&[.50644,.50645]&1.8594&5.1711\\
 6 &[.71220,.71221]&[1.21985,1.21986]&1.0716&2.3237\\
 8 &[.98168,.98169]&[1.68026,1.68027]&.7144&1.2312\\
 10&[1.13577,1.13579]&[1.92920,1.92922]&.5108&.7750
\end{array}
$$
The intervals use the [ordered energy bounds](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/results/folded-baryon.json)
and $3.14159265358<\pi<3.14159265360$. A source can select a
level well while its energy still differs considerably from $r\pi/L$.
The RMS defects in the same file use an unbounded function of energy. Convergence of bounded spectral filters alone gives no
convergence of the second energy moment.

Reflection commutes with the massless Hamiltonian on singlets.
The prefix charge turns into a complementary charge with opposite
sign. The sine orbital has parity $(-1)^{j_s+1}$, so both sources
have parity $(-1)^{3(N+1)/2+3-r}$. This flips between our two modes.
Since the vacuum and the two tested charged levels are simple and
the matched residues are positive, the crossed matrix elements
vanish exactly. These checks identify the ordered levels and their
parities on the four meshes. They neither exclude crossings between
meshes nor assign a pure continuum colour factor to either finite
lattice state. In the continuum the [colour estimate](https://github.com/arivero/piongap/blob/main/papers/fixed-box-continuum/charge-supercurrent.md#5-isolating-the-doublet-without-truncating-the-currents)
puts the first colour excitation above $3\pi/L$ at $gL=8$.
This independently identifies the first two levels in $B=1$ there.

## How the intervals are obtained

The [energy proof for light quarks](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/light-chain.md#why-the-ordered-levels-and-residues-are-enclosed)
applies at zero mass. We use its integer residuals, disjoint bands
and Schur complement count in each of $B=0,1$. On four sites we can
apply the positive-subspace test directly to the entire shifted matrix.
The output includes lower bounds on the third levels. In each sector
the sine of the angle from a fresh rounded witness to the desired
ray is at most its residual bound divided by its distance to the other
bands or the third-level floor. Denote the vacuum and charged bounds
by $d_v,d_b$.

A finite Fourier sum evaluates the folded determinant efficiently.
For $M=3N/2+2$, $\theta_j=2\pi j/M$ and the unit orbital
$v_j=N^{-1/2}\sum_s e^{is\theta_j}\phi_s$, write $D(v_j)$ for the
product of the three colour creation operators in $v_j$. Then
$$
 D_{r,N}=\frac{N^{3/2}}M\sum_{j=0}^{M-1}e^{-ir\theta_j}D(v_j).
$$
The integer frequencies after multiplication by the phase have
magnitude at most $3(N-1)/2+5/2<M$. Each determinant is a contraction.
Pair conjugate samples. Removing a phase $i$ at every even site makes
$v_j$ real. Use adjacent real Givens rotations taking the last orbital
to that vector. Conjugate the last-site determinant by their actions
in the two sectors, and restore the phases.

Let $K$ generate one such rotation. Its one-colour eigenvalues
are $0,\pm i$, and the three colour actions commute. Thus the
exponential is exactly a polynomial of degree at most six, interpolated
on $ik$, $-3\le k\le3$. The [interval calculation](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/folded_bounds.py)
uses grid denominator $U=2^{40}$, integer square roots for the
tableau coefficients and interval trigonometry for the scalar
coefficients. The latter must lie within one grid unit of the proposed
values. Every row and column of $K$ has at most six entries, giving a
rounding cost $6/U$ in operator norm. Products use 20-bit integer
parts to evaluate floors without overflowing the 64-bit accumulators.

Scale the integer vacuum witness to norm in $[T,2T)$, $T=2^{43}$.
Measure errors relative to its norm. Each polynomial coefficient has
absolute value at most four. The norm of the current rotation input
in these units stays below two by the following estimate.
Start $b=e=0$ for each rotation. Seven Horner steps bound the exact
intermediate norm $b$ and rounding error $e$ by the simultaneous updates
$$
 b'=3b+8,\qquad e'=(3+6/U)e+(6b+2)/U+2600/T .
$$
Here $\|K\|\le3$, and each of the two product floors costs at most
$\sqrt{2\dim}/T<1300/T$ with real and imaginary parts combined.
The final error per rotation is below $4.13\times10^{-7}$. It adds
over $2N-2$ unitary rotations with a contraction between them.

The folded image error includes that sum and $\sqrt2 d_v$, multiplied
by $N^{3/2}$ from the Fourier weights. For each of the
$\lfloor M/2\rfloor+1$ retained samples add $4/U+2600/T$ for the
two real Fourier coefficients and product floors. For the site source
use the bound $16N$ on the sum of absolute coefficients and add
$N(1/U+1300/T)$ for rounding. Both calculations allow for the final
floor back to the original vector scale. Given total image error
$\eta$ and computed image norm $l$ on the normalized trial vacuum,
the true intensity lies between $(l-\eta)^2$ and $(l+\eta)^2$
when $l>\eta$. The image ray has sine error at most $\eta/l$.
The error on a squared overlap of normalized rays is at most
$\eta/l+d_b$ by the norm of the difference of rank-one projections.
Multiplying the resulting fraction interval by the intensity interval
encloses the absolute residue.

## Reproduction

Use Python 3, NumPy, SciPy and mpmath in
`lattice/staggered-hadrons`. The [first program](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/folded_baryon.py)
checks free intensities and energies at every size and compares the
interacting four-site Gram matrix and first three pole weights against
a direct site-major colour Fock calculation. The second program reads
the ordered energy bounds and independently encloses the source images.

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 folded_baryon.py --output results/folded-baryon.json
python3 folded_bounds.py --output results/folded-bounds.json
~~~
