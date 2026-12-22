# Density coverage of the open-chain meson window

This note extends the [fixed-box continuum calculation](https://github.com/arivero/piongap/blob/6d24357d252e673a33b1a0348cf4a7b73e8b5468/papers/fixed-box-continuum/paper.md). It treats the same one-flavour SU(3) chain with open ends and zero exterior flux, restricted to colour singlets of baryon number zero. First take the spatial continuum limit in each box as in that calculation. Then let its length $L$ grow with $m>0$ and $\lambda=mg^2L^3\ge0$ fixed. Set $A=mL$ and $C_F=4/3$. Denote the interacting vacuum by $\Omega_A$ and the ordered positive excitation energies by $\Delta_j$, counted with multiplicity.

## Result

Let

$$
H_\lambda=-\tfrac12(\partial_x^2+\partial_y^2)
       +\tfrac{\lambda C_F}{2}|x-y|,\qquad (x,y)\in(0,1)^2.
$$

The particle has Dirichlet at $x=0$ and Neumann at $x=1$; the hole has Neumann at $y=0$ and Dirichlet at $y=1$. The operator is defined by its closed form with these Dirichlet traces (and natural Neumann conditions). If $\nu_j(\lambda)$ are its ordered eigenvalues, then for every fixed $j$,

$$
mL^2(\Delta_j-2m)\longrightarrow \nu_j(\lambda).
$$

For any finite list of distinct effective eigenvalues, take disjoint intervals around them containing no other effective eigenvalues, with endpoints outside the effective spectrum. Let $\mathcal E_{A,\nu}$ denote the physical excitation subspace selected by the corresponding interval for $mL^2(\Delta-2m)$. Let $R_k$ be the unnormalized cosine density in equation (9) of the fixed-box paper. There exist $K<\infty$ and $c>0$, independent of $A$, such that for every sufficiently large $A$ and every $\Psi\in\mathcal E_{A,\nu}$,

$$
\sum_{k=1}^K|\langle\Psi,R_k\Omega_A\rangle|^2
  \ge \frac{c}{A^2}\|\Psi\|^2.
$$

This is a full-rank bound within each specified cluster, including degeneracies and levels that split at finite $A$. It is not a bound for arbitrary mixtures of distinct clusters.

## 1. Uniform forms and the meson window

Use the free-sea subtractions of equation (6) in the fixed-box paper, and write $\mathcal K_A=mL^2\mathcal H=K_0+\lambda V_A$, where $K_0=mL^2H_f$. A free particle or hole on shell $s\in\{\tfrac12,\tfrac32,\ldots\}$ costs $A\sqrt{A^2+\pi^2s^2}$. The interaction $V_A$ is the sum of sea-subtracted colour-current squares with weights $1/(\pi^2 k^2)$.

The proof of the fixed-box ultraviolet estimate gives constants uniform for $A\ge1$. Indeed the one-particle cosine $F_k$ is the average of signed half-integer shifts by $\pm k$. The mass reflection commutes with it; the commutator with $Lh$ has norm at most $\pi k$. In opposite-energy matrix elements divide by $LE_s+LE_t$, using $LE_s\ge\pi s$. Thus the row and column squares are bounded by $C\min(1,k^2/s^2)$, the Hilbert–Schmidt square $S_k$ is $O(k)$, and the sum weighted by $1/(LE_s)$ is $O(\log(2k))$. The excitation count obeys $n^2\lesssim LH_f$ by filling shells in order. With $G=1+K_0/A$, the square expansion and CAR cancellation of its sea scalar, as in equations (3)–(5), give in form norm

$$
|V_A|\lesssim G,\qquad
|V_A^{>M}|\lesssim \epsilon_M G,\qquad
\epsilon_M=\sqrt{\log(2M)/M}.
$$

Let $P$ project onto the one-pair singlet and $Q=1-P$. The complement consists of the vacuum and states with at least two pairs. For $z$ in a fixed bounded set use the weights $W_P=1+P(K_0-2A^2)P$ and $W_Q=|Q(K_0-2A^2)Q|\ge2A^2$. The normalized $Q$ block of $\mathcal K_A-2A^2-z$ is the free signature plus $O_\lambda(A^{-1})+O(|z|A^{-2})$, since $G_Q\lesssim W_Q/A$. This block is invertible and has negative index one.

For the off-diagonal, $G_P\lesssim A W_P$; polarization of the tail bound gives

$$
\left\|W_Q^{-1/2} Q V_A^{>M}P W_P^{-1/2}\right\|\lesssim\epsilon_M.
$$

For a fixed input excitation number $n$, each sea-subtracted square has operator norm $O_n(k)$ as a map into full Fock space. In Schmidt coordinates the pair annihilator is a sum of matched pair operators with squared coefficient sum $S_k$. Cauchy–Schwarz and $\sum_i\|b_i a_i u\|^2\le n\|u\|^2/2$ bound its norm on that sector by $\sqrt{nS_k/2}$. The CAR commutator bounds the adjoint, and the number-preserving term costs $O(n)$. Two current applications visit only finitely many excitation-number sectors. Consequently the weighted off-diagonal through $M$ is $O(\log(2M)/A)$, and the full weighted off-diagonal tends to zero. The normalized Schur correction is $o(1)$.

For the unshifted vacuum calculation let $Q_0=1-|\Omega_f\rangle\langle\Omega_f|$. Its block is coercive relative to $K_0$ for large $A$, since $K_0\ge2A^2$ there. The bare vacuum diagonal is zero. The weighted vacuum mixing $\|K_0^{-1/2}Q_0 V_A\Omega_f\|$ is bounded by $O(\log(2M)/A)+O(\epsilon_M/\sqrt A)$ by the fixed-sector estimate and polarization, now using $G\Omega_f=\Omega_f$. Take $M=\lceil A^2\rceil$. Completing the square gives an energy lower bound of order $-O_\lambda((\log A)^2/A^2)$, and the vacuum trial vector gives the upper bound zero. The coercive codimension-one complement means the ground state is simple for large $A$. Writing $\Omega_A=c_A\Omega_f+\eta_A$ with $\eta_A\perp\Omega_f$, the complementary eigenvalue equation gives

$$
\|K_0^{1/2}\eta_A\|=O_\lambda(\log A/A),\qquad
\|G^{1/2}\eta_A\|=O_\lambda(\log A/A^{3/2}).
$$

Choose phases so $c_A\to1$.

## 2. Identification and counting of the limiting levels

In the odd/even folded basis the dimensionless one-body block is $\left(\begin{smallmatrix}A&\pi s\\\pi s&-A\end{smallmatrix}\right)$. Its positive and negative modes tend respectively to $\phi_s(x)=\sqrt2\sin(\pi sx)$ and $\chi_s(y)=\sqrt2\cos(\pi sy)$. The half-integer quantization gives the stated opposite boundary conditions. The one-body rest-subtracted kinetic term is

$$
\frac{\pi^2s^2}{1+\sqrt{1+\pi^2s^2/A^2}},
$$

which tends to $\pi^2s^2/2$ and grows at least linearly in $s$ uniformly in $A\ge1$.

For fixed $k$, the corresponding same-sign blocks of $F_k$ converge strongly to cosine multiplication on the two folds, and the opposite-sign blocks and their adjoints converge strongly to zero. These statements follow first on finite orbitals from the shift rule and the block eigenvectors, then from the uniform one-body norm bound. On a one-pair singlet the colour pair annihilator kills the state by $\operatorname{tr}T^a=0$. In the square, the pair creation intensity minus its sea scalar leaves bounded Pauli contractions that tend strongly to zero. The number-preserving square has the singlet colour factor $C_F$ and the relative sign of particle and hole charges. These compressed terms are bounded uniformly in $k,A$, so the interaction sum on $P$ converges strongly by summability of $k^{-2}$. Its limit is multiplication by

$$
\frac{C_F}{\pi^2}\sum_{k\ge1}
    \frac{(\cos(\pi kx)-\cos(\pi ky))^2}{k^2}
   =\frac{C_F}{2}|x-y|.
$$

The equality is Parseval applied to the indicator of the interval between $x$ and $y$ in the orthonormal sine basis.

In the common orbital-pair coordinates $W_P^{-1/2}$ tends in norm to a compact operator by the uniform orbital growth. It follows that the normalized $P$ block converges in norm to the form of $H_\lambda-z$ divided on both sides by the square root of one plus the limiting free kinetic operator. The limit is identity plus compact. For $z$ outside the effective spectrum it is invertible, so its negative index is stable under the norm-small Schur correction. Bounded block congruence adds the one negative direction of $Q$. Normalizing by the weights is invertible between the free form domain with its weighted norm and the direct-sum Hilbert space, so min–max identifies this index with the number of full eigenvalues below $2A^2+z$. Bracketing each effective eigenvalue counts its full multiplicity. Subtracting the $o(1)$ vacuum shift proves the excitation statement.

## 3. Transition amplitudes are diagonal traces

Along a convergent choice of cluster vectors, let $\psi$ be the limit in the effective eigenspace. More explicitly, on each normalized eigenvector in the cluster the Schur equation is $(I+B_A)u_A=0$ with $u_A=W_P^{1/2}P\Psi_A$ and $B_A$ converging in norm to a compact operator. The uniform bound of $PV_AP$ and the $o(1)$ Schur correction give $\|u_A\|\le C\|P\Psi_A\|+o(1)\|u_A\|$. Compactness then follows from $u_A=-B_Au_A$. The $Q$ component tends to zero in norm by the complementary equation. Convergent subsequences of orthonormal physical eigenbases therefore give effective orthonormal eigenbases, by the multiplicity just proved; linear combinations give the same conclusion for arbitrary vectors within one cluster.

For fixed $k$, the current estimate gives $\|R_k\eta_A\|\le C_k\|G^{1/2}\eta_A\|$, hence $A R_k\eta_A\to0$. Acting on the bare vacuum, the density creates only a one-pair singlet, with colour factor $\sqrt3$. Fixed-shell first-order rotation in the folded block gives the rescaled orbital coefficient

$$
A(F_k)_{+,s;-,t}
 \longrightarrow \frac{\pi}{2}
 \left(s\langle\chi_s,f_k\chi_t\rangle-t\langle\phi_s,f_k\phi_t\rangle\right)
 =-\tfrac12\int_0^1\phi_s(z)\chi_t(z)f_k'(z)\,dz ,
\quad f_k(z)=\cos(\pi kz).
$$

The integration by parts has no endpoint term. The exact commutator gives $|A(F_k)_{+,s;-,t}|\lesssim_k\min(1,A/(s+t))$ and the shifts restrict support to $|s-t|=k$ or $s+t=k$. On the infinite bands with $s>2k$, $W_P\gtrsim\min(s^2,As)$. The squared norm of the $W_P^{-1/2}$-weighted rescaled source beyond $R>2k$ is therefore bounded by

$$
C_k\left(\sum_{R<s\le A}s^{-2}+\sum_{s>\max(A,R)} A s^{-3}\right)
 \lesssim_k R^{-1}.
$$

Thus the finite-coordinate calculation passes to the limit in the dual form norm. The trace theorem identifies the functional first on products, then on the effective form domain. Up to the consistent choices of phases,

$$
A\langle\Psi_A,R_k\Omega_A\rangle
 \longrightarrow \frac{\sqrt3\,\pi k}{2}
    \int_0^1\sin(\pi kz)\overline{\psi(z,z)}\,dz .
$$

At $\lambda=0$ the effective ground state has diagonal $\sin(\pi z)$; for $k=1$ the result is $\sqrt3\pi/4$. Squaring agrees with the limit of $A^2$ times the free strength in equation (14) of the fixed-box note.

## 4. Why coverage holds, and how to make it fail

Suppose an effective eigenfunction $\psi$ vanishes on the diagonal. Its exchange-symmetrized sum has both value and normal derivative zero there: the value by hypothesis, the derivative by reflection symmetry. On an interior diagonal segment, extend its restriction from one triangle by zero across the segment. Both matching traces vanish, so the extension is a weak solution with bounded potential and no interface distribution. [Unique continuation](https://sites.math.washington.edu/~blwilson/Nodal/Aronszajn.pdf) forces the sum to vanish, first in that triangle and then in the other by symmetry. Thus $\psi$ is exchange-odd. At $x=0$ it has zero value by its original Dirichlet condition and zero normal derivative inherited from the Neumann condition at $y=0$. Apply zero extension and unique continuation again, locally away from the corners, to get $\psi=0$. This proof works for every vector in an eigenspace, not just for a symmetric basis choice.

Completeness of the diagonal sines implies that the infinite family of limiting transition functionals has trivial joint kernel on each eigenspace. In finite dimension the nested kernels stabilize; hence finitely many modes suffice and have a positive minimum singular value. Take the largest cutoff and smallest bound across the finite list. The transition convergence on subsequences of cluster bases then transfers the bound with fixed slack to the complete physical clusters, proving the $A^{-2}$ strength estimate.

For comparison, if both coordinates had identical endpoint conditions, the exchange-odd eigenspaces of the corresponding effective operator would be invisible to every diagonal source. This control isolates why the opposite boundaries matter. It does not assert a result for a different microscopic lattice. The present proof does not give a simultaneous mesh and volume limit, coverage at fixed nonzero $g$, or bounds uniform in the number of clusters.

## 5. Numerical check

The [companion script](check_window.py) tests these steps on the chain. It is a floating-point check, not part of the proof.

- On six sites the four lowest neutral excitations of the full Gauss-singlet Hamiltonian agree with the one-pair block. At $\lambda=2$ and $\lambda=20$ their difference, in units $mL^2$, is below $1.6\times10^{-7}$ at $A=128$. The factor gained per doubling of $A$ rises from 12 to 16, consistent with $A^{-4}$.
- Galerkin bases of $10^2$ and $14^2$ products give the same effective eigenvalues to $2\times10^{-5}$. The lowest three are $\nu_j(2)=3.0377,\ 12.6781,\ 12.8877$ and $\nu_j(20)=7.3993,\ 15.5791,\ 18.2161$. At $\lambda=0$ the script recovers $(\pi^2/2)(s^2+t^2)$ and the $k=1$ strength $3\pi^2/16$.
- The map $(x,y)\mapsto(1-y,1-x)$ preserves both sets of endpoint conditions and $|x-y|$. It sends $\psi(z,z)$ to $\psi(1-z,1-z)$, and $\sin(\pi k(1-z))=(-1)^{k+1}\sin(\pi kz)$. An effective level that is even under the map therefore couples only to odd $k$, and an odd level only to even $k$. The computed amplitudes $T_k$ show this pattern. The nearly degenerate second and third levels at $\lambda=2$ have least joint singular value $1.899$ over $k\le6$.
- At $\lambda=20$ and $A=16$, the one-pair levels extrapolated in $1/N$ from $N=32,64,128$ lie below $\nu_1,\nu_2$ by $0.537$ and $0.746$ in units $mL^2$. The level-independent part is $-C_F\lambda/(\pi A)=-0.531$: each quark's rest energy changes by $-C_Fg^2/(2\pi m)$, the first-order form of $m\to(m^2-C_Fg^2/\pi)^{1/2}$ in this normalization. Together with the $p^4$ kinetic term the estimate is $0.530$ and $0.764$. The remaining differences are not modelled here.

```sh
OPENBLAS_NUM_THREADS=2 python3 papers/fixed-box-continuum/check_window.py
```
