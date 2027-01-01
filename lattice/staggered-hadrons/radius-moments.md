# The minimum meson-string radius from two source moments

On the five open staggered chains with $L=8$, $a=8/N$, $m=2$, $K=a/2$ and $t=1/(2a)$, include meson bilinears with both endpoint orientations, acting on the interacting vacuum and centered after insertion. For the entire neutral excited band below $s=7.4$, the minimum physical radii are $2,4/3,1,12/5,2$ at $N=4,6,8,10,12$. The independently counted band dimensions are $3,8,12,21,27$. Odd bond distances through $2q-1$ provide $2q(N-q)$ columns. The first $q$ allowed by that dimension count suffices on every tested mesh. Thus $12/5$ is the sharp common radius, and the least squared projection exceeds 0.09 at that radius throughout the five-box series. At twelve sites the forward-only sources miss at least seven dimensions at exactly the endpoints where the two orientations certify the whole band. The certificate uses the full Hamiltonian action on a vacuum witness and two moments of the sources. [Verifier](radius_moments.py) · [Recorded bounds](results/radius-moments.json) · [Counts through ten sites](refinement_count.py) · [Twelve-site count](free-comparison.md)

### Six finer meshes require both more states and more columns

The [integer interval calculation](pair-window.js) extends the **lower count** beyond the five meshes. It uses $N^2/4+1$ trial vectors, so it avoids any diagonalization in the full colour-singlet basis. At $N=14$ at least 40 positive neutral levels lie below 7.4. A single bond in both orientations can supply at most 26 directions. At $N=24$ at least 32 directions still escape the 46 columns. Thus the worst squared projection of this band onto the centered bidirectional one-link span is **exactly zero on each of the six new meshes**. This statement concerns the span of the specified operators, with no separate time translations in the span.

| $N$ | Sea scalar $c$ at most | Vacuum loss at most | Negative pivots | Positive levels at least | Missing at least | Radius at least |
|---:|---:|---:|---:|---:|---:|---:|
| 14 | 0.49899 | 0.04582 | 41 | 40 | 14 | $12/7$ |
| 16 | 0.60520 | 0.04847 | 49 | 48 | 18 | $3/2$ |
| 18 | 0.70874 | 0.05039 | 57 | 56 | 22 | $4/3$ |
| 20 | 0.80825 | 0.05174 | 65 | 64 | 26 | $6/5$ |
| 22 | 0.90303 | 0.05266 | 73 | 72 | 30 | $12/11$ |
| 24 | 0.99279 | 0.05328 | 79 | 78 | 32 | $1$ |

**Energy origin and interacting vacuum.** Subtract only the free sea energy $E_f$. In the massive free orbitals let $P_l$ project onto the sites to the left of the cut $l$. Denote its particle-to-particle and filled-to-filled blocks by $P_l^{++}, P_l^{--}$, its $+-$ block by $C_l$ and set $A_l=P_l\operatorname{diag}(-I_-,I_+)P_l$ in filled-then-empty order. The electric energy is positive, with coefficient $K=4/N$. On the neutral singlet sea its scalar and bounds for the one-pair and two-pair components of its image are
$$
 \begin{split}
 c&=4K\sum_l\|C_l\|_{\rm HS}^2,\qquad
 Z_1=\sqrt3\, C_F K\sum_l (A_l)_{+-},\\
 \|Z_2\|^2&\le8K^2\sum_{l,j}|\operatorname{tr}(C_l^\dagger C_j)|^2,
 \qquad C_F=4/3.
 \end{split}
$$
The charge-square contraction is the [one-pair compression](../../papers/heavy-meson-band-count/paper.md#deriving-the-coefficient) in the exact massive frame. For two pairs, the ordered tensor is the sum of $(C_l\otimes T^a)^{\otimes2}$ with coefficient $K$. Its squared norm has the factor $8/4$ from the colour trace. Antisymmetrization on particles and holes costs at most two in norm. The cut blocks need not be orthogonal, so the double sum is retained.

On the sea complement drop the electric form in the diagonal block only. The free floor is 4 for one pair and 8 for two pairs. The Schur complement at $c-0.06$ is positive since $c<1$ and
$$
 \frac{\|Z_1\|_{\rm HS}^2}{4-c}+\frac{\|Z_2\|^2}{8-c}<0.06 .
$$
Thus $c-0.06<E_0-E_f\le c$. The free floor on the complement also gives simplicity. No trial estimate of the excited levels was used for the vacuum lower bound.

**Counting.** In the sea and all one-pair singlets subtract the additional scalar $c$. The matrix has zero vacuum diagonal and vacuum column $Z_1$. On a pair matrix $f$ its excited block is
$$
 (E_i+E_j) f_{ij}
 +C_F K\sum_l\big[(A_l)_{++} f-f (A_l)_{--}-2P_l^{++}fP_l^{--}\big]_{ij}.
$$
We use real standing waves. For $1\le j\le N/2$ put $\theta_j=j\pi/(N+1)$, $p_j=(N/8)\cos\theta_j$, $E_j=\sqrt{4+p_j^2}$. The wave on each sublattice is $2\sin(x\theta_j)/\sqrt{N+1}$, mixed by the normalized two-component eigenvectors of the matrix with diagonal $(-2,2)$ and off-diagonal $p_j$. Shifting the site origin or reversing the even box merely interchanges sublattices. Each negative pivot at 7.31 gives by min–max a level below $E_f+c+7.31<E_0+7.4$. Subtract one for the unique vacuum.

Run `node pair-window.js` here. All decisions use interval endpoints on the grid $2^{-384}$, directed integer division and integer square roots. The alternating Machin and reduced sine series include the first omitted term. Each symmetric diagonal elimination admits a pivot only when its interval excludes zero. The interval signs determine the negative inertia without conditioning an eigenvector basis. Decimal output rounds bounds up.

At fixed length the continuum Hamiltonian has compact resolvent and the [spectral convergence theorem](../../papers/fixed-box-continuum/paper.md#4-the-limiting-hamiltonian-and-its-spectrum) bounds the number below a fixed finite energy on all sufficiently fine meshes. Use a slightly larger cutoff off the limiting spectrum if necessary. The number of one-link columns therefore eventually exceeds the required dimension. This removes the **counting** obstruction only. The bounds $3a$ in the table tend to zero when continued as lengths, so they give no uniform positive physical radius. The next estimate bounds the fourteen-site count by 45. A matching upper count of 40 and a source-angle certificate remain open, as does a uniform overlap estimate after the counting obstruction disappears.

### An upper count from triality at fourteen sites

At $N=14$ there are **40 through 45** positive neutral levels below $7.4$. Thus the two orientations on bonds of lengths one and three provide enough columns by dimension. The angle of their span still needs a witness. First use one vector to obtain 48, then four directions to obtain 45.

Work relative to $E_f$. Let $F$ embed the sea and all 49 free singlet pairs, $L_f$ be the free energy on this space and $D_f=8I-L_f>0$. On its complement the free energy is at least eight. Since $E_0-E_f\le c<1/2$, the desired band lies below $7.9$. With $V$ the electric term the [two Schur complements](free-comparison.md#reduction-to-37-free-states) give the upper count by the negative index of
$$
 D_f^{-1}-F^*(0.1+V)^{-1}F.
$$
One strictly positive direction in this matrix leaves at most 49 levels including the unique ground state.

Let $d(S)$ be the real sea Slater minor for a seven-site subset $S$ of one colour, with $\sum d(S)^2=1$. A move is allowed if site 1 is filled and 14 empty. Denote by $S'$ the set after that move. Act on the free sea with $\sum_a c_{14,a}^\dagger c_{1,a}/\sqrt3$ to obtain $\phi$ in the image of $F$. Put
$$
 z=\sum_{\rm allowed}d(S)^2,\qquad
 b=\sum_{\rm allowed}|d(S)d(S')|.
$$
The three colours give norm squared $z+2|\langle c_{14,1}^\dagger c_{1,1}\rangle|^2$ and vacuum weight $3|\langle c_{14,1}^\dagger c_{1,1}\rangle|^2$. The pair part of $D_f^{-1}$ is at least $1/4$. Thus its quadratic form on $F^*\phi$ is at least $(z-b^2)/4$.

Call a cut bad for $S$ if its prefix occupancy differs from that of the alternating one-colour sea. Let $p_j$ sum $d(S)^2$ over sets with $j$ bad cuts, and $q_j$ the sum restricted to allowed sets **before** moving. For three such sets with $i,j,k$ bad cuts, every common good cut after moving one colour has total triality $-1$ modulo three. On this occupation sector each such cut costs at least $C_F K=8/21$. The electric term commutes with site occupations. Consequently its shifted inverse is bounded above by a diagonal function of the number of cuts with nonzero triality. The three diagonal colour contributions are bounded together by
$$
 B=\sum_{i,j,k}\frac{p_i p_j q_k}{0.1+(8/21)\max(0,13-i-j-k)} .
$$
For each cross term of this diagonal majorant use the absolute overlap on the two changed colours and the global bound $10$ on the inverse. The six terms, including the factor $1/3$, cost at most $20 b^2$.

The verifier uses the same enclosed orbitals and expands each minor in its last column, reusing minors of the preceding columns. Summing all 3,432 subsets gives $z>0.92566$, $b<3.77\times10^{-7}$, $B+20b^2<0.20468$ and $(z-b^2)/4>0.23141$. These strict inequalities give the required positive direction. The end-to-end hop is only an upper-count witness. It is not among the proposed short interpolators.

**Four simultaneous directions.** Improve the upper count to 45 by using the four directed site moves $1\to14$, $1\to12$, $3\to14$ and $13\to2$ in the same normalization as $\phi$. Number sites from one here and from zero in the verifier.

Let $\phi_i$ denote the four free-sea images, $v_i=F^*\phi_i$, and $\theta=(0.1+13\cdot8/21)^{-1}$. On an occupation pattern with $u$ cuts of nonzero total triality the diagonal inverse majorant is $r(u)=(0.1+8u/21)^{-1}$. Subtract the common scalar $\theta$ from both terms of the small comparison. The first term now has matrix
$$
 L_{ij}=v_i^*(D_f^{-1}-\theta I)v_j .
$$
For a move $h\to a$ its coordinates are $\sqrt3\sum_{b\ {\rm filled}}\psi_b(a)\psi_b(h)$ on the vacuum and $\psi_p(a)\psi_b(h)$ on a particle–hole singlet $(p,b)$. This uses the real free orbitals above. Thus $L$ involves only one-body data.

For each possible final one-colour set $S$, write $d_i(S)$ for the absolute initial minor if the move $i$ leads to $S$, and zero otherwise. Let $n(S)$ count cuts where the prefix charge of $S$ differs from its alternating reference modulo three, and set $b_i=\sum_S d_i(S)|d(S)|$. For two spectator colours with $j,k$ bad cuts, at least $\max(0,n(S)-j-k)$ cuts have nonzero total triality. The absolute entries of the compression of the **diagonal majorant minus $\theta$** are therefore bounded by
$$
 T_{il}=\sum_S d_i(S)d_l(S)\sum_{j,k}p_jp_k
 [r(\max(0,n(S)-j-k))-\theta]+2(10-\theta)b_i b_l .
$$
The sum treats moves on the same colour. The second term handles different colours by absolute overlaps. One first bounds the inverse in operator order by the diagonal majorant, then bounds entries of the latter. An entrywise inequality for the original inverse is not needed.

The outward lower bounds on $L_{ii}-T_{ii}-\sum_{j\ne i}(|L_{ij}|+T_{ij})$ are $0.03079,0.01371,0.01371,0.03643$. Strict diagonal dominance gives four positive directions, so at most $50-4=46$ levels including the vacuum can lie in the window. This still leaves the upper count five above the lower certificate.

## Why a variational energy gives an angle

Subtract the vacuum energy and restrict to its orthogonal complement. Let $S$ project onto the energies below $s$, and suppose its independently known dimension is $d>0$. Let $b<s$ bound the excitation energies from below. For a matrix of centered columns $Y$, choose a $d$-dimensional trial subspace $M\subset\mathrm{ran}\,Y$ on which the Rayleigh quotients are at most $r<s$. The operator inequality $H-E_0\ge b S+s(I-S)$ gives $\|Sx\|^2\ge (s-r)/(s-b)$ for every unit vector $x\in M$. The projection from $M$ to $S$ and its adjoint have the same least singular value because these spaces have equal finite dimension. Enlarging $M$ to the full trial span gives the same lower bound for $\|P_Yu\|^2$ for every unit $u\in\mathrm{ran}\,S$.

The trial energies use $Y^*Y$ and $Y^*(H-E_0)Y$. Equivalently, on this finite lattice these are the zero-time correlator and its negative right derivative. At fixed time $\ell>0$, the $d$th largest Ritz value $\theta_d$ of $e^{-\ell(H-E_0)}$ on $\mathrm{ran}\,Y$ gives the lower bound $(\theta_d-e^{-\ell s})/(e^{-\ell b}-e^{-\ell s})$. This follows by compressing $e^{-\ell(H-E_0)}\le e^{-\ell s} I+(e^{-\ell b}-e^{-\ell s})S$. The Rayleigh bound $r$ implies $\theta_d\ge e^{-\ell r}$ by scalar Jensen in the spectral measure of each unit vector in $M$. Integrating the two exponential differences gives a ratio at least $e^{-\ell(s-b)}(s-r)/(s-b)$. Here $b>2.9$ on every mesh. The fixed-time comparison at $\ell=0.1$ therefore gives a lower bound above 0.05 for the equal-time trial span throughout the five meshes. In either version the independent count rules out a state orthogonal to every column.

## Witness for the interacting vacuum

Write $H_f$ for the staggered mass and hopping terms. Its filled sea has energy
$$
  E_f=3N-3\sum_{j=1}^{N/2}\sqrt{4+(N\cos(j\pi/(N+1))/8)^2}
  \ \ge\ -3(N-1)N^2/1024 .
$$
Here $\sqrt{4+k^2}\le 2+k^2/4$ and the half-sum of squared cosines is $(N-1)/4$. The first excited neutral free singlet requires a particle and a hole, of energy at least two each. Dropping the nonnegative electric operator proves the absolute floor $f=4-3(N-1)N^2/1024$ for the second interacting eigenvalue. An upper bound for $E_0$ therefore gives $b=f-E_0^{\rm upper}$ for the angle estimate.

Starting from the filled even sublattice, the program grows a finite set of tableaux using the one-hop residual divided by the diagonal energy denominator. It then rounds the Hamiltonian on a $2^{-38}$ grid and checks the full residual of the proposed vector $v_0$ about a dyadic energy $c$. The residual includes all one-hop exterior rows. With $\eta$ the checked norm, $\|v_0\|$ within $10^{-8}$ of one and $f-c>3$, the ground energy is within $1.00001\eta$ of $c$. The component outside the exact ground state has norm at most $\eta/(f-c)$, by the spectral theorem. After choosing the vacuum phase, $\|v_0-\Omega\|\le 10^{-8}+1.001\eta/(f-c)$ using the chord formula and $\eta<10^{-4}$. The small coefficients discarded before applying the sources contribute their measured Euclidean norm to this bound. Call the resulting truncated vector $v$ and its error bound $\delta$.

## Transfer from computed columns to physical sources

Each exact root generator $E_i$ has norm at most three in the full colour Fock space. Let $Z$ collect the approximations to $E_iv$ after the last coefficient truncation. Define $e_Z^2$ by summing the squares of the individual action and truncation error bounds. For $p$ source columns,
$$
 \|[E_1\Omega,\ldots,E_p\Omega]-Z\|\le 3\sqrt p\,\delta+e_Z .
$$
A floating generalized eigenproblem with a small quadratic penalty on the mixing coefficients proposes a $p\times d$ matrix $B$. Round its entries to $2^{-20}$ and check $B^*B<u^2 I$ by exact rational positive pivots. This uses only the $d$ directions required by the count. At twelve sites it gives $u=38$.

Set $C=v^*ZB$ and $A=(I-vv^*)ZB$. The physical trial is $YB=(I-P_0)[E_1\Omega,\ldots,E_p\Omega] B$. The code constructs a matrix $Q$ with dyadic coordinates satisfying $\|Q-A\|\le e_Q$, where $e_Q=10^{-6}+\lceil\sqrt{nd}\rceil/(2\cdot2^{24})$ for $n$ retained rows (using the next integer also at a perfect square). To compare the exact and approximate centers, subtract $A$ from $(I-P_0)ZB$. The difference is $(I-P_0)v C-P_0 A$. Since $v^*A=(1-\|v\|^2)C$, this proves
$$
 \|YB-Q\|\le u(3\sqrt p\,\delta+e_Z)
       +\delta(\|C\|+\|A\|)+|1-\|v\|^2|\,\|C\|+e_Q=: e .
$$
The integer Gram bounds give $0.999 I<Q^*Q<1.001 I$, hence $\|A\|<1.002$ with the stated rounding budget. For the norm defect of $v$ the discarded coordinates are orthogonal to the retained ones. Their squared norm adds to the $3\cdot10^{-8}$ allowance for $v_0$.

The compressed integer energy gives $Q^*HQ\le t Q^*Q$ after admitting the rounding below. On these five meshes $0\le H-E_0\le 200I$. Indeed the mass is at most $6N$, the electric contribution is at most $4(N-1)[(N/2)^2+3N/2]/(3N)$, and the hopping norm is at most $6(N/16)(N-1)$. The free-sea lower bound controls the vacuum subtraction. Applying $(H-E_0)^{1/2}$ to $YB-Q$ and using $\|YBz\|\ge(0.999-e)\|z\|$ proves the variational bound
$$
 r\le\left(\frac{\sqrt{1.001(t-E_0^{\rm lower})}+\sqrt{200}\,e}{0.999-e}\right)^2 .
$$
The bound is on the physical centered sources acting on the exact vacuum. It can be checked without constructing any of the excited eigenvectors.

## Arithmetic

The certificate assumes IEEE binary64 round-to-nearest for dot products and sparse matrix multiplication. The floating eigenproblems choose the vacuum and mixing witnesses. The subsequent calculations admit the following errors.

* A cut admits at most three adjacent moves per row and per column. Exact integer square roots of the rational hopping weights determine their lower dyadic approximations. Including the diagonal, the Hamiltonian has at most 34 nonzero entries per row and column, and absolute row sums below 256 on these meshes. Entrywise quantization at scale $G$ costs at most $34/G$ in operator norm. A floating residual action and its exterior summation have at most 34 products per row. Their total error with $G=2^{38}$ is below $10^{-9}$, including the dyadic Hamiltonian error. A vector norm over fewer than $2^{26}$ entries is rounded up with a relative allowance of $10^{-8}$ and an absolute allowance of $10^{-13}$ before outward rational conversion.
* The longest admitted root is three bonds. Its commutator expansion contains at most four products of at most three adjacent roots. Each adjacent matrix is nonnegative, has norm at most three, and its dyadic lower approximation differs in norm by at most $3/2^{38}$. A floating adjacent action has at most three terms per output, giving additional norm error below $10^{-14}$ per unit input. Telescoping the products and adding the commutator branches costs less than $10^{-8}$ per column for $\|v\|<1.001$. The measured norm discarded from each output is added separately.
* To construct $Q$, the dots in $v^*Z$ are accumulated in blocks of 4,096. There are fewer than 2,048 blocks, at most 40 source columns and at most 27 trial directions. With $\gamma_k=ku/(1-ku)$, $u=2^{-53}$, this costs at most $\gamma_{6145}\|v\|\|Z_j\|<10^{-11}$ per component. The program checks $\|B\|<512$. Thus multiplication of the component errors by $B$ costs less than $4\cdot10^{-8}$. For the other mixing products even $\gamma_{42}\|Z\|_F\|B\|_F<3\cdot10^{-10}$ suffices since $\|Z\|_F<20$ and $\|B\|_F<2700$. These errors, including the outer product and subtraction, fit within $10^{-6}$ before the final coordinate rounding. The computed norm of $C$ receives an additional $10^{-4}$ allowance.
* The final Gram and energy products use the integer grid $2^{24}$ for $Q$, $2^{27}$ for the Hamiltonian, and $2^{21}$ for the rounded Hamiltonian image. Only rows in the support of $Q$ contribute to $Q^*HQ$. The verifier guards the int64 matrix product and checks that all absolute partial sums in the small dense integer dots fit below $2^{52}$ by Cauchy–Schwarz. The symmetrized energy and trial Gram are tested by rational positive pivots. The Hamiltonian grid error costs $34/2^{27}$. Rounding its action costs at most $1.002\lceil\sqrt{nd}\rceil/(2\cdot2^{21})$ in the Rayleigh quotient, using the checked Gram floor. Every published upper bound is rounded up and every overlap lower bound down.

Run from this directory with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 radius_moments.py --output /tmp/radius-moments.json`.
