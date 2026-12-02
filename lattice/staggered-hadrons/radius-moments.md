# The minimum meson-string radius from two source moments

On the five open staggered chains with $L=8$, $a=8/N$, $m=2$, $K=a/2$ and $t=1/(2a)$, include meson bilinears with both endpoint orientations, acting on the interacting vacuum and centered after insertion. For the entire neutral excited band below $s=7.4$, the minimum physical radii are $2,4/3,1,12/5,2$ at $N=4,6,8,10,12$. The independently counted band dimensions are $3,8,12,21,27$. Odd bond distances through $2q-1$ provide $2q(N-q)$ columns. The first $q$ allowed by that dimension count suffices on every tested mesh. Thus $12/5$ is the sharp common radius, and the least squared projection exceeds 0.09 at that radius throughout the five-box series. At twelve sites the forward-only sources miss at least seven dimensions at exactly the endpoints where the two orientations certify the whole band. The certificate uses the full Hamiltonian action on a vacuum witness and two moments of the sources. [Verifier](radius_moments.py) · [Recorded bounds](results/radius-moments.json) · [Counts through ten sites](refinement_count.py) · [Twelve-site count](free-comparison.md)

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
