# A lower bound on the twelve-site one-string projection

In the open neutral chain with $N=12$, $L=8$, $m=2$, $K=1/3$ and $t=3/4$, let $S$ project onto the excitations below 7.4 above the exact vacuum. The [independent count](free-comparison.md) gives $\operatorname{rank} S=27$. Let $Y$ have as columns the 27 vacuum-subtracted directed strings of physical length at most four, acting on the exact vacuum. Then
$$
 \inf_{s\in\operatorname{ran}S,\ \|s\|=1}\|P_Ys\|^2>0.18 .
$$
Here $P_Y$ is the orthogonal projection onto the range of $Y$. The numerical angle on the largest Galerkin subspace was 0.935059. The lower bound allows errors in the whole low subspace and in the vacuum used to create its sources. [Dyadic verifier](twelve_site_frame.py) · [Verification margins](results/twelve-site-frame.json)

## Locating two subspaces

Number energies from zero, starting with the unique vacuum. In the neutral free staggered chain the first excitation requires a particle and a hole of energies at least two each. Dropping the positive electric term and using the free sea bound $E_{\rm sea}>-4.38$ from the [count](twelve_site_count.py) gives $E_1>-0.38$ by min–max. The diagonal core $9H_{\rm diag}\le250$ has 446117 rows. Its lowest 28 floating eigenvectors propose a dyadic matrix $X$ and diagonal Ritz energies $D$. Extend $X$ by zero to the whole sector. Direct integer witnesses give
$$
 \|X^*X-I\|<10^{-4},\quad \|HX-XD\|<0.34,\quad
 \|(H-D_{00})x_0\|<0.054,\quad -3.90<D_{00}<-3.89,\quad D\le2.77 I .
$$
The residual includes all one-hop exterior rows. The distance from $D_{00}$ to the spectrum is at most $0.054/\|x_0\|<0.055$. Only the ground eigenvalue can lie there. In particular $E_0>-3.955$. The 27-state count places the complementary spectrum of the lowest 28-dimensional space at or above $E_0+7.4>3.445$.

Let $P$ denote the exact lowest 28-dimensional projection and $W=X(X^*X)^{-1/2}$ the polar isometry. The Gram bound gives $\|W-X\|<10^{-4}$. With $H_>$ the restriction to $1-P$, the Sylvester equation for $(1-P)X$ has right-hand side $(1-P)(HX-XD)$. Its inverse integrates $e^{-tH_>} (\cdot)e^{tD}$ from zero to infinity. Thus
$$
 \|(1-P)W\|<\frac{0.34}{(3.445-2.77)\sqrt{1-10^{-4}}}<0.505 .
$$
For equal finite ranks this is the distance of the two projections. Let $P_0$ denote the vacuum projection, $\Omega$ its unit vector and $w_0$ the first column of $W$. The single-vector residual gives $\|(1-P_0)w_0\|<0.054/3.51+10^{-4}<0.016$. Choose the phase so $\langle w_0,\Omega\rangle\ge0$. This gives $\|x_0-\Omega\|<0.0162$ by the chord formula for unit vectors and $\|x_0-w_0\|<10^{-4}$. Writing $W_e$ for the 27 excited columns of $W$, subtraction of the vacuum projections gives
$$
 \|S-W_e W_e^*\|<0.522 .
$$

## Bounding the trial space

Let $Z$ be the dyadic raw source columns computed from $x_0$, including every exterior output row. Write $A=(I-x_0x_0^*)Z$, and $X_e$ for the last 27 columns of $X$. Every root generator $E_{xy}$ has norm at most three by the sum of its three colour terms. Every column of $Z$ differs from $E_{xy}x_0$ by less than 0.002. Integer Gram products and positive rational pivots check
$$
 \|Z\|<6,\qquad A^*A>(3/2)^2 I,\qquad
 (X_e^*A)^*(X_e^*A)>0.90\,A^*A .
$$
Since $A$ and $X_e$ both have 27 columns, the last inequality bounds the smallest singular value of $X_e^*A(A^*A)^{-1/2}$ by $\sqrt{0.90}$ from below. Replacing $X_e$ by $W_e$ changes it by less than $10^{-4}$. Consequently each unit vector in $W_e$ projects onto $A$ with norm greater than 0.948.

Changing the input from $x_0$ to $\Omega$ and projecting gives
$$
 \|Y-A\|\le\sqrt{27}(0.002+3\cdot0.0162)
             +\|P_0-x_0x_0^*\|\,\|Z\|<0.362 .
$$
The projection factor here is less than $0.016+(2+10^{-4})10^{-4}$. The trial matrix $Y$ therefore has full column rank. Applying its orthogonal complement to $A(A^*A)^{-1/2}$ bounds $\|P_Y-P_A\|<0.242$.

For a unit vector $s$ in $S$, its angle to $W_e$ has sine below 0.522. Its projection onto $A$ has norm greater than $0.948\sqrt{1-0.522^2}-0.522\sqrt{1-0.948^2}>0.640$, by the triangle inequality for angles, or Cauchy–Schwarz after splitting a unit vector into its parallel and perpendicular components. The same argument for $A$ and $Y$ gives
$$
 \|P_Ys\|>0.640\sqrt{1-0.242^2}-0.242\sqrt{1-0.640^2}>0.43 .
$$
Squaring proves the claim.

## Arithmetic and reproduction

Run with Python, SciPy and NumPy from this directory:

~~~sh
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=1 python3 twelve_site_frame.py --output /tmp/twelve-site-frame.json
~~~

Eigenvectors only propose witnesses. The Hamiltonian grid is $2^{-23}$ and the vector grid $2^{-24}$. Each row and column of the rectangular full action on the core has at most $3(12-1)+1=34$ entries. Exact integer square roots applied to rational hopping coefficients bound the rounding error in operator norm by $34\,2^{-23}$. The verifier bounds residual rounding by its Frobenius norm. Each adjacent root matrix has at most three entries in each row and column. Its dyadic entry error therefore contributes at most $3\,2^{-24}$ times the input norm. Each destination amplitude is rounded to a $2^{-34}$ grid, giving an additional Euclidean error at most $\sqrt{n_{\rm dst}}\,2^{-35}$. The recursive commutator adds the errors of its two branches and uses the exact root norm bound three at each stage. The final rounding to $2^{-23}$ is included. All products use bounded integers or integer-valued binary64 dot products whose absolute partial sums are below $2^{52}$ by Cauchy–Schwarz. The final small Gram comparisons use exact rational symmetric elimination.
