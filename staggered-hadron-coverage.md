# How long must a meson trial string be?

The [finite open colour chain](lattice/staggered-hadrons/README.md) provides a test of a specific proposed matching from hadron operators to the gauge-invariant quark Hilbert space. Gauss's law, the Hamiltonian and the interacting ground state stay fixed within each comparison. Extend a meson trial operator by transporting a quark between staggered sublattices with the straight colour Wilson line. Apply it to the interacting vacuum and remove its vacuum component.

On an open chain with an even number $N$ of sites use just one directed bilinear per unlike-sublattice pair, from the even site to the odd site. There are $N-j$ such pairs at odd separation $j$. For maximum range $2q-1\le N-1$ the number of columns is therefore
$$
 d_{\rm trial}(q)=\sum_{j=1}^q[N-(2j-1)]=q(N-q).
$$
For an observed neutral band of dimension $d$, every family with $q(N-q)<d$ has zero lower frame bound. If $d>N^2/4$, even this unrestricted one-string family cannot cover the band. Above the counting threshold one must still test the overlap. Write $U$ for orthonormal columns spanning the measured band, $V$ for the trial columns and $P_V$ for their orthogonal projection. The smallest eigenvalue of $U^*P_V U$ measures the least squared overlap over all unit vectors in that band. This test permits a different linear combination of trial operators for each physical state.

At physical length 8 in the normalization of the [refinement calculation](lattice/staggered-hadrons/refinement.py), the numerical neutral spectrum below excitation energy 7.4 gives the following results. In each row the first range allowed by counting actually works.

| Sites | Spacing | Neutral levels | Shorter range and column count | First sufficient range and column count | Least squared overlap |
|---:|---:|---:|---|---|---:|
| 8 | 1 | 12 | 1 bond, 7 | 3 bonds, 12 | 0.993463 |
| 10 | 0.8 | 21 | 3 bonds, 16 | 5 bonds, 21 | 0.977710 |

At ten sites and physical length 12 the same energy cutoff gives 16 neutral levels; three bonds and 16 columns give 0.996590. Charged operators require their own comparison. At ten sites and length 8 there are nine states in the tested $B=+1$ band, but only five site-local baryon columns. Including the specified split baryons gives 13 columns and a measured lower frame bound of 0.933452. These positive overlap values are sparse-eigensolver measurements. The dimension obstruction is exact for any band of the stated dimension; the [dyadic eigenvalue enclosures](lattice/staggered-hadrons/results/certified-bands.json) refer to the distinct fixed-coupling series.

At fixed $m=2$, $K=1$, $|t|=1/4$ the independent shell calculation reaches sixteen sites for both windows (31 and 203 excitations) and twenty-four for the narrower window (47 excitations). At twenty-four sites the full singlet space has 429,600,060,173,571,952 states. The enclosed global gap is [5.140254, 5.354970] in lattice energy units. The enclosure widens with volume. It does not imply a thermodynamic or continuum gap. [Two-window data](lattice/staggered-hadrons/results/certified-larger.json) · [Narrow-window data](lattice/staggered-hadrons/results/certified-one-hadron-large.json)

## Reproduction and scope

The chain uses the staggered mass, hopping and electric Casimir coefficients in the scripts. Those coefficients follow the stated trajectory in the fixed-physical-length comparison and remain fixed in the separate certified series. The [colour-Fock oracle](lattice/staggered-hadrons/fock_oracle.py) supplies an independent small-volume calculation. It tests the singlet Hamiltonian and trial Gram matrices directly. [Oracle output](lattice/staggered-hadrons/results/independent-fock.json) · [Eight-site refinement](lattice/staggered-hadrons/results/fixed-length-small.json) · [Ten-site refinement](lattice/staggered-hadrons/results/fixed-length-10.json) · [Baryon range tests](lattice/staggered-hadrons/results/charged-range.json)

In the directory `lattice/staggered-hadrons` use a single BLAS thread for reproducibility. The refinement example is `OPENBLAS_NUM_THREADS=1 python3 refinement.py --sites 10 --lengths 8 12 --output /tmp/staggered-refinement.json`. The basic small-box tests and the independent heat-trace bounds have their own [instructions](lattice/staggered-hadrons/README.md). The one-dimensional staggered theory is a controlled comparison. The four-dimensional release provides the interpolating fields and continuum identities; corresponding four-dimensional band counts and overlaps are open.
