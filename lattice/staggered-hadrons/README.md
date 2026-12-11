# Finite hadronic bands in an open staggered colour chain

This benchmark imposes Gauss's law before counting states. It uses a one-dimensional open spatial chain, one staggered fermion in the fundamental of $SU(3)$, zero exterior colour flux, and all baryon numbers. The link electric energy is the quadratic Casimir of the accumulated colour charge up to that link. The nearest-neighbour hopping transports a quark between staggered sites, and can create a particle–hole pair relative to the staggered sea. The physical problem is source-free. [Comparison with external static sources](https://github.com/arivero/qcdstring/blob/8604a8c/outputs/2025-where-the-flux-lives/staggered-string-mixing.md)

The [colour-singlet basis](gauss_chain.py) is indexed by interlacing colour shapes. At baryon number $B$ on an even chain of $N$ sites the total quark occupancy is $3(N/2+B)$; the final colour representation is a singlet. Different intermediate link representations carry their actual electric Casimirs. With dimensionless mass $m=2$, electric coefficient $K=1$ and hopping magnitude $t=1/4$, [low-energy shells](shell.py) can be enumerated without building the entire spatial Hilbert matrix.

The [witness calculation](certified_bands.py) compares low blocks and their one-hop exteriors by a Schur bound. A floating-point eigensolver proposes approximate eigenvectors; rounded integer Gram and residual calculations with explicit norm allowances enclose the eigenvalues. The output also bounds sectors outside the low-energy truncation, and encloses the vacuum-subtracted heat trace at the supplied times. The excitation cutoffs are relative to the vacuum energy in the same box.

| Sites | Full Gauss-singlet dimension, all baryon numbers | Excitations below 7.4 | Excitations below 11 | Global gap interval |
|---:|---:|---:|---:|---:|
| 2 | 6 | 3 | 4 | 5.341248–5.341266 |
| 4 | 92 | 7 | 18 | 5.341167–5.341312 |
| 6 | 2,074 | 11 | 38 | 5.340890–5.341422 |
| 8 | 58,202 | 15 | 63 | 5.340174–5.341757 |
| 10 | 1,882,960 | 19 | 92 | 5.338344–5.342386 |
| 12 | 67,329,992 | 23 | 125 | 5.333578–5.343392 |

These are six finite-volume tests at one set of lattice couplings. On a given box, the counts allow a proposed family of hadronic operators to be tested against an independently constrained number of states. They do not extrapolate the four-dimensional massive-QCD theorem or establish its gap. The calculation uses Python 3, NumPy and SciPy. [Complete numerical witnesses](results/certified-bands.json)

Run in this directory:

```sh
OPENBLAS_NUM_THREADS=1 python3 certified_bands.py --heat --output /tmp/pion-bands.json
```

## Two-stage count beyond 24 sites

The one-stage witness returns undecided at 26 sites. The [two-stage count](two_stage_bands.py) reuses the integer verifiers of this directory, as [twelve_site_schur.py](twelve_site_schur.py) does at twelve sites, and keeps every large matrix sparse. It retains every Gauss-singlet path with $3H_0\le 64$. A Schur complement on the remaining paths uses the floor from `certified_bands.exterior` and a row-sum bound on the one-hop coupling. The result is an integer matrix whose negative inertia bounds that of $H-z$ for every $z$ up to a chosen threshold. `refinement_count.schur_inertia` counts that inertia around the low-energy coordinates. Integer variational columns give the matching lower counts, and a Collatz–Wielandt vector gives the vacuum and sector floors. Floating point only proposes vectors; every inequality is checked in integers or rationals.

| Sites | Retained neutral paths | Excitations below 7.4 | Global gap interval |
|---:|---:|---:|---:|
| 24 | 59,359 | 47 | 5.339610–5.341620 |
| 26 | 77,427 | 51 | 5.339189–5.341704 |
| 28 | 99,028 | 55 | 5.338768–5.341913 |
| 32 | 154,381 | 63 | 5.336451–5.342349 |
| 36 | 228,682 | 71 | 5.332654–5.343007 |
| 40 | 325,451 | 79 | 5.325909–5.343976 |

Each count consists of $N-1$ neutral levels and $N/2$ levels in each of the sectors $B=\pm1$. At 8, 12, 16 and 24 sites the gap intervals lie inside those of the one-stage witness. The couplings, the cutoff and the finite-volume scope are the same as above. The last digits of the intervals can depend on the NumPy and SciPy versions, which the output records. [Two-stage witnesses](results/two-stage-bands.json)

The full list takes about six minutes on two cores:

```sh
OPENBLAS_NUM_THREADS=2 python3 two_stage_bands.py --sites 24 26 28 32 36 40 --output /tmp/two-stage-bands.json
```

## Fixed physical length and string radius

At length eight the lattice spacing is $a=8/N$. The electric coefficient is $a/2$ and the hopping magnitude is $1/(2a)$. Below neutral excitation energy 7.4, the [integer Schur test](refinement_count.py) certifies counts of 3, 8, 12 and 21 at four through ten sites. The [full-sector calculation](fixed_radius.py) measures the worst squared projection for both endpoint orientations at radius caps three and four. At twelve sites a [variational lower bound](twelve_site_count.py), [two-stage Schur upper bound](twelve_site_schur.py) and [free-fermion comparison](free-comparison.md) establish exactly 27 neutral excitations. The [nested-subspace angles](twelve_site_angles.py) compare shorter and longer strings on that band. The [two-moment certificate](radius-moments.md) determines the exact minimum physical radius for both orientations on each of the five meshes. The sharp common radius is $12/5$, with worst squared projection above 0.09 on all five. At twelve sites radius two gives a lower bound of 0.134. Its variational witness uses only the interacting vacuum. The [whole-band projection proof](twelve-site-frame.md) gives a lower bound above 0.18 for radius four. [Derivations and comparison](../../papers/hadron-coverage/paper.md#fixed-physical-radius-and-both-endpoint-orientations)

From this directory, the independent count and the full-sector measurements can be reproduced with:

~~~sh
OPENBLAS_NUM_THREADS=2 python3 refinement_count.py --output /tmp/refinement-count.json
OPENBLAS_NUM_THREADS=1 python3 radius_moments.py --output /tmp/radius-moments.json
OPENBLAS_NUM_THREADS=2 python3 fixed_radius.py --output /tmp/fixed-radius.json
OPENBLAS_NUM_THREADS=2 python3 twelve_site_schur.py --output /tmp/twelve-site-schur.json
OPENBLAS_NUM_THREADS=1 python3 free_comparison.py --output /tmp/free-comparison.json
OPENBLAS_NUM_THREADS=2 python3 twelve_site_frame.py --output /tmp/twelve-site-frame.json
OPENBLAS_NUM_THREADS=2 python3 twelve_site_angles.py --caps 160 185 210 230 250 --output /tmp/twelve-site-angles.json
~~~
