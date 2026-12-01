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
