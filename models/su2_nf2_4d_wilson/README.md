# Two colours with two degenerate fundamental Dirac flavours

With zero chemical potential and no electromagnetism, the chiral symmetry-breaking pattern $SU(4)\to Sp(4)$ gives five light directions in the chirally broken infinite-volume regime. They comprise three mesonic pions, a scalar $ud$ diquark and its antiparticle. With quark baryon number $1/2$ the latter carry $B=\pm1$ and the mesons carry $B=0$. Equal masses preserve the symplectic symmetry. Testing a pion–diquark degeneracy requires the corresponding operators and common normalizations. [Two-colour lattice spectrum](https://arxiv.org/abs/1109.3513)

The project's $3^3\times T$ Wilson ensembles at $am=0.15$ compare a flavour-charged meson and neutral glue. The measured change of the meson effective mass proxy from quenched to two sea flavours is $+0.0360(7)$ at $T=6$ on the hopping proposal. A separate static-source calculation tests flavour identities with two screened external sources. The source-free pair calculation below uses the same hopping-proposal configurations. [Wilson box and replay data](../../wilson-determinant-box.md) · [Simulation code and outputs](../../lattice/determinant-test/) · [Static-pair comparison](https://github.com/arivero/qcdstring/blob/1230eb8/outputs/2025-where-the-flux-lives/two-colour-screened-pair.md)

## What pion data predict about a diquark pair

For two equal Wilson flavours, the same quark propagator gives a five-component multiplet. Independent of a mass gap or a broken-phase assumption, the pion isoscalar and symmetric traceless pair correlators $C_{PP},C_{TT}$ determine the neutral diquark pair $D$ and the mixed correlator,

$$
    C_{DD}=\frac23 C_{PP}+\frac13 C_{TT},\qquad
    C_{PD}=\sqrt{\frac23}(C_{PP}-C_{TT}).
$$

In a positive vacuum reconstruction the two diagonal pair sources have identical spectral support. A signed five-point measurement requires additional orientation data. The [four-dimensional study](fiveplet.md) gives the finite-period results, the spinor selection rule in $2+1$ and the implications for two-channel unitarity. [PDF](fiveplet.pdf) · [Measured contractions](pair-data.npz) · [Estimates and blocking checks](pair-results.json)

## Neutral histories and charged states

In the [spatial Wilson Hamiltonian](../../papers/pion-algebra/paper.md), products of all three local pion fields at arbitrary times generate the whole half-filled sector in $3+1$ at fixed spacing. The large-volume version has local normality and occupation hypotheses. Single diquarks still lie outside that sector. This result uses a continuous-time Hamiltonian and does not establish a continuum limit of the operator map on the periodic Wilson ensembles above.

The [separate number-conserving comparison](../../papers/two-pion-energy/paper.md) has only one orbital per colour and flavour. At $I_3=2$ a separated diquark and antidiquark change the interaction from repulsion to attraction. The cubic box shift vanishes as inverse volume. The single-orbital determinant in this comparison differs from the spinor scalar diquark in the Dirac theory.

## Reproducing the pair test

From the repository root, recompute the full summary from the measured contractions and archived weights. The environment used Python 3, NumPy, SciPy and threadpoolctl. The direct-source checks use the original complex propagator. The production calculation uses a unitarily equivalent real basis.

~~~sh
cd models/su2_nf2_4d_wilson
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 analyse_pairs.py
python3 check_orientation.py
~~~

For a quick check with synthetic fields, run `python3 check_pairs.py`. Skip this command for a fresh replay since the library invocation below includes the same fields. Continue in the same directory. The long step regenerates 19,456 gauge configurations for the four-point functions and the first 256 configurations of each of the 12 chains separately for the orientation control. It needs the original C++17 heat bath and seeds. Use a fresh output directory so no old chunks can enter the result. The programs read the original [measurement archive](../../lattice/determinant-test/measurements.tar.gz) directly.

~~~sh
work=$(mktemp -d)
g++ -std=c++17 -O3 -fPIC -shared ../../lattice/determinant-test/heatbath.cpp -o "$work/heatbath.so"
python3 check_pairs.py --library "$work/heatbath.so"
python3 pairs.py --library "$work/heatbath.so" --out "$work/pairs" --chunk 128 --workers 8
python3 orientation.py --library "$work/heatbath.so" --out "$work/signed" --workers 3
python3 analyse_pairs.py --pack "$work/pairs" --signed "$work/signed" \
    --data "$work/pair-data.npz" --output "$work/pair-results.json"
~~~

The saved array for each chain is ordered by original record, time lag from one through half the temporal period, then the nine entries in the embedded label list. The array with suffix `_signed` contains ordered and reflected five-point measurements. The `_maxdiff` array records the largest discrepancies against the archived plaquette, slice glue, proposal correction, log determinant and pion contraction. The same seeds need compatible random-number and floating-point implementations. A mismatch stops the replay before weights from a different configuration could be used.
