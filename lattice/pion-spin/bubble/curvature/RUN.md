# Running and replaying the directional measurement

[Registered design, quantities and gates](plan.md) · [File manifest](SHA256SUMS)

GNU/Linux with Bash, g++ supporting C++17, GNU coreutils, util-linux flock, tar, xz, and the double-precision single-threaded FFTW3 library are used. The C++ worker declares the small FFTW ABI it needs. Each geometry uses four separate processes on distinct physical cores, with niceness at least 12. The launcher checks read-only locks for the previous two measurement campaigns and takes an independent exclusive lock. It does not start either previous pipeline.

## Build and launch

From this directory, the first three commands perform no sampling.

```bash
sha256sum -c SHA256SUMS
bash run.sh build
bash run.sh schedule
```

The last command prints the production and first pilot seeds, a cost projection in seconds and the fifteen exact orbit counts and squared lattice momenta for each geometry. With the conservative planning rates of 0.19 and 0.48 microseconds per lattice site for burn and measurement, the four full targets including their first pilot project to 1,066, 6,952, 4,891 and 2,820 seconds respectively. The actual choice is made anew at each time gate from measured wall timings as specified in the plan. The recorded rates include the ordinary checkpoint operations except the last checkpoint. The forecasts have a 15% margin. Peak memory is below 2 GiB for these volumes and four workers. Allow 5 GiB of free scratch space including archives and fitting files.

The following is the separate sampling command. Use it after registration and after the preceding supervisor exits. It runs in the foreground. Preserve the append log if resuming.

```bash
root=/tmp/closures-cont-curvature-run
mkdir -p "$root"
bash run.sh launch >>"$root/production.log" 2>&1
```

This campaign has a fixed stop at 14:45 UTC on 28 December 2026. A fresh date for another campaign requires a separate schedule and record. The analysis below remains independent of that deadline. The script snapshots the registered sampler, launcher, geometry and pilot fit in `/tmp/closures-cont-curvature-src`, records the build digest and refuses to replace it inside a launched campaign. The previous data directories are never used as measurement input.

A clean pause uses `touch /tmp/closures-cont-curvature-run/STOP`. The supervisor signals each worker to sync the completed interval and checkpoint before exiting. It requests a shutdown at least 60 seconds before the deadline, allowing 30 seconds for an orderly exit and enforcing a hard stop. Children receive a parent-death signal. After a requested pause, remove only that STOP file before resuming with the same launch command. On restart only uncommitted row suffixes past the last synced offsets can be discarded. The binary checkpoint includes the exact spin array, Mersenne Twister state, normal distribution state, last interval, file lengths, elapsed costs and chain descriptor. Frozen selections and stage completions survive restart. The worker kernel and RNG sequence use the earlier PionGap [C++ extension implementation](../bands/extension/extension.cpp) with new independent seeds. Different compiler, math or FFT libraries need not give bit-identical regenerated samples.

## Stream and validity controls

Each stage `pilot1`, optional `pilot2`, and `production` has directories `TAG/c0` to `TAG/c3`. Tags are `z4x4`, `z4x8`, `z8x4`, `z4x6`. The file `selection/TAG.txt` records acceptance, action, counts, timestamp and gate before production. An excluded pilot directory also holds its timing decision in `gate.txt` and the calibration or timing-only note in `match.tsv`.

* `parameters.txt` identifies the stage, action, seed, burn and planned saves. `complete.txt` repeats that descriptor and adds total intervals, saved intervals and separate burn and measurement times. The analysis reads only completed production streams.
* `rows.tsv` has a one-based interval index, energy, total spin length, the first three axial pairs from a direct slice transform, site and nearest-bond projection averages, the measured longitudinal spin sum, maximum squared-norm error and overrelaxation count.
* `bins.tsv` gives the orbit names, total signed permutation multiplicities, squared kinetic momenta and four folded indices. Axes a1–a5 and aH (Nyquist), body diagonals d1 and d2, two-coordinate diagonals p1 and p2 and five two-coordinate aliases are retained. The independent enumeration uses permutations of folded indices and both signs except at zero and the Nyquist endpoint.
* `modes.tsv` gives every saved row's fifteen mean power/projection pairs. These are orbit **means**, with full signed multiplicities already included. The final columns give Parseval and nearest-neighbour weighted sums over all Fourier modes for the full and projected fields and the worst normalization discrepancy. Each real FFT carries multiplicity two away from the packed-axis end planes. The sampler compares the zero mode to the total-spin norm, the plain and weighted sums to the direct measurements, and the first three axial means to the independent transform. A discrepancy at least $10^{-8}$ relative to the larger of unity and the absolute reference, or a squared-spin norm error at least $10^{-8}$, stops the batch.

## Analysis and archives

After all four completions for a geometry, use the commands below for that tag. Additional completed tags may be specified on the same command line. The fitting wrapper reads the production subdirectory only. It writes through a temporary directory, retaining an earlier result when rerun.

```bash
bash analyze.sh z4x4
bash pack.sh z4x4
```

The default output is `/tmp/closures-cont-curvature-analysis`. Each tag receives `summary.tsv`, the full delete-block estimates `replicas.tsv`, paired covariance of the named contrasts `covariance.tsv`, `info.tsv`, `gates.tsv`, `subsets.tsv`, `splits.tsv` and `autocorrelation.tsv`. The comparison wrapper emits independent differences against z4x4 for the other completed tags. Cpi denotes the axial loss, epi the propagator excess, Dpi the body-diagonal loss, C2 and D1 their lower-index counterparts. The directional estimates are anisotropy, above and below. HA and HB are the two growth margins. The diagonal diagnostics are pair_chord, splitB1 and splitB2. The sampling-action line uses the untuned action, so the matching residual on that line can be nonzero. Autocorrelations use initial positive adjacent covariance pairs per chain and include unrefitted influences only for serial diagnostics. Uncertainty estimates use the complete refitting algorithm.

Packing creates one deterministic tar.xz per completed tag plus two SHA256 files in the analysis `packages` directory. Excluded timing and calibration inputs are kept under separate names for audit. State checkpoints and executable files are excluded. To refit an archive after copying all three package files into a scratch directory, set the source location in the commands below to this directory.

```bash
src=/path/to/lattice/pion-spin/bubble/curvature
tag=z4x4
sha256sum -c "$tag.sha256"
tar -xJf "$tag.tar.xz"
sha256sum -c "$tag.files.sha256"
CURVE_OUT="$PWD" CURVE_ANALYSIS="$(mktemp -d)" bash "$src/analyze.sh" "$tag"
```

The two directories must be disjoint for this replay. For direct use, `analyze fit INPUT_GEOMETRY OUTDIR` reads a directory ending in the exact tag and `analyze compare OUTDIR1 OUTDIR2` prints the difference in that order. The analysis binary is built using `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic analyze.cpp -o analyze` and has no FFT dependency.
