# Running the registered momentum-band experiment

Use [the frozen sampling plan](https://github.com/arivero/piongap/blob/5334432cb812d6b33cd6db42035cc8dd7428e534/lattice/pion-spin/bubble/bands/plan.md). The sampler and supervisor in [bands.cpp](bands.cpp) use C++17, GNU/Linux and the serial double-precision FFTW3 runtime. The [launcher](run.sh) compiles with g++, sets one library thread per chain and runs in the foreground. All output goes under `/tmp/closures-cont-band-run` unless `BAND_OUT` is set. Never include the `timing/` subtree in the physics estimates.

## Start and resume

From this directory launch the four production batches with

~~~sh
mkdir -p /tmp/closures-cont-band-run
bash run.sh production >> /tmp/closures-cont-band-run/production.log 2>&1
~~~

Each batch starts four serial workers at niceness at least 12 on distinct physical cores. The next geometry waits for all four workers of the previous geometry. The fixed order is `z4x4`, `z4x8`, `z6x4`, `z4x6`. The output lock prevents a second supervisor sharing that directory. The worker count, seeds and geometry list are fixed. The [extension](extension/RUN.md) uses its own launcher and registration.

Run in a persistent foreground session. A TERM, HUP or INT requests a checkpoint and pause. From another session one can also create the stop file.

~~~sh
touch /tmp/closures-cont-band-run/STOP
~~~

Wait for the foreground runner to exit. To resume, remove just the STOP file if it was created and use the same production command. Exit code 0 denotes all registered rows complete, 2 a pause and 1 a failure. The parent signals and waits for every worker and kills unresponsive workers after a 30-second grace period. Each child also requests a TERM if it loses the supervisor. Hard expiry for this campaign is 14:45 UTC on 28 December 2026 (Unix time 1798469100). Checkpointing begins a minute before expiry. An optional second argument after the mode gives an **earlier** Unix stop time. Reproduction after this campaign requires setting a new deadline in the source explicitly.

Each completed 128-interval batch and graceful pause flushes both text streams and atomically replaces the restart file. The latest restart records both byte offsets, the completed interval count including burn, the random-engine state, the normal variate cache and all spins. A resume restores these and truncates only an uncommitted suffix of the text streams. It skips completed chains. A missing checkpoint with existing observations or inconsistent restart parameters stops the run. Use the same compiler, platform, binary and layout on restart. This is native binary checkpoint data, not a portable interchange format. The output root is temporary storage.

## Files per chain

Files lie in `production/z4x8/c0/` and similarly for each geometry and chain number 0–3. The four-field axis convention has the original time ordering within each chain. Record indices start at one after burn. TSVs carry headers and use 17 significant digits for double-precision statistics.

* `parameters.txt` records the geometry, sampling $\beta_0,h_0$, burn, production target, seed, chain number and mode. Chains 0 and 2 start from Haar spins, 1 and 3 from aligned spins.
* `rows.tsv` contains i, total bond sum, total spin length, the first three pairs of Fourier powers and squared projections averaged over four positive axial modes, the site-averaged squared projection on the total spin direction, the average nearest-neighbour product of those projections, the longitudinal spin sum, maximum absolute squared-norm error and number of overrelaxation sweeps. One independent heat bath sweep precedes those sweeps.
* `bands.tsv` gives the matching i every fourth production interval, then $U_B,P_B$ for each bin in `bins.tsv` order. `all_U,all_P` include zero for normalization checks. `grad_U,grad_P` use the exact weight $\widehat k^2/8$. The final `control` is the maximum absolute discrepancy divided by the larger of one and the absolute expected reading among the checks below.
* `bins.tsv` contains discrete mode counts and $S_B$, with no zero mode. Prefixes `ax_` and `off_` mean one or more than one nonzero momentum component respectively. Suffixes p0–p7 and l0–l7 follow the physical and lattice edges in the plan. `moving` overlaps the other partitions. For the primary P band combine the two p2 bins. For U combine both prefixes at l4 and l5.
* `restart.bin` is the latest exact checkpoint. `progress.log` records cumulative counts and local timing since the last start. The combined supervisor output also records UTC Unix times. A `restart.partial` is never read as a checkpoint.

The FFT uses original lattice order restored from the red/black spin layout, unnormalized real transforms and conjugate multiplicities. At every measured transform the controls verify the zero mode $s^2$, Parseval sums $V^2$ and $V^2 q_0$, gradient sums $V^2(1-E/(4V))$ and $V^2(q_0-q_e)$, the first three independently projected axial powers and both full partitions after restoring zero. Here $q_0,q_e$ are `proj0,proj1`. A control error at or above $10^{-8}$ or a squared-norm error at or above $10^{-8}$ aborts the chain. Retain the signed measured differences in the analysis.

## Timing only

The excluded calibration command is `bash run.sh timing`. It uses one independent Haar chain per geometry, the seed offset in the plan, no burn and 64 total intervals per geometry. It round-trips the restart at interval 32. Repeating the command on a complete timing tree validates its restart metadata and skips completed intervals.

| Geometry | 64 intervals, seconds | 16 FFT readouts, seconds | Microseconds per site interval |
|---|---:|---:|---:|
| z4x4 | 1.609 | 0.052 | 0.384 |
| z4x8 | 21.423 | 0.816 | 0.319 |
| z6x4 | 5.443 | 0.325 | 0.256 |
| z4x6 | 3.124 | 0.177 | 0.147 |

The largest normalized FFT discrepancy was $8.56\times10^{-14}$, and the largest spin squared-norm error was $4.45\times10^{-15}$ or smaller. Reloading all four completed timing chains left the observation files unchanged. At the observed single-worker speeds, each batch time extrapolated from its interval count totals 70.1 minutes for the four batches combined with four workers in parallel. Adding 25% gives about 88 minutes, before any additional contention. This is a timing estimate, not a production result. Four simultaneous workers share memory bandwidth and the timing run used only one. Allow more time if needed.
