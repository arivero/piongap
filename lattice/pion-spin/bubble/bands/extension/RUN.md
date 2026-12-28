# Running the registered extension

[Published plan](https://github.com/arivero/piongap/blob/7201810089f2d9f88c1c73a730f960deef7d9ff0/lattice/pion-spin/bubble/bands/extension/plan.md) · [Simulation and supervisor](extension.cpp) · [Pilot fit](pilot.hpp) · [Launcher](run.sh)

## Commands for the 28 December 2026 run

The original four batches must have exited successfully. The extension requires their four success lines in `/tmp/closures-cont-band-run/production.log`, the last batch's four progress logs and an inactive baseline lock. It opens that lock read-only and holds a shared lock while running. Leave all original output and the original supervisor untouched.

From this directory the following two commands build the extension or inspect the time budget. Neither runs any chain or draws pilot data.

~~~sh
bash run.sh build
bash run.sh schedule
~~~

After the **original** foreground sampler exits successfully, launch the following once in a persistent foreground session. This command handles the pilots, decisions and production in order.

~~~sh
mkdir -p /tmp/closures-cont-band-extension-run
bash run.sh launch >> /tmp/closures-cont-band-extension-run/production.log 2>&1
~~~

Keep the shell redirection in append mode across restarts. The executable runs up to four serial workers of one geometry and stage at a time on distinct physical cores at niceness at least 12. It uses GNU/Linux, GNU C++17 and the single-threaded double-precision FFTW3 library. The source and binary snapshot lives in `/tmp/closures-cont-band-extension-src/`, the output in `/tmp/closures-cont-band-extension-run/` and the separate planned analysis tree in `/tmp/closures-cont-band-extension-analysis/`. The launcher verifies checksums before each use. After a launch opens the output tree it refuses to replace the build.

## Timing, calibration and selection

The production sequence is z4x10, z4x12, then z6x6. Each pilot consists of four 512-burn plus 512-saved chains and is excluded from all production fits. Pilot 1 adds 80,000,000 to the production seeds. Only on a failed first calibration and sufficient time, pilot 2 adds 81,000,000 and starts at the registered recentering. Seed offsets never carry over to production. The full-sample fit and every diagnostic fit start at zero displacement from the actual pilot parameters. Convergence is tested at the initial point and after at most 16 damped Newton updates. Only the matching statistics enter the fit. Four separate single-chain fits and 16 delete-128 fits are reported. The whole-pilot acceptance check uses positive fitted parameters, residual below $10^{-9}$, Kish fraction at least 0.60 and maximum weight below 0.02. Failed uncertainty fits are reported. They never select a chain or change the full fit. Pilot 2 uses only its own observations.

The supervisor writes and syncs each stage's gate and full fit and prints the fitted parameters **before starting production**. No human confirmation is needed between stages. The outputs under the extension run directory are

* `pilot1/TAG/gate.txt`, `pilot1/TAG/match.tsv` and corresponding `pilot2` paths if needed. The match file includes all diagnostics, retry halvings and the accept/retry/unresolved decision. Lines starting with # are metadata.
* `selection/TAG.txt` records tag, decision, final pilot number, selected beta and field, burn, fixed production length and Unix time. Only an `accepted` decision starts production. An unresolved row has no selected action and the numeric defaults are placeholders. Review all three selection files even when the supervisor exits successfully.
* `production/TAG/c0/` through `c3/` hold the raw outputs and restart files. The parameter file records the exact 17-digit pair reread from the selection file. The 256-, 128- and 512-interval uncertainty analyses belong to the subsequent production fit, including a new retuning of both parameters on each omission.

Each time gate uses the slowest chain's seconds per interval separately in burn and save, scaled by site count. The first estimate comes from the just-completed baseline z4x6 progress logs. Unknown larger sizes use the slower of 0.32 microseconds per site and 1.25 times the latest observed rate in each phase. For the smaller optional control the floor is 0.32 and the other candidate is the latest observed rate. Trials at a measured size use that pilot's own rates. Each remaining forecast is then multiplied by 1.25 as a separate contingency. The displayed `schedule` command only shows the planning floor. Actual gates are evaluated again on the clock.

Before the first pilot at least the two higher-priority rows including both burns and pilots and minimum lengths must fit. When choosing z4x10 length, reserve z4x12 at 4096 if possible, otherwise at 3072 then 2048. For each such reserve fit the largest feasible current target in 4096, 3072, 2048 order. Protect z4x12 even on a retry. If both minimum targets cannot fit after calibration but z4x12 alone can, skip z4x10. If z4x12 alone is impossible at that point, size z4x10 independently. The final choice for z4x12 follows its own actual calibration and available time. Start the optional control only after both earlier rows are complete or marked unresolved. No provisional target changes after a production decision. These gates use timing and overlap only, never the observed shell response.

## Data layout and restart

The [base TSV format](../RUN.md#files-per-chain) is preserved. `orbit.tsv` is a further 17-digit stream indexed by the same one-based multiples of four as `bands.tsv`. Each row is i, $U,P$ for low, tie, high in that order. `orbit-counts.tsv` records their counts on the exact complementary-momentum shell. The transform loop uses the sorted folded labels in the registration, checks the Laplacian eigenvalue and cross-checks the counts by a separate enumeration of the sorted classes and their sign/permutation multiplicities. Empty bands in `bins.tsv` are retained. The other raw files are `rows.tsv`, `bands.tsv`, `parameters.txt`, `progress.log` and `complete.txt`. A full package must include the orbit files. The baseline packer omits those two files, so do not use it as the sole archive of this experiment.

For a graceful pause from another session use

~~~sh
touch /tmp/closures-cont-band-extension-run/STOP
~~~

Wait for the foreground runner to exit. To resume, remove just this STOP file and repeat the same launch command. TERM, HUP and INT also request a pause. The supervisor reaps children before exiting, with a 30-second grace period and a parent-death notification to each worker. Exit code 0 means the decisions were processed, 1 means failure and 2 means a stop request or insufficient initial reservation. There is a fixed deadline of 14:45 UTC (15:45 CET) on 28 December 2026. Graceful checkpointing starts a minute beforehand. No subsequent stage can start after this gate.

Outputs are flushed every 128 intervals and at graceful pauses. Each checkpoint atomically records all three byte offsets, the completed count, elapsed phase times, generator, cached normal state and spins. A hard interruption can leave an uncommitted text suffix. The next launch restores the last checkpoint, rolls back only this suffix and regenerates the same intervals with the same build. Completed stages and their choices are retained. Do not mix restart files, erase decisions, or run the extension in the baseline output directory.

## Reproduction on another date

The archived supervisor carries the absolute deadline of the original campaign. For a replication on a later date, use a separate result directory and set a new stop time in the replication copy before building. The registered gate used the original timing measurements, so fresh pilot decisions on a different host can differ. The exact action and length of each accepted run are recorded with its data. Preserve those settings to compare the sampler directly.
