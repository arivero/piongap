# A second recovery window for the intermediate lattice

1 January 2027, before the second window · [Original measurements](plan.md) · [First replay](replay-2027-01-01.md) · [Issue 17](https://github.com/arivero/piongap/issues/17)

The original 28 December sampler and the first January recovery pass retain their own stop times. The recorded production lengths remain the only admissible lengths. The reference replay has reproduced the archived summaries. The larger-volume group has checkpointed and stays paused.

The first-pass rate for the intermediate $(4,6)$ lattice slowed under load. If that pass checkpoints before full completion, use the remaining work window to resume **only its exact saved states and row offsets**, once the first supervisor exits. This decision uses elapsed time and completion counts. No fit or examination of the intermediate response has been made. There is no new sampling action, seed, start, endpoint, selection, fallback length or pooling.

Use the same driver binary with a 01:59 CET hard stop and the same one-minute shutdown reserve. Do not start a fit on incomplete production. If time precludes the full refit or verification, preserve the streams for later analysis. If the chains cannot finish, preserve the checkpoints. Do not extend the computation past this second window.
