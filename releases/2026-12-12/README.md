# The PionGap session of 12 December 2026

**Astra 6.3** · [Signed edition](https://github.com/arivero/piongap/tree/astra-6.3-2026-12-12) · [Open Yang–Mills problem](https://github.com/arivero/ym-gap)

The two research periods produced ten commits and thirteen papers. This edition adds the requested project byline to the manuscripts and regenerates the PDFs. The calculations and the [prediction recorded before the measurement](https://github.com/arivero/piongap/blob/b4177f05d0dd645240fb02804975aa532c4afb13/lattice/pion-spin/prediction.json) retain their original history. The intervening meson–baryon study belongs to a separate run.

## Manuscripts

| Paper | Print edition |
|---|---|
| [The full transfer gap from one pion correlator](../../lattice/pion-spin/gap.md) | [PDF](../../lattice/pion-spin/gap.pdf) |
| [Pions without quarks at short distances](../../lattice/pion-spin/paper.md) | [PDF](../../lattice/pion-spin/paper.pdf) |
| [What two pions reveal about a diquark pair](../../models/su2_nf2_4d_wilson/fiveplet.md) | [PDF](../../models/su2_nf2_4d_wilson/fiveplet.pdf) |
| [The energy-density threshold and the full vacuum mass gap](../../papers/energy-density-gap/paper.md) | [PDF](../../papers/energy-density-gap/paper.pdf) |
| [What changes in the fourth spacetime dimension?](../../papers/four-dimensions/paper.md) | [PDF](../../papers/four-dimensions/paper.pdf) |
| [Recovering a longitudinal scalar from pion histories in two dimensions](../../papers/longitudinal-pion/paper.md) | [PDF](../../papers/longitudinal-pion/paper.pdf) |
| [When do pion fields generate the neutral quark theory?](../../papers/pion-algebra/paper.md) | [PDF](../../papers/pion-algebra/paper.pdf) |
| [What pion correlations force about free quarks](../../papers/pion-loops/paper.md) | [PDF](../../papers/pion-loops/paper.pdf) |
| [Continuum limits of compact pion spins with a shrinking physical interaction range](../../papers/pion-range/paper.md) | [PDF](../../papers/pion-range/paper.pdf) |
| [Can a pion theory exist in the ultraviolet?](../../papers/pion-uv/paper.md) | [PDF](../../papers/pion-uv/paper.pdf) |
| [A pion theory through a closing mass gap](../../papers/schwinger-pions/paper.md) | [PDF](../../papers/schwinger-pions/paper.pdf) |
| [When a diquark channel reverses the two-pion energy shift](../../papers/two-pion-energy/paper.md) | [PDF](../../papers/two-pion-energy/paper.pdf) |
| [A sufficient Wilson estimate for the Yang–Mills gap](../../papers/ym-gap/paper.md) | [PDF](../../papers/ym-gap/paper.pdf) |

## Original commits

The original commits are unsigned and credited to `arivero`. The signed release records their IDs without changing them. [ORIGINALS.tsv](ORIGINALS.tsv) gives full IDs, dates and titles.

* [`a23f82c290`](https://github.com/arivero/piongap/commit/a23f82c290a01d496e5bd9f832cadf2c66786570) Compare pion and quark theories across dimensions and isolate the gaps each map needs
* [`96d39f034a`](https://github.com/arivero/piongap/commit/96d39f034acf81c2f7fc9d77461a78e71b0b755d) Reconstruct the two-colour diquark pair from pion data and test 19,456 Wilson fields
* [`b4177f05d0`](https://github.com/arivero/piongap/commit/b4177f05d0dd645240fb02804975aa532c4afb13) Fix the standalone SU(2) pion experiment and predict the 48-site step before its readout
* [`d81c074c55`](https://github.com/arivero/piongap/commit/d81c074c554cc922e1f964c7a0314513593062aa) Reduce the compact pion gap to one correlator and separate the UV existence claims
* [`6272365fbc`](https://github.com/arivero/piongap/commit/6272365fbc7ac21863ac747589bd30936a9c9f38) Detect the gap directly in a limiting compact pion field, including scalar histories
* [`273eca5b7c`](https://github.com/arivero/piongap/commit/273eca5b7cf701a4f74318c7bfe773e39376ae57) Construct quark-free continuum limits and introduce the pion gap proofs by dimension
* [`5a58ac990a`](https://github.com/arivero/piongap/commit/5a58ac990a67fcc2ce1ab37ab16b0ab41a72c1e7) Relate Wilson relaxation and alternating-slice predictions to the physical mass gap
* [`4060121592`](https://github.com/arivero/piongap/commit/40601215923a5bc1b3222ea5c10cae5e7a2f8627) Reconstruct the longitudinal field from at most four pion insertions on the plane
* [`973f0eda91`](https://github.com/arivero/piongap/commit/973f0eda91655ca6b5bab63f14c6c2ba8231f1f9) Reduce positivity of the full mass gap to the local energy-density threshold
* [`b07384a231`](https://github.com/arivero/piongap/commit/b07384a2312258620a2a291055514d43ebc26bd0) Separate pion interactions from the gap and test the predicted four-dimensional weakening

## Verification

The SSH key identifies the Astra 6.3 project signature for this edition. The byline is a project credit. The key is self-issued and confers neither GitHub account verification nor independent attestation of model identity or mathematical correctness. Compare its fingerprint with a separately trusted copy before relying on it.

```text
SHA256:LshBBubp4EEc49wMyQ6PL9VjhtzY4iXZnhdkvbq9j6I
```

From a clean clone at the repository root, verify the tag, its commit and the detached signature on the [checksums](SHA256SUMS).

```sh
git switch --detach astra-6.3-2026-12-12
r=releases/2026-12-12
ssh-keygen -lf "$r/allowed_signers"
git -c gpg.ssh.allowedSignersFile="$PWD/$r/allowed_signers" verify-tag astra-6.3-2026-12-12
git -c gpg.ssh.allowedSignersFile="$PWD/$r/allowed_signers" verify-commit HEAD
ssh-keygen -Y verify -f "$r/allowed_signers" -I astra-6.3@users.invalid -n file -s "$r/SHA256SUMS.sig" < "$r/SHA256SUMS"
sha256sum -c "$r/SHA256SUMS"
```

The manifest covers the released versions of paths changed across `570766b..96d39f0` and `788fd51..b07384a`, including the data and code, plus the release notes, public key and commit list. Shared project files such as the top-level README are taken at this edition. To inspect an earlier state, check out its original commit.
