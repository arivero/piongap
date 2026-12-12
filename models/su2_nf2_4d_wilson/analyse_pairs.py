"""Assemble the four-point measurements and reproduce the blocked analysis."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pairs import HERE, LABELS, SOURCE, Solver, data_sources, load_saved


RAW = HERE / "pair-data.npz"
RECORD = HERE / "pair-results.json"
ARCHIVE = "25fba2c365d60fb64c82acdfd2ddac444911ed96bce4afcf1b7e86d1a7cf5687"
KEYS = ["A", "A_disconnected", "A_exchange", "T14", "singlet", "pion_pair",
        "diquark_pair", "mixed", "mixed_over_T14", "T14_over_Gaussian"]
TARGETS = ["quenched", "two_flavours", "two_flavours_minus_quenched"]


def pack(root, dest, limit, signed):
    packed = {"labels": LABELS}
    for name, count in data_sources().items():
        if limit:
            count = min(limit, count)
        diffs, arrays = [], []
        first = 0
        for file in sorted(root.glob(name + ".*-*.npz")):
            if ".partial." in file.name:
                continue
            begin, end = map(int, file.stem.rsplit(".", 1)[1].split("-"))
            assert first == begin, file
            with np.load(file) as a:
                raw = a["rows"]
                assert list(a["labels"]) == LABELS
                assert len(raw) == end-begin and np.isfinite(raw).all()
                arrays.append(raw)
                diffs.append(a["maxdiff"])
            first = end
            if end >= count:
                break
        assert first >= count, (name, first, count)
        packed[name] = np.concatenate(arrays)[:count]
        packed[name + "_maxdiff"] = np.max(diffs, axis=0)
        if signed is not None:
            with np.load(signed / (name + ".orientation.npz")) as src:
                data = src["rows"]
                assert data.shape == (256, 2) and np.isfinite(data).all()
                packed[name + "_signed"] = data
    np.savez_compressed(dest, **packed)


def observable(sums):
    # Last axes of sums are target, time lag and raw quantity. Weight first.
    v = sums[..., 1:] / sums[..., :1]
    internal, product, vert, cross, loop1, loop2, loop3, gv, gc = np.moveaxis(v, -1, 0)
    disconnected = product - internal**2
    exchange = loop3 - loop1 - loop2
    a = disconnected + exchange
    t14 = vert + cross - 2*loop3
    if np.min(t14) <= 0:
        raise ArithmeticError("Unresolved 14 channel")
    obs = np.stack((a, disconnected, exchange, t14, t14+5*a, t14+3*a,
                    t14+2*a, np.sqrt(6)*a, np.sqrt(6)*a/t14,
                    t14/(gv**2+gc**2)), axis=-1)
    return np.concatenate((obs, obs[..., 1:2, :, :] - obs[..., 0:1, :, :]), axis=-3)


def analyze(chains, block):
    chunks = []
    for chain in chains:
        n, targets, lags, terms = chain.shape
        assert n % block == 0
        chunks.append(chain.reshape(n//block, block, targets, lags, terms).sum(axis=1))
    batches = np.concatenate(chunks)
    sums = batches.sum(axis=0)
    estimates = observable(sums)
    replicates = observable(sums[None] - batches)
    error = replicates - replicates.mean(axis=0)
    scale = (len(batches)-1)/len(batches)
    stderr = np.sqrt(scale * (error**2).sum(axis=0))
    assert np.isfinite(estimates).all() and np.isfinite(stderr).all()
    # Full jackknife covariance on the two stated lags for the primary ratios.
    cov = error[:, 1, :2, -2:].reshape(len(batches), 4)
    leave_chain = observable(sums[None] - np.stack([s.sum(axis=0) for s in chunks]))
    result = dict(block=block, blocks=len(batches),
                  two_flavour_covariance=(scale * cov.T @ cov).tolist(),
                  leave_one_chain_mixed_over_T14=leave_chain[:, 1, :2, -2].tolist())
    for i, target in enumerate(TARGETS):
        result[target] = {key: np.stack((estimates[i, :, j], stderr[i, :, j]), axis=1).tolist()
                          for j, key in enumerate(KEYS)}
    return result


def analyse_signed(rows, logs):
    logw = np.concatenate(logs)
    weights = np.exp(logw - logw.max())
    values = np.concatenate(rows)
    direct, reflected = values.T
    inputs = np.column_stack((np.ones(len(values)), direct, reflected,
                              (direct-reflected)/2, (direct+reflected)/2))
    data = weights[:, None] * inputs
    sums = data.sum(axis=0)
    estimates = sums[1:] / sums[0]
    result = dict(samples=len(values), ess=weights.sum()**2/np.dot(weights, weights),
                  order=["direct", "reflected", "half_difference", "half_sum"],
                  two_flavours=estimates.tolist())
    for block in (16, 32, 64):
        assert all(len(r) % block == 0 for r in rows)
        deleted = sums[None] - data.reshape(-1, block, data.shape[1]).sum(axis=1)
        rep = deleted[:, 1:] / deleted[:, :1]
        result[f"se_block_{block}"] = (np.std(rep, axis=0)*np.sqrt(len(rep)-1)).tolist()
    return result


def free_ratios(period):
    """Same geometry and fermion mass, identity links instead of an ensemble."""
    solver = Solver(period)
    links = np.zeros((solver.volume, 4, 4))
    links[..., 0] = 1
    _, _, g, norms = solver.solve(links)
    raw = np.column_stack([np.ones(period//2), solver.pairs(g, norms)])
    result = observable(np.stack((raw, raw)))
    # Round this illustrative control away from machine-dependent BLAS noise.
    return {key: result[0, :, j].round(8).tolist()
            for j, key in [(-2, KEYS[-2]), (-1, KEYS[-1])]}


def summarize(source, limit):
    assert hashlib.sha256((SOURCE / "measurements.tar.gz").read_bytes()).hexdigest() == ARCHIVE
    report = dict(archive_sha256=ARCHIVE,
                  pair_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  comparison_order=["plaquette", "slice_glue", "proposal", "logweight", "pion"],
                  covariance_order=["mixed_over_T14(1)", "T14_over_Gaussian(1)",
                                    "mixed_over_T14(2)", "T14_over_Gaussian(2)"],
                  layout="Each observable lists [value, jackknife SE] for lags 1 through T/2.")
    with np.load(source) as a:
        assert list(a["labels"]) == LABELS
        for period in (6, 8):
            logs, rows, info, diff = [], [], [], []
            signed, signed_logs = [], []
            for name, count in data_sources().items():
                if not name.startswith(f"L3T{period}-"):
                    continue
                count = min(limit, count) if limit else count
                data = load_saved(name)
                raw = a[name]
                assert raw.shape == (count, period//2, len(LABELS))
                logw = data["logweight"][:count]
                tilt = data["logproposal"][:count]
                logs.append(np.column_stack([-tilt, logw-tilt]))
                rows.append(np.concatenate([np.ones_like(raw[..., :1]), raw], axis=-1))
                info.append(dict(name=name, rows=len(raw)))
                diff.append(a[name + "_maxdiff"])
                if name + "_signed" in a:
                    signed.append(a[name + "_signed"])
                    signed_logs.append((logw-tilt)[:len(signed[-1])])
            all_logs = np.concatenate(logs)
            shifts = all_logs.max(axis=0)
            weights = np.exp(all_logs-shifts)
            ess = weights.sum(axis=0)**2 / (weights**2).sum(axis=0)
            chunks = [np.exp(log-shifts)[:, :, None, None] * row[:, None, :, :]
                      for row, log in zip(rows, logs)]
            group = dict(period=period, samples=len(weights), chains=info,
                         max_errors=np.max(diff, axis=0).tolist(),
                         ess=ess.tolist(), max_shares=(weights.max(axis=0)/weights.sum(axis=0)).tolist(),
                         free_quarks=free_ratios(period))
            for block in (16, 32, 64):
                group[f"block_{block}"] = analyze(chunks, block)
            if signed:
                assert len(signed) == len(info)
                group["orientation"] = analyse_signed(signed, signed_logs)
                print("Signed control", group["orientation"])
            report[f"T{period}"] = group
            print(f"T={period}   samples={len(weights)}   ESS={ess}")
            for key, values in group["block_32"]["two_flavours"].items():
                print(key, " ".join(f"{val:.9g} ({err:.3g})" for val, err in values))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pack", type=Path, help="directory of numbered replay outputs")
    parser.add_argument("--signed", type=Path, help="orientation outputs to include when packing")
    parser.add_argument("--data", type=Path, default=RAW)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--limit", type=int, help="pilot prefix per chain, multiple of 64")
    args = parser.parse_args()
    if args.limit and (args.data.resolve() == RAW or
                       (args.output and args.output.resolve() == RECORD)):
        parser.error("Use separate data and results paths for a pilot.")
    if args.pack and args.data.resolve() == RAW and not args.signed:
        parser.error("Provide the signed controls for the published coverage.")
    if args.pack:
        pack(args.pack, args.data, args.limit, args.signed)
    results = summarize(args.data, args.limit)
    if args.output:
        args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    elif args.data.resolve() == RAW:
        assert results == json.loads(RECORD.read_text()), "Published summary differs"
        print("Entire published summary reproduced.")
