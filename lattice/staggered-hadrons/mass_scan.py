"""Use the defect-number Lipschitz bound to refine a mass scan of the sector ordering."""

import argparse
import gc
import json
from pathlib import Path

from sector_crossing import fixed_matrix, levels


def scan(sites, length, stop, precision, checkpoint=None):
    a = length/sites
    hn = fixed_matrix(sites, 0, a)
    hb = fixed_matrix(sites, 1, a)
    cache, decided, unresolved = {}, [], []
    if checkpoint and checkpoint.exists():
        old = json.loads(checkpoint.read_text())
        if old["sites"] == sites and old["length"] == length:
            cache = {float(m): tuple(row) for m, row in old["masses"].items()}
    def value(m):
        if m not in cache:
            neutral, rn = levels(hn, m, 3)
            charged, rb = levels(hb, m, 2)
            cache[m] = float(charged[0]-neutral[1]), float(max(rn, rb))
            if checkpoint and len(cache) % 4 == 0:
                temporary = checkpoint.with_suffix(".tmp")
                temporary.write_text(json.dumps({"sites": sites, "length": length, "masses": cache}))
                temporary.replace(checkpoint)
        return cache[m][0]
    def visit(lo, hi):
        left, right = value(lo), value(hi)
        allowance = (3*sites-3)*(hi-lo)
        lower = (left+right-allowance)/2
        upper = (left+right+allowance)/2
        if lower > 1.e-7 or upper < -1.e-7:
            decided.append((lo, hi, lower, upper))
        elif hi-lo <= precision:
            unresolved.append((lo, hi, left, right))
        else:
            mid = (lo+hi)/2
            visit(lo, mid)
            visit(mid, hi)
    visit(0., stop)
    best = min(cache, key=lambda m: cache[m][0])
    return {"sites": sites, "cell_length": length, "mass_interval": [0., stop],
            "spacing_tolerance": precision, "evaluated_masses": len(cache),
            "minimum_sample": [best, cache[best][0]], "max_residual": max(r for _, r in cache.values()),
            "positive_intervals": sum(row[2] > 0 for row in decided),
            "negative_intervals": sum(row[3] < 0 for row in decided),
            "positive_margin_if_all_positive": (min(r[2] for r in decided)
                                                if not unresolved and all(r[2] > 0 for r in decided) else None),
            "unresolved": unresolved}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", required=True, choices=(4, 6, 8, 10))
    parser.add_argument("--length", type=float, default=8.)
    parser.add_argument("--stop", type=float, default=2.)
    parser.add_argument("--precision", type=float, default=.0005)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path)
    args = parser.parse_args()
    rows = []
    for n in args.sites:
        rows.append(scan(n, args.length, args.stop, args.precision, args.checkpoint))
        args.output.write_text(json.dumps(rows, indent=2)+"\n")
        gc.collect()
