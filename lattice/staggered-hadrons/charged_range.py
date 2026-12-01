"""Compare local and split determinant baryon sources in the refined 7.4-energy band."""

import argparse
import json
from pathlib import Path

from gauss_chain import build_sector, free_floor
from large_probes import low_modes
from refinement import diagnose


def run(sites, length):
    a = length/sites
    neutral = build_sector(sites, sites//2)
    hn = neutral.hamiltonian(2., a/2, 1/(2*a))
    e, v = low_modes(hn, 2)
    vacuum, ground = v[:, 0].copy(), float(e[0])
    del hn, v
    charged = build_sector(sites, sites//2+1)
    hc = charged.hamiltonian(2., a/2, 1/(2*a))
    e, v = low_modes(hc, min(2*sites, len(charged.codes)))
    if e[-1] <= ground+7.4:
        raise ArithmeticError("an additional charged level is needed")
    return {"sites": sites, "cell_length": length, "charge": 1,
            "abs_B_at_least_two_floor": float(free_floor(sites, 2, 2., 1/(2*a))-ground),
            "local": diagnose(charged, v, e, vacuum, neutral, ground, 7.4, False),
            "local_and_split": diagnose(charged, v, e, vacuum, neutral, ground, 7.4, True)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", default=[4, 6, 8, 10])
    parser.add_argument("--lengths", type=float, nargs="+", default=[8., 12.])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = []
    for n in args.sites:
        for length in args.lengths:
            result.append(run(n, length))
            args.output.write_text(json.dumps(result, indent=2)+"\n")
