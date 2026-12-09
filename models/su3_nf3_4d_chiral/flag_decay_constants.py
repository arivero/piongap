"""Minimax fit of five-flavour invariant-flag root lengths to a frozen benchmark.

The units below are 0.1 MeV. Isospin-related decay constants share an input.
All feasibility comparisons use exact integer weights and rational ratios.
"""
from fractions import Fraction
from itertools import combinations, permutations
from math import sqrt

FLAVOURS = "bcdsu"
DECAY = {
    "ud": 1302, "us": 1557, "ds": 1557, "uc": 2120, "dc": 2120,
    "sc": 2499, "ub": 1900, "db": 1900, "sb": 2303, "cb": 4300,
}
DISTANCE = {frozenset(pair): f*f for pair, f in DECAY.items()}


def required_stretch(order):
    """Minimum squared-distance stretch from directed difference constraints."""
    worst = Fraction(1)
    for length in range(2, len(order)+1):
        for vertices in combinations(range(len(order)), length):
            start, *others = vertices
            for tail in permutations(others):
                cycle = (start, *tail, start)
                forward = backward = 0
                for i, j in zip(cycle, cycle[1:]):
                    weight = DISTANCE[frozenset((order[i], order[j]))]
                    if i < j:
                        forward += weight
                    else:
                        backward += weight
                worst = max(worst, Fraction(backward, forward))
    return worst


if __name__ == "__main__":
    fits = [(required_stretch(order), "".join(order))
            for order in permutations(FLAVOURS) if order < order[::-1]]
    best = min(stretch for stretch, _ in fits)
    e = (sqrt(best)-1)/(sqrt(best)+1)
    print(f"{len(fits)} distinct orders; best stretch = {best}; minimax error = {e:.8%}")
    print("Optimal orders up to reversal:", ", ".join(order for t, order in fits if t == best))
