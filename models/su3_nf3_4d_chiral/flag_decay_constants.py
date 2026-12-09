"""Compare minimax and least-squares fits on a frozen five-flavour benchmark.

The units below are 0.1 MeV. Isospin-related decay constants share an input.
The default minimax calculation uses exact feasibility comparisons.
Pass --least-squares to also run the numerical fit (requires SciPy).
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, permutations
from math import isclose, sqrt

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


def print_least_squares(orders):
    """Fit the squared edge lengths by minimizing absolute residuals in f."""
    import numpy as np
    from scipy.optimize import least_squares

    measured = np.array(list(DECAY.values())) / 10
    fits = []
    for order in orders:
        positions = {flavour: i for i, flavour in enumerate(order)}
        spans = [sorted(positions[flavour] for flavour in pair) for pair in DECAY]
        design = np.array([[lo <= k < hi for k in range(len(order) - 1)]
                           for lo, hi in spans], dtype=float)

        def residual(edges):
            return np.sqrt(design @ edges) - measured

        def jacobian(edges):
            return design / (2 * np.sqrt(design @ edges)[:, None])

        fit = least_squares(residual, np.full(len(order) - 1, measured.min()**2),
                            jac=jacobian, bounds=(0, np.inf), ftol=1e-12)
        if not fit.success:
            raise RuntimeError(f"Least squares failed for {''.join(order)}: {fit.message}")
        fits.append((2 * fit.cost, "".join(order), measured + fit.fun))

    best = min(error for error, _, _ in fits)
    print(f"Least squares in f: {best:.4f} MeV² across {len(orders)} distinct orders")
    for error, order, fitted in fits:
        if isclose(error, best, rel_tol=1e-10):
            worst = np.argmax(abs(fitted / measured - 1))
            channel = list(DECAY)[worst]
            miss = abs(fitted[worst] / measured[worst] - 1)
            print(f"{order}: worst relative error = {miss:.5%} ({channel}: "
                  f"{fitted[worst]:.4f} MeV fitted, {measured[worst]:.4f} MeV input)")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--least-squares", action="store_true",
                        help="also fit unweighted squared errors in f (requires SciPy)")
    args = parser.parse_args()
    orders = [order for order in permutations(FLAVOURS) if order < order[::-1]]
    fits = [(required_stretch(order), "".join(order)) for order in orders]
    best = min(stretch for stretch, _ in fits)
    e = (sqrt(best)-1)/(sqrt(best)+1)
    print(f"{len(fits)} distinct orders; best stretch = {best}; minimax error = {e:.8%}")
    print("Optimal orders up to reversal:", ", ".join(order for t, order in fits if t == best))
    if args.least_squares:
        print_least_squares(orders)
