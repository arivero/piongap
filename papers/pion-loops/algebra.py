"""Exact Pauli-word tests of the doublet's point-split operator algebra.

No floating-point matrices. A word is (X mask, Z mask), up to a nonzero
scalar. The last qubit is flavour. Pauli phases cancel in the question
whether a Clifford product is in a complex span of Pauli words.
"""

from itertools import product
from math import prod
from fractions import Fraction


def anti(a, b):
    """1 if the words anticommute."""
    return ((a[0] & b[1]).bit_count() + (a[1] & b[0]).bit_count()) % 2


def transpose_sign(a):
    return -1 if (a[0] & a[1]).bit_count() % 2 else 1


def times(a, b):
    return a[0] ^ b[0], a[1] ^ b[1]


def clifford(d):
    bits = (d+1)//2
    word = []
    for i in range(bits):
        word.append((1 << i, (1 << i)-1))
        word.append((1 << i, (2 << i)-1))
    word.append((0, (1 << bits)-1))
    return word[:d-1], word[d-1], word[d], 1 << bits


def transposers(d, massive):
    alpha, k, beta, dim = clifford(d)
    tests = [(a, 1) for a in alpha+[k]] + ([(beta, -1)] if massive else [])
    return [j for j in product(range(dim), repeat=2)
            if all((-1)**anti(j, a) * transpose_sign(a) == sign
                   for a, sign in tests)]


def doublet_span(d, massive):
    alpha, k, beta, dim = clifford(d)
    terms = [times(k, t) for t in [(dim, 0), (0, dim), (dim, dim)]]
    if massive:
        terms.append(beta)
    known = set(terms)
    # Visit each unordered pair once, including all newly generated words.
    i = 0
    while i < len(terms):
        a = terms[i]
        for j in range(i):
            b = terms[j]
            ab = times(a, b)
            parity = anti(a, b)
            for x in [(0, 0)] + alpha:
                # a x b and b x a in reverse order.
                if parity ^ anti(ab, x):
                    out = times(ab, x)
                    if out not in known:
                        terms.append(out)
                        known.add(out)
        i += 1
    # Explicit rank witnesses are chosen within the flavour raising block.
    # An allowed commuting Pauli subgroup of size h on n spin states
    # supplies a projection of rank n/h.  Exhaust the allowed span of
    # the spin Clifford algebra using the transpose condition as a check.
    spin = {(0, 0)}
    for g in alpha + [k] + ([beta] if massive else []):
        spin |= {times(a, g) for a in spin}
    blocks = {a for a in spin if times(a, (dim, 0)) in known
              and times(a, (dim, dim)) in known}
    js = transposers(d, massive)
    if js:
        assert all(blocks == {a for a in spin
                              if transpose_sign(a)*(-1)**anti(j, a) == 1} for j in js)
    else:
        assert blocks == spin
    degree = 2 if any(transpose_sign(j) == -1 for j in js) else 1
    # Search for a commuting subgroup giving that rank.
    def extend(group, candidates):
        if len(group)*degree == dim:
            return group
        for i, a in enumerate(candidates):
            more = {times(b, a) for b in group}
            if more <= blocks:
                sub = extend(group | more, [b for b in candidates[i+1:]
                                           if b not in more and not anti(a, b)])
                if sub:
                    return sub
        return None
    witness = extend({(0, 0)}, sorted(blocks - {(0, 0)}))
    assert witness and dim // len(witness) == degree
    return len(known), len(blocks), degree


def norm(copies, rank, power):
    return prod(rank*copies-k for k in range(power))


def main():
    for d in range(2, 9):
        for massive in [False, True]:
            size, block, degree = doublet_span(d, massive)
            expected = 1 if d % 8 in (0, 1, 2) or (massive and d % 8 in (3, 4)) else 2
            assert degree == expected
            print(f"D={d}   m>0={int(massive)}  doublet={size:4d}"
                  f"  spin block={block:4d}  rank={degree}")
    for c, k, r in [(Fraction(5, 2), 1, 4), (Fraction(5, 2), 2, 6),
                    (Fraction(5, 4), 2, 4)]:
        print(f"c={c}, rank={k}, power={r}: norm factor {norm(c,k,r)}")


if __name__ == "__main__":
    main()
