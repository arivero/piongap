"""Exact checks for two-currents.md. Integers and fractions only; runs in a few seconds.

An operator is a dictionary {(daggered modes, undaggered modes): coefficient}, normal ordered with the
daggered modes on the left and both groups sorted. One spatial site carries every mode.
"""
from collections import defaultdict
from fractions import Fraction as Fr
from itertools import combinations, combinations_with_replacement, product

import sympy as sp

EPS2 = {(0, 1): 1, (1, 0): -1}
EPS3 = {(i, j, k): (i - j) * (j - k) * (k - i) // 2 for i, j, k in product(range(3), repeat=3) if len({i, j, k}) == 3}
MODES = {}


def mode(*label):
    return MODES.setdefault(label, len(MODES))


def ordered(seq):
    """Sign and sorted tuple of anticommuting modes; sign 0 when one repeats."""
    seq, sign = list(seq), 1
    for i in range(len(seq)):
        for j in range(len(seq) - 1 - i):
            if seq[j] > seq[j + 1]:
                seq[j], seq[j + 1], sign = seq[j + 1], seq[j], -sign
    return (0, ()) if len(set(seq)) < len(seq) else (sign, tuple(seq))


def operator(terms):
    """Sum of coefficient * product of (mode, daggered) factors acting on different modes."""
    out = defaultdict(Fr)
    for coef, word in terms:
        sign = 1
        for i, (_, dag) in enumerate(word):
            if dag:
                sign *= (-1) ** sum(not d for _, d in word[:i])
        s1, dags = ordered(m for m, d in word if d)
        s2, anns = ordered(m for m, d in word if not d)
        out[dags, anns] += Fr(coef) * sign * s1 * s2
    return {k: v for k, v in out.items() if v}


def adjoint(a):
    flip = lambda n: (-1) ** (n * (n - 1) // 2)
    return {(u, d): c * flip(len(d)) * flip(len(u)) for (d, u), c in a.items()}


def total(*ops):
    out = defaultdict(Fr)
    for a in ops:
        for k, v in a.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def times(a, b):
    """Wick expansion of the product of two normal-ordered operators."""
    out = defaultdict(Fr)
    for (d1, u1), x in a.items():
        for (d2, u2), y in b.items():
            shared = [m for m in u1 if m in d2]
            for n in range(len(shared) + 1):
                for chosen in combinations(shared, n):
                    u, d, sign = list(u1), list(d2), 1
                    for m in chosen:
                        i, j = u.index(m), d.index(m)
                        sign *= (-1) ** (len(u) - 1 - i + j)
                        u.pop(i), d.pop(j)
                    sign *= (-1) ** (len(u) * len(d))
                    s1, dags = ordered(d1 + tuple(d))
                    s2, anns = ordered(tuple(u) + u2)
                    out[dags, anns] += x * y * sign * s1 * s2
    return {k: v for k, v in out.items() if v}


def bracket(a, b):
    return total(times(a, b), times(b, a))


# ---------------------------------------------------------------- 1. neutral products and their weights
def section_1():
    charge = {"T": 2, "F": -1, "T+": -2, "F+": 1}                       # centre of SU(5)
    singlets = [w for w in combinations_with_replacement(charge, 3) if sum(charge[x] for x in w) % 5 == 0]
    assert sorted(singlets) == sorted([("T", "F", "F"), ("T", "T", "F+"), ("F", "T+", "T+"), ("T+", "F+", "F+")])
    pairs = list(combinations(range(5), 2))
    weights = [sum(sum(x < 3 for x in p) == n for p in pairs) for n in (2, 1, 0)]
    assert weights == [3, 6, 1]                                        # uc dc dc, Q dc l, ec l l
    print("neutral products:", singlets, "\nweights of J:", weights)


# ---------------------------------------------------------------- 2. spin weights by explicit contraction
def tten(a, b, s):
    return (0, None) if a == b else ((1, mode("T", a, b, s)) if a < b else (-1, mode("T", b, a, s)))


def current(kind, alpha, generations):
    """T^{ab} F_a F_b with the two 5bar in spin one (N) or spin zero (S)."""
    g, h = generations
    out = []
    for a, b in product(range(5), repeat=2):
        if a == b:
            continue
        for (x, y), sg in EPS2.items():
            if kind == "S":
                c, t = tten(a, b, alpha)
                out.append((c * sg, [(t, 0), (mode("F", g, a, x), 0), (mode("F", h, b, y), 0)]))
            else:
                c, t = tten(a, b, x)
                for p, q in ((alpha, y), (y, alpha)):
                    out.append((Fr(c * sg, 2), [(t, 0), (mode("F", g, a, p), 0), (mode("F", h, b, q), 0)]))
    return operator([w for w in out if len({m for m, _ in w[1]}) == 3])


SPIN = {0: [[(1, 0, 1), (-1, 1, 0)]], 1: [[(1, 0, 0)], [(1, 0, 1), (1, 1, 0)], [(1, 1, 1)]]}


def strength(j, pair, spin):
    """Squared amplitude for removing a normalized pair, summed over polarizations and charge components."""
    amount = Fr(0)
    for pol in SPIN[spin]:
        state = operator([(c, [(m, 1) for m in word]) for c, word in pair(pol) if len(set(word)) == 2])
        norm = sum(v * v for v in state.values())
        if not norm:
            return None
        for alpha in (0, 1):
            left = times(j[alpha], state)
            amount += sum(v * v for (d, u), v in left.items() if not d and len(u) == 1) / norm
    return amount


def section_2():
    def uc(i, s):
        j, k = [x for x in range(3) if x != i]
        c, t = tten(j, k, s)
        return c * EPS3[j, k, i], t
    down = lambda g: (lambda i, s: (1, mode("F", g, i, s)))
    up = lambda i, s: tten(i, 3, s)

    def diquark(x, y):
        return lambda pol: [(c * e * x(i, a)[0] * y(j, b)[0], (x(i, a)[1], y(j, b)[1]))
                            for (i, j, k), e in EPS3.items() if k == 2 for c, a, b in pol]

    def meson(x, y):
        return lambda pol: [(c * x(i, a)[0] * y(i, b)[0], (x(i, a)[1], y(i, b)[1])) for i in range(3) for c, a, b in pol]

    table = {}
    for name, kind, gens in (("N, one family", "N", (1, 1)), ("N, two families", "N", (1, 2)), ("S, two families", "S", (1, 2))):
        j = {al: current(kind, al, gens) for al in (0, 1)}
        rows = {"[ud]": diquark(uc, down(gens[0])), "[dd'] or [dd]": diquark(down(gens[0]), down(gens[1])), "meson": meson(up, down(gens[0]))}
        table[name] = [strength(j, rows[r], s) or 0 for r in rows for s in (0, 1)]
    scaled = {k: [x * f for x in v] for (k, v), f in zip(table.items(), (Fr(1, 3), Fr(4, 3), 1))}
    assert scaled["N, one family"] == [6, 2, 0, 4, 9, 3]
    assert scaled["N, two families"] == [6, 2, 0, 8, 9, 3]
    assert scaled["S, two families"] == [2, 6, 8, 0, 3, 9]
    one = scaled["N, one family"]                                      # per initial state: vector entries are shared by three polarizations
    per_state = (Fr(1), Fr(one[1], 3) / one[0], Fr(one[3], 3) / one[0])
    # multiplet of two supersymmetries, particles/n2-transitions.md: [ud]_0 and [dd]_1 for the neutral generator; isospin gives [ud]_1 = [dd]_1 / 2
    bases = {"(0,1) or (1,0), grade 2": (Fr(1), Fr(2, 3)), "(1/2,1/2), grade 1": (Fr(3, 2), Fr(1, 3)), "(1/2,1/2), grade 3": (Fr(1, 2), Fr(1))}
    multiplet = {k: (Fr(1), dd / 2 / ud, dd / ud) for k, (ud, dd) in bases.items()}
    assert [k for k, v in multiplet.items() if v == per_state] == ["(1/2,1/2), grade 1"]
    assert [v[2] / per_state[2] for v in multiplet.values()] == [3, 1, 9]
    print("columns: [ud] spin 0, 1; [dd] spin 0, 1; meson P, V")
    for k, v in scaled.items():
        print("  ", k, [str(x) for x in v])
    print("per initial state [ud]_0 : [ud]_1 : [dd]_1 =", *(str(x) for x in per_state), "; equals the base (1/2,1/2) at grade 1")
    # the three relations: C = n N + s S for three different flavours u, d, s
    n, s, f0, f1 = sp.symbols("n s f0 f1", nonzero=True)
    amp0 = {"ud": f0 * (3 * n / 2 - s), "ds": 2 * f0 * s, "su": f0 * (-3 * n / 2 - s)}
    amp1 = {"ud": f1 * sp.sqrt(3) * (n / 2 + s), "ds": -f1 * sp.sqrt(3) * n, "su": f1 * sp.sqrt(3) * (n / 2 - s)}
    check_amplitudes(n, s, amp0, amp1, f0, f1)
    assert sp.simplify(sum(amp0.values())) == 0 and sp.simplify(sum(amp1.values())) == 0
    assert sp.simplify((amp0["ud"] - amp0["su"]) * (amp1["ud"] - amp1["su"]) + 3 * amp0["ds"] * amp1["ds"]) == 0
    print("three relations free of the overlaps f0, f1 hold")
    # hyperons: exchanging u and d exchanges their spins, since colour and statistics give two compensating signs
    spins = list(product((0, 1), repeat=3))
    s_type, n_type = defaultdict(Fr), defaultdict(Fr)
    for (x, y), sg in EPS2.items():
        s_type[0, x, y] += sg
        n_type[x, 0, y] += Fr(sg, 2)
        n_type[x, y, 0] += Fr(sg, 2)
    share = lambda f: Fr(sum((f[a, b, c] + f[b, a, c]) ** 2 for a, b, c in spins), 4 * sum(f[k] ** 2 for k in spins))
    assert share(s_type) == Fr(3, 4) and share(n_type) == Fr(1, 4)      # isospin-one part: Sigma^0
    print("Lambda : Sigma^0 = 1 : 3 for type S and 3 : 1 for type N")


def check_amplitudes(n, s, amp0, amp1, f0, f1):
    """Compare the closed forms with the explicit spin tensor of C = n N + s S."""
    tensor = defaultdict(lambda: 0)
    for al in (0, 1):
        for (x, y), sg in EPS2.items():
            tensor[al, x, al, y] += sg * n / 2
            tensor[al, x, y, al] += sg * n / 2
            tensor[al, al, x, y] += sg * s
    views = {"ud": lambda x, y, t: tensor[0, x, y, t], "ds": lambda x, y, t: tensor[0, t, x, y], "su": lambda x, y, t: tensor[0, y, t, x]}
    for key, view in views.items():
        singlet = sum(sg * view(x, y, 0) for (x, y), sg in EPS2.items())
        assert sp.simplify(singlet - amp0[key] / f0) == 0
        assert sp.simplify(sp.sqrt(3) * view(0, 0, 1) - amp1[key] / f1) == 0


# ---------------------------------------------------------------- 3 and 4. the square of the charge
def uc(i, c, s):
    return mode("uc", i, c, s)


def dc(j, c, s):
    return mode("dc", j, c, s)


def quark(a, w, c, s):
    return mode("Q", a, w, c, s)


def lepton(k, w, s):
    return mode("l", k, w, s)


def spin_n(x, y, z, al):
    """x^b y_(al z_b): the last two fields in spin one."""
    return [t for (p, q), sg in EPS2.items() for t in ((sg, x(p), y(al), z(q)), (sg, x(p), y(q), z(al)))]


def spin_s(x, y, z, al):
    """x_al (y z): the last two fields in spin zero."""
    return [(sg, x(al), y(p), z(q)) for (p, q), sg in EPS2.items()]


def created(terms):
    return adjoint(operator([(c, [(a, 0), (b, 0), (e, 0)]) for c, a, b, e in terms if len({a, b, e}) == 3]))


def baryon_right(j, k, structure, al):                                 # (uc dc_j dc_k)^+
    return created([(e * c, a, b, d) for (p, q, r), e in EPS3.items() for c, a, b, d in
                    structure(lambda s: uc(0, p, s), lambda s: dc(j, q, s), lambda s: dc(k, r, s), al)])


RAISE = {0: (1, 1), 1: (0, -1)}


def baryon_left(a, b, m, al):                                          # (Q_a Q_b) dc_m^+
    s, sg = RAISE[al]
    return operator([(sg * e * f * g, [(quark(a, w, p, x), 0), (quark(b, v, q, y), 0), (dc(m, r, s), 1)])
                     for (p, q, r), e in EPS3.items() for (w, v), f in EPS2.items() for (x, y), g in EPS2.items()])


def row_j(a, j, k, structure, al):                                     # (Q_a dc_j l_k)^+
    return created([(e * c, x, y, z) for (w, v), e in EPS2.items() for p in range(3) for c, x, y, z in
                    structure(lambda s: quark(a, w, p, s), lambda s: dc(j, p, s), lambda s: lepton(k, v, s), al)])


def row_k(i, a, k, al):                                                # (uc_i Q_a) l_k^+
    s, sg = RAISE[al]
    return operator([(sg * g, [(uc(i, p, x), 0), (quark(a, w, p, y), 0), (lepton(k, w, s), 1)])
                     for p in range(3) for w in (0, 1) for (x, y), g in EPS2.items()])


def row_e(i, j, k, al):                                                # (uc_i ec_k) dc_j^+
    s, sg = RAISE[al]
    return operator([(sg * g, [(uc(i, p, x), 0), (mode("ec", k, y), 0), (dc(j, p, s), 1)])
                     for p in range(3) for (x, y), g in EPS2.items()])


def row_nu(a, b, al):                                                  # Q_a^+ (Q_b nuc), weak and colour singlet
    s, sg = RAISE[al]
    return operator([(sg * g, [(quark(b, w, p, x), 0), (mode("nuc", y), 0), (quark(a, w, p, s), 1)])
                     for p in range(3) for w in (0, 1) for (x, y), g in EPS2.items()])


def square(b, m):
    return [total(bracket(b[p], m[q]), bracket(b[q], m[p])) for p, q in ((0, 0), (0, 1), (1, 1))]


def mixed(b, m):
    return [bracket(b[p], adjoint(m[q])) for p, q in product((0, 1), repeat=2)]


def section_3():
    """SU(5) normalization: the (uc dc)^+(Q l) term has the coefficient of the diagonal terms."""
    fields = []
    for (i, j, k), e in EPS3.items():
        fields.append((i, j, lambda s, k=k, e=e: (e, uc(0, k, s))))
    for i, w in product(range(3), range(2)):
        fields.append((i, 3 + w, lambda s, i=i, w=w: (1, quark(0, w, i, s))))
        fields.append((3 + w, i, lambda s, i=i, w=w: (-1, quark(0, w, i, s))))
    fields += [(3, 4, lambda s: (1, mode("ec", s))), (4, 3, lambda s: (-1, mode("ec", s)))]
    five = lambda a: (lambda s: dc(0, a, s)) if a < 3 else (lambda s: lepton(0, a - 3, s))
    j = []
    for al in (0, 1):
        terms = []
        for a, b, t in fields:
            for (x, y), sg in EPS2.items():
                c, m = t(x)
                terms += [(Fr(c * sg, 2), [(m, 0), (five(a)(al), 0), (five(b)(y), 0)]), (Fr(c * sg, 2), [(m, 0), (five(a)(y), 0), (five(b)(al), 0)])]
        j.append(operator([t for t in terms if len({m for m, _ in t[1]}) == 3]))
    assert not any(any(o.values()) for o in square(j, j))
    trace = total(bracket(j[0], adjoint(j[0])), bracket(j[1], adjoint(j[1])))
    names = {v: k for k, v in MODES.items()}
    size = defaultdict(set)
    for (d, u), c in trace.items():
        if len(d) == len(u) == 2:
            kinds = tuple(sorted(" ".join(sorted(names[m][0] for m in side)) for side in (d, u)))
            size[kinds].add(abs(c))
    diagonal, crossed = size["dc uc", "dc uc"], size["Q l", "dc uc"]
    assert crossed and max(crossed) == max(size["Q l", "Q l"]) and max(crossed) <= max(diagonal)
    print("SU(5) current: Q^2 = 0; largest coefficients of (uc dc)+(uc dc), (Q l)+(Q l), (uc dc)+(Q l):",
          *(str(max(x)) for x in (diagonal, size["Q l", "Q l"], crossed)))


def both(f):
    return [f(al) for al in (0, 1)]


def compatible(b, m):
    """The two brackets of (8), for all spin components."""
    return not any(square(b, m)) and not any(mixed(b, m))


def baryon_rows():
    """Baryon rows with their chiral quark fields: Q_a, right-handed u_i, right-handed d_j."""
    out = {"udd, right": (both(lambda al: baryon_right(0, 0, spin_n, al)), {("u", 0), ("d", 0)}),
           "uds, right": (both(lambda al: baryon_right(0, 1, spin_s, al)), {("u", 0), ("d", 0), ("d", 1)}),
           "uds, right, type N": (both(lambda al: baryon_right(0, 1, spin_n, al)), {("u", 0), ("d", 0), ("d", 1)})}
    for name, (a, b, m) in {"udd, left": (0, 0, 0), "uds, left": (0, 0, 1), "Q1 Q2 d, left": (0, 1, 0)}.items():
        out[name] = both(lambda al: baryon_left(a, b, m, al)), {("Q", a), ("Q", b), ("d", m)}
    return out


def lepton_rows(k):
    """Rows of lepton k with their chiral quark fields; the meson is ubar_i d_j in all of them."""
    out = {}
    for i, j in product((0, 1), (0, 1, 2)):
        for spin, st in (("N", spin_n), ("S", spin_s)):
            out["R", i, j, spin] = both(lambda al: row_j(i, j, k, st, al)), {("Q", i), ("d", j)}
        out["L", i, j] = both(lambda al: row_k(i, j, k, al)), {("u", i), ("Q", j)}
        out["E", i, j] = both(lambda al: row_e(i, j, k, al)), {("u", i), ("d", j)}
    return out


def section_4():
    baryons, first, second = baryon_rows(), lepton_rows(0), lepton_rows(1)
    # Proposition 1: the brackets vanish exactly when the rows have no chiral quark field in common
    pairs = [(b, m) for b in baryons.values() for m in first.values()]
    short = lambda rows: {k: v for k, v in rows.items() if k[-1] != "S" and v[1].isdisjoint({("Q", 2), ("d", 2)})}
    pairs += [(x, y) for x in short(first).values() for y in short(second).values()]
    assert all(compatible(b[0], m[0]) == b[1].isdisjoint(m[1]) for b, m in pairs)
    print("   rule of the common chiral field:", len(pairs), "pairs of rows, no exception")
    # the table of charged mesons
    table = {name: {(i, j): "".join(k for k in "RLE" if fields.isdisjoint(first[(k, i, j, "N") if k == "R" else (k, i, j)][1]))
                    for i, j in product((0, 1), (0, 1, 2))} for name, (_, fields) in baryons.items()}
    expected = {"udd, right": "- R R L RLE RLE", "uds, right": "- - R L L RLE", "udd, left": "- LE LE - RLE RLE", "uds, left": "E L LE RE L RLE"}
    for name, line in expected.items():
        assert [x or "-" for x in table[name].values()] == line.split()
        print("  ", name, dict(zip(("ubar d", "ubar s", "ubar b", "cbar d", "cbar s", "cbar b"), line.split())))
    # no cancellation between flavour mixtures: the forbidden brackets are linearly independent
    def rank(vectors):
        keys = sorted({(n, k) for v in vectors for n, o in enumerate(v) for k in o})
        return sp.Matrix([[v[n].get(k, 0) for n, k in keys] for v in vectors]).rank()
    clash = [square(both(lambda al: row_k(1, 0, k, al)), both(lambda al: row_j(0, 2, h, st, al))) for k in (0, 1) for h in (0, 1) for st in (spin_n, spin_s)]
    uds = both(lambda al: baryon_right(0, 1, spin_s, al))
    shared = [mixed(uds, both(lambda al: row_j(a, j, k, st, al))) for a in (0, 1) for j in (0, 1) for k in (0, 1) for st in (spin_n, spin_s)]
    shared += [mixed(uds, both(lambda al: row_e(i, j, k, al))) for i in (0, 1) for j in (0, 1) for k in (0, 1)]
    assert rank(clash) == len(clash) == 8 and rank(shared) == len(shared) == 24
    print("   independent forbidden brackets:", len(clash), "of type R-L and", len(shared), "with a shared down-type field")
    # Proposition 2, by the rule: doublet rows (Q_a, d_j) and (u_i, Q_a), the third label is the top or the bottom
    rows = [("R", a, j, {("Q", a), ("d", j)}) for a, j in product(range(3), repeat=2)] + [("L", a, i, {("Q", a), ("u", i)}) for a, i in product(range(3), repeat=2)]
    complete = lambda r: r[1] < 2 and r[0::2][:2] != ("L", 2)
    charged = lambda r: ("uct"[r[1]] + "dsb"[r[2]] if r[0] == "R" else "uct"[r[2]] + "dsb"[r[1]]) + r[0]
    one, three, light = {}, {}, {}
    for name in expected:
        good = [r for r in rows if r[3].isdisjoint(baryons[name][1])]
        whole = [r for r in good if complete(r)]
        one[name] = max(sum(r[0] == kinds[r[1]] for r in whole) for kinds in product("RL", repeat=2))
        separate = lambda c: all(x[3].isdisjoint(y[3]) for x, y in combinations(c, 2))
        three[name] = max(n for n in (0, 1, 2, 3) if any(separate(c) for c in combinations(whole, n)))
        light[name] = sorted(sorted(map(charged, c)) for c in combinations(good, 3) if separate(c) and not any(charged(r)[0] == "t" for r in c))
        assert any(separate(c) for c in combinations(good, 3)) == ("right" in name)
    assert list(one.values()) == [4, 2, 2, 2] and list(three.values()) == [2, 2, 1, 1]
    assert light == {"udd, right": [["cbL", "cbR", "usR"], ["cbL", "csR", "ubR"]], "uds, right": [], "udd, left": [], "uds, left": []}
    print("   complete meson doublets without top, one lepton number:", one)
    print("   lepton doublets with a complete partner, three lepton numbers:", three)
    print("   three lepton doublets with top-free charged partners:", light["udd, right"])
    # one row of any version for each charged lepton
    rows += [("E", i, j, {("u", i), ("d", j)}) for i, j in product(range(3), repeat=2)]
    meson = lambda r: "uct"[r[1]] + "dsb"[r[2]] + "E" if r[0] == "E" else charged(r)
    mixed_count = {}
    for name in expected:
        good = [r for r in rows if r[3].isdisjoint(baryons[name][1]) and meson(r)[0] != "t"]
        mixed_count[name] = sorted(sorted(map(meson, c)) for c in combinations(good, 3) if all(x[3].isdisjoint(y[3]) for x, y in combinations(c, 2)))
    assert [len(x) for x in mixed_count.values()] == [2, 0, 4, 4]
    print("   with right-handed leptons, left rows:", mixed_count["udd, left"], mixed_count["uds, left"])
    # rows with a singlet neutrino: a flavour-diagonal one has a nonzero square by itself
    same, other = both(lambda al: row_nu(0, 0, al)), both(lambda al: row_nu(0, 1, al))
    assert any(square(same, same)) and not any(square(other, other))
    print("   neutral rows with a singlet neutrino: only flavour-changing ones square to zero")


# ---------------------------------------------------------------- 6. anomaly matching
def section_6():
    assert 10 * 1 + 5 * (-3) == -5 and 10 * 1 + 5 * (-27) == (-5) ** 3
    n, x, y, z = sp.symbols("n x y z")                                 # indices of N, S and K-dagger composites
    eqs = {"T T chi": x * n * (n + 1) / 2 + y * n * (n - 1) / 2 + z * n * (n + 2) + 2,
           "F F chi": x * n * (n + 2) + y * n * (n - 2) + z * n * (n + 1) / 2 - 3,
           "chi": x * n * (n + 1) / 2 + y * n * (n - 1) / 2 + z * n * (n + 1) / 2 - 1,
           "F F F": x * n * (n + 4) + y * n * (n - 4) + z * n * (n + 1) / 2 - 5,
           "T T T": x * n * (n + 1) / 2 + y * n * (n - 1) / 2 - z * n * (n + 4) - 10}
    three = sp.solve([eqs["T T chi"], eqs["F F chi"], eqs["chi"]], [x, y, z], dict=True)[0]
    assert sp.simplify(three[z] + 6 / (n * (n + 3))) == 0
    assert sp.simplify(eqs["T T T"].subs(three)) == 0
    rest = sp.factor(eqs["F F F"].subs(three))
    assert sp.solve(sp.numer(sp.together(rest)), n) == [-1]            # never zero for n > 0
    print("anomaly matching: index of K-dagger =", three[z], "; remaining SU(n)_F^3 equation:", rest, "= 0")


if __name__ == "__main__":
    section_1()
    section_2()
    section_3()
    section_4()
    section_6()
    print("all assertions hold")
