"""Check both certificates with Python 3.10+ and its standard library."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path
import re

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

V = range(8)
EDGES = list(combinations(V, 2))
N = len(EDGES)
FULL = (1 << N) - 1
GROUP = factorial(8)
BIT = [[0] * 8 for _ in V]
for j, (i, k) in enumerate(EDGES):
    BIT[i][k] = BIT[k][i] = 1 << j


def masks(name, width):
    rows = Path(__file__).with_name(name).read_text(encoding="ascii").splitlines()
    for row in rows:
        assert re.fullmatch(" ".join(["[a-f0-9]{7}"] * width), row)
        yield tuple(int(x, 16) for x in row.split())


def exact(a, b):
    q, r = divmod(a, b)
    assert r == 0
    return q


def canonical(g):
    """Refine color classes, then try every ordering within each class."""
    assert 0 <= g <= FULL
    edges = [e for j, e in enumerate(EDGES) if g & (1 << j)]
    near = [[] for _ in V]
    for i, j in edges:
        near[i].append(j)
        near[j].append(i)
    color = list(map(len, near))
    while True:
        keys = [(color[i], tuple(sorted(color[j] for j in near[i]))) for i in V]
        palette = sorted(set(keys))
        if len(palette) == len(set(color)):
            break
        color = [palette.index(k) for k in keys]
    cells = [[i for i in V if keys[i] == k] for k in palette]
    best, aut = -1, 0
    pos = [0] * 8
    for layout in product(*(permutations(cell) for cell in cells)):
        for i, v in enumerate(sum(layout, ())):
            pos[v] = i
        value = sum(BIT[pos[a]][pos[b]] for a, b in edges)
        if value > best:
            best, aut = value, 1
        elif value == best:
            aut += 1
    return best, aut


def key(g):
    return canonical(g)[0]


def generate():
    """Augment every type by one edge. Recover deletion counts by balance."""
    layers = [{0}] + [set() for _ in range(N)]
    wt, down, up = {0: 1}, {0: {}}, {}
    for m, layer in enumerate(layers):
        assert sum(wt[g] for g in layer) == comb(N, m)
        for g in layer:
            assert sum(down[g].values()) == m
            counts = Counter()
            for j in range(N):
                if g & (1 << j):
                    continue
                h, aut = canonical(g | (1 << j))
                assert h.bit_count() == m + 1
                w = exact(GROUP, aut)
                wt.setdefault(h, w)
                assert wt[h] == w
                layers[m + 1].add(h)
                counts[h] += 1
            up[g] = set(counts)
            for h, c in counts.items():
                down.setdefault(h, {})[g] = exact(wt[g] * c, wt[h])
    opp = {g: key(g ^ FULL) for g in wt}
    for g in wt:
        assert opp[opp[g]] == g and wt[opp[g]] == wt[g]
        assert {opp[f] for f in down[g]} == up[opp[g]]
    print("types / rigid / covers", len(wt), sum(w == GROUP for w in wt.values()),
          sum(map(len, down.values())))
    assert len(wt) == 12346 and sum(map(len, down.values())) == 125066
    return layers, wt, down, up, opp


def closure(seed, relation):
    visited = set(seed)
    stack = list(visited)
    while stack:
        for g in relation[stack.pop()]:
            if g not in visited:
                visited.add(g)
                stack.append(g)
    return visited


# A graph specified by a list of two-digit edge names.
def graph(names):
    return sum(BIT[int(i)][int(j)] for i, j in names.split())


# Order of the rows in the paper. Isolated vertices are implicit.
SMALL = ["", "01", "01 12", "01 23", "01 12 02", "01 02 03",
         "01 12 23", "01 12 34", "01 23 45"]
FOUR = ["01 23 45 67", "01 12 34 56", "01 12 23 45", "01 12 34 45",
        "01 02 03 45", "01 12 23 34", "01 02 03 34", "01 12 02 34",
        "01 12 23 03", "01 12 02 03", "01 02 03 04"]


def pattern_counts():
    """For each representative, count edge subsets of each pattern type."""
    patterns = [key(graph(s)) for s in SMALL + FOUR]
    assert len(set(patterns)) == 20 and set(patterns) == set.union(*layers[:5])
    assert [wt[h] for h in patterns[:9]] == [1, 28, 168, 210, 56, 280, 840, 1680, 420]
    columns = []
    for h in patterns:
        r = h.bit_count()
        n = {}
        for m, layer in enumerate(layers):
            for g in layer:
                if m <= r:
                    n[g] = int(g == h)
                else:
                    n[g] = exact(sum(d * n[f] for f, d in down[g].items()), m - r)
            if m >= r:
                assert sum(wt[g] * n[g] for g in layer) == wt[h] * comb(N - r, m - r)
        columns.append(n)
    return patterns, columns


def aggregate(table, omitted=False):
    # Count present marks L on G or ordinary omitted coefficients via its complement.
    out = []
    for h, n in zip(patterns, columns):
        total = sum(signed[g] * n[opp[g] if omitted else g] for g in table)
        if omitted and h.bit_count() % 2:
            total = -total
        out.append(exact(total, wt[h]))
    return out


def degree(coeff):
    """First nonzero layer among the tested omissions (sizes 0 through 4)."""
    return N - min(h.bit_count() for h, c in zip(patterns, coeff) if c)


def row(table):
    return [sum(wt[g] for g in table & layer) for layer in layers]


def degree_triangle(g):
    d = sorted(sum(bool(g & BIT[i][j]) for j in V) for i in V)
    return "".join(map(str, d)), columns[4][g]


def joint(table):
    counts = Counter()
    for g in table:
        counts[degree_triangle(g)] += wt[g]
    return counts


def check_table(table, F):
    assert all(down[g].keys() <= table for g in table)
    assert row(table) == F


def elementary_checks():
    # Group all 64 labeled graphs on four vertices by relabeling.
    edges = list(combinations(range(4), 2))
    def mask(G, pi):
        return sum(1 << edges.index(tuple(sorted((pi[a], pi[b]))))
                   for j, (a, b) in enumerate(edges) if G & (1 << j))
    orbits = {frozenset(mask(G, pi) for pi in permutations(range(4))) for G in range(64)}
    retained = sorted((O for O in orbits if len(O) % 4), key=lambda O: min(O).bit_count())
    assert len(orbits) == 11 and sorted(len(O) for O in orbits if not len(O) % 4) == [4, 4, 12, 12, 12]
    assert [len(O) for O in retained] == [1, 6, 3, 3, 6, 1]
    assert all(any(a & b == a for a in U for b in V) for U, V in zip(retained, retained[1:]))
    assert [sum(map(len, retained[:i])) % 4 for i in range(1, 6)] == [1, 3, 2, 1, 3]
    assert all(comb(27, k) % 8 for k in range(28))
    print("four-vertex chain", [len(O) for O in retained], "all 28 threshold checks passed")


def certificate():
    raw = [g for g, in masks("maxima.txt", 1)]
    roots = {key(g) for g in raw}
    assert len(raw) == len(roots) == 171
    X = closure(roots, down)
    cut = graph("04 05 06 07 14 15 16 17 24 25 26 27 34 35 36 37")
    assert key(cut) not in X and key(cut ^ FULL) in X
    M = graph("02 13 46 57")
    assert key(M) in X and key(FULL ^ M) not in X and not (M & 0xb719009)
    print("accept 4K2 and 2K4, reject their complements")
    assert len(X) == 5056 and roots == {g for g in X if not up[g] & X}
    print("maximal / accepted types", len(roots), len(X))
    F = row(X)
    assert F[:11] == [comb(28, i) for i in range(11)] and not any(F[18:])
    assert F[11:18] == [19416180, 20674927, 16792384, 11864520, 6717536, 2204048, 253680]
    M = [sum((-1)**m * comb(m, j) * v for m, v in enumerate(F)) for j in range(5)]
    assert M == [0, 0, 0, 0, 1641570] and sum(F) == 102744608
    print("F", F)
    print("moments / accepted graphs", M, sum(F))
    core = graph("01 04 17 25 26 36 37 45 47 56")
    options = [core | BIT[i][7] for i in (6, 5, 0)]
    assert core == 0x3719009 and options == [0xb719009, 0x7719009, 0x3719049]
    options += [0xfa70c14, 0xee23224]
    ids = list(map(key, options))
    assert ids[0] in roots and set(ids) & X == {ids[0]} and len(set(ids)) == 5
    assert [g.bit_count() for g in ids] == [11, 11, 11, 13, 12]
    assert set(ids) <= rigid
    Y = X - {ids[0]}
    assert all(down[g].keys() <= Y for g in Y | set(ids))
    assert all(ids[0] not in closure({g}, down) for g in ids[1:])
    assert degree(aggregate(Y, True)) == 28
    tables = [Y | {g} for g in ids]
    assert joint(tables[0]) == joint(tables[1])
    alt = key(0xf159009)
    assert alt in rigid and alt not in (Y | set(ids)) and down[alt].keys() <= Y
    assert degree_triangle(alt) == degree_triangle(ids[1]) and vec[alt] == vec[ids[1]]
    other = Y | {alt}
    check_table(other, F)
    assert joint(other) == joint(tables[1])
    assert aggregate(other)[:9] == aggregate(tables[1])[:9]
    assert degree(aggregate(other, True)) == 25
    for A, B in combinations(tables + [other], 2):
        assert len(A ^ B) == 2 and (A ^ B) <= rigid
        assert sum(wt[g] for g in A ^ B) == 80640
    print("six properties, all 15 pairwise distances 80640")
    print("f159009 alternate at degree 25, equal joint counts and signed path sum")
    print("equal joint degree-sequence/triangle counts at degrees 24 and 25")
    assert [degree_triangle(i) for i in ids] == [
        ("22223344", 2), ("22223344", 2), ("22233334", 3), ("22233455", 5), ("22233345", 3)]
    assert [vec[i] for i in ids] == [(22, 2, 10, 36), (22, 2, 10, 37), (21, 3, 8, 29),
                                    (35, 5, 26, 73), (28, 3, 17, 52)]
    for i, table in enumerate(tables):
        actual = row(table)
        assert all(down[g].keys() <= table for g in table)
        assert sum(actual) == sum(F)
        parity = (sum(actual[::2]), sum(actual[1::2]))
        assert (actual == F) == (i <= 2)
        assert (parity == (51372304, 51372304)) == (i <= 3)
        if i == 3:
            assert actual == [v + GROUP*((m == 13)-(m == 11)) for m, v in enumerate(F)]
        if i == 4:
            assert actual == [v + GROUP*((m == 12)-(m == 11)) for m, v in enumerate(F)]
        moments = [sum((-1)**m * comb(m, j) * v for m, v in enumerate(actual))
                   for j in range(5)]
        marks = aggregate(table)
        coeff = aggregate(table, True)
        assert degree(coeff) == degree(marks) == 24 + i
        assert [sum(v*wt[h] for h, v in zip(patterns, marks) if h.bit_count() == r)
                for r in range(5)] == moments
        mass = [sum(wt[h] for h, v in zip(patterns, coeff) if v and h.bit_count() == r)
                for r in range(5)]
        print(f"{options[i]:07x}", degree_triangle(ids[i]), "profile", vec[ids[i]])
        print("  even / odd", *parity, "M0 M1", *moments[:2], "signed P4", 840*marks[6])
        print("  L", marks[:9], "degree", degree(coeff))
        print("  coefficients", coeff[:9], "nonzero counts (28 to 24)", mass)
        assert not any(c % 8 for c in coeff[:9])
        assert coeff[9] % 4 == 2
        if i < 2:
            assert 840*marks[6] == -GROUP*i
        if i == 1:
            assert marks[:9] == [0]*6 + [-48, 48, -96]
        if i == 2:
            assert marks[:9] == [0, 0, 240, -192, -720, 288, 336, -192, 0]
        if i == 3:
            assert moments[:2] == [0, -80640] and coeff[1] == -2880
        if i == 4:
            assert moments[0] == coeff[0] == 80640
    c = aggregate(X, True)
    assert c == aggregate(X) and not any(c[:9])
    aut = [exact(GROUP, wt[h]) for h in patterns]
    assert all(w % 8 == 0 for w in aut[:9])
    assert c[9:] == [-438, 374, 85, -324, 189, -55, 330, -1015, 1432, 851, -1984]
    print("automorphism orders for 0 to 3 edges", aut[:9])
    print("four edges: representative | automorphisms | coefficient | residue")
    for s, a, value in zip(FOUR, aut[9:], c[9:]):
        assert value % a
        print(f"{s:11s} | {a:3d} | {value:5d} | {value % a:3d}")
    assert c[9] == -438 and c[9] % 4 == 2
    assert sum(wt[h] for h in patterns[9:]) == 20475
    print("all 20475 coefficients forced nonzero, degrees mod 4 and 8 both 24")
    return X


def induced_paths(g):
    """An induced P4 has degree multiset 1,1,2,2 within its four vertices."""
    return sum(sorted(sum(bool(g & BIT[i][j]) for j in U) for i in U) == [1, 1, 2, 2]
               for U in combinations(V, 4))


def mod_degree(coeff, q):
    return degree([x % q for x in coeff])


def boundary_checks(X):
    """Both exchanges start from X24. Use ordinary coefficients for modular tests."""
    def exchange(old_mask, new_mask):
        a, b = key(old_mask), key(new_mask)
        assert a in X and b not in X and {a, b} <= rigid
        assert a.bit_count() == b.bit_count() == 12
        T = X ^ {a, b}
        check_table(T, row(X))
        assert T ^ X == {a, b} and sum(wt[g] for g in T ^ X) == 80640
        return a, b, T

    a, b, T = exchange(0xf171118, 0x79b1244)
    # The identical joint key and orbit weight cancel in every histogram entry.
    assert degree_triangle(a) == degree_triangle(b) == ("22233345", 2)
    assert induced_paths(a) == induced_paths(b) == 19
    assert joint(T) == joint(X)
    assert (columns[6][a], columns[6][b]) == (55, 51)
    marks = aggregate(T)
    coeff = aggregate(T, True)
    assert marks[:9] == coeff[:9] == [0]*6 + [-192, 192, -384]
    assert 840 * marks[6] == -4 * GROUP
    assert degree(coeff) == 25 and mod_degree(coeff, 16) == 24
    print("f171118 -> 79b1244: induced paths 19 -> 19, paths 55 -> 51")
    print("  joint counts unchanged, signed paths", 840 * marks[6], "degree", degree(coeff))

    a, b, T = exchange(0xdab0c18, 0xf169244)
    assert degree_triangle(a) == ("22223445", 3)
    assert degree_triangle(b) == ("22233336", 3)
    assert joint(T) != joint(X) and columns[6][a] == columns[6][b] == 54
    assert aggregate(T)[6] == aggregate(X)[6] == 0
    coeff = aggregate(T, True)
    assert coeff[:9] == [0, 0, 240, -192, -720, 0, -288, 24, 576]
    assert degree(coeff) == 26 and mod_degree(coeff, 16) == 25
    assert sum(wt[h] for h, v in zip(patterns, coeff) if h.bit_count() == 3 and v % 16) == 1680
    print("dab0c18 -> f169244: equal nonrigid values, layers, triangles and signed paths")
    print("  coefficients", coeff[:9], "degree", degree(coeff))
    print("  degrees mod 8, 16", mod_degree(coeff, 8), mod_degree(coeff, 16))

    # Sharpness of the modulus at fixed joint degree and triangle counts.
    T = X ^ {key(0xb719009), key(0x7719009)}
    assert joint(T) == joint(X) and (T ^ X) <= rigid
    for table, k in [(X, 0), (T, -1)]:
        coeff = aggregate(table, True)
        assert coeff[:9] == [0]*6 + [48*k, -48*k, 96*k]
        assert mod_degree(coeff, 16) == 24
    assert mod_degree(coeff, 32) == 25
    print("X25 degrees mod 16, 32", mod_degree(coeff, 16), mod_degree(coeff, 32))


def modular_distribution(X):
    """Section 6.3. Only nonrigid values are fixed. No deletion tests here."""
    moduli = (2, 2, 2, 2, 4)
    rho = {}
    for g in rigid:
        m = g.bit_count()
        b, t, s, p = vec[g]
        u = columns[7][g]
        assert u == (m-2)*b - 3*t - 3*s - 2*p
        rho[g] = (b % 2, t % 2, s % 2, p % 2, ((-1)**m * u) % 4)
        B, T, S, P, U = rho[g]
        marks = aggregate({g})[:9]
        predicted = [0, 0, 16*B, 0, 16*T, 16*S, 16*P, 24*U, 0]
        assert all((a-b) % 32 == 0 for a, b in zip(marks, predicted))
    raw = [0xdab0c18, 0xf169244, 0xf171118, 0x7719009, 0x3719049, 0xb719009]
    ids = list(map(key, raw))
    assert len(set(ids)) == 6 and set(ids) <= rigid
    words = ["".join(map(str, rho[g])) for g in ids]
    assert words == ["11100", "01003", "00111", "00010", "11012", "00002"]
    print("rho for six rigid types", " ".join(f"{g:07x}={w}" for g, w in zip(raw, words)))

    def combine(weights, mod):
        return tuple(sum(a*rho[g][i] for g, a in zip(ids, weights)) % q
                     for i, q in enumerate(mod))

    assert len({combine(bits, (2,)*5) for bits in product(range(2), repeat=5)}) == 32
    assert rho[ids[-1]] == (0, 0, 0, 0, 2)
    # Test every choice on these types with all other values as in X24.
    # Compute ordinary coefficients from complementary graphs independently of rho.
    base = aggregate(X - set(ids), True)
    increments = [aggregate({g}, True) for g in ids]
    hist, vectors = Counter(), set()
    for bits in product(range(2), repeat=6):
        diffs = [a - int(g in X) for a, g in zip(bits, ids)]
        v = combine(diffs, moduli)
        assert v not in vectors
        vectors.add(v)
        coeff = [c + sum(a*x for a, x in zip(bits, row))
                 for c, row in zip(base, zip(*increments))]
        pair = mod_degree(coeff, 16), mod_degree(coeff, 32)
        assert pair == (24 + v[-1] % 2, 26 if v[0] else (25 if any(v) else 24))
        assert coeff[9] % 4 == 2
        if pair[0] == 25:
            assert [c % 16 for c in coeff[:9]] == [0]*7 + [8, 0]
            assert wt[patterns[7]] == 1680
        hist[pair] += 1
    assert len(vectors) == 64 and len(rigid) - len(ids) == 3690
    assert hist == {(24, 24): 1, (24, 25): 15, (24, 26): 16, (25, 25): 16, (25, 26): 16}
    print("joint (d16, d32) counts in units of 2^3690", sorted(hist.items()))
    marginal16 = [sum(c for (a, b), c in hist.items() if a == d) for d in (24, 25)]
    marginal32 = [sum(c for (a, b), c in hist.items() if b == d) for d in (24, 25, 26)]
    assert marginal16 == [32, 32] and marginal32 == [1, 31, 32]
    print("mod 16 and mod 32 totals in the same units", marginal16, marginal32)


def reduce(X):
    yes = closure(X - rigid, down)
    no = closure(wt.keys() - X - rigid, up)
    assert yes <= X and not no & X
    free = [layer - yes - no for layer in layers]
    F, forced = row(X), row(yes)
    quotas = [(m, len(S), exact(F[m] - forced[m], GROUP))
              for m, S in enumerate(free) if S]
    print("quotas (edges, undecided, accept)", quotas)
    assert quotas == [(11, 31, 5), (12, 56, 16), (13, 6, 0), (15, 2, 2),
                      (16, 9, 5), (17, 2, 2)]
    assert closure(free[17], down) & free[16] == X & free[16]
    P, Q = free[11:13]
    C = X - P - Q
    assert all(down[g].keys() <= C for g in C | P)
    assert all(down[g].keys() <= C | P for g in Q)
    req = {g: down[g].keys() & P for g in Q}
    assert [sum(len(s) == k for s in req.values()) for k in range(6)] == [21, 10, 8, 12, 3, 2]
    print("fixed accept / reject", len(C), len(wt) - len(C | P | Q))
    print("prerequisite sizes", sorted(Counter(map(len, req.values())).items()))
    return C, P, Q, req


def plus(u, v):
    return tuple(a+b for a, b in zip(u, v))


def score(S):
    return tuple(map(sum, zip(*(vec[g] for g in S))))


def count(X, P, Q, req):
    common = {g for g in Q if not req[g]}
    special = Q - common
    assert len(common) == 21 and len(special) == 35
    # D[k][v] counts k-subsets of common with sum v.
    D = [Counter() for _ in range(17)]
    D[0][(0, 0, 0, 0)] = 1
    for g in common:
        for k in range(16, 0, -1):
            for u, c in D[k-1].items():
                D[k][plus(u, vec[g])] += c
    by_b = [Counter() for _ in D]
    for k, values in enumerate(D):
        assert sum(values.values()) == comb(21, k)
        for u, c in values.items():
            by_b[k][u[0]] += c
    u0, v0 = score(X & P), score(X & Q)
    print("reference vectors", u0, v0)
    assert u0 == (109, 11, 48, 176) and v0 == (448, 45, 270, 843)
    hist = Counter()
    total = lookups = low = lowest = 0
    for first in combinations(P, 5):
        A = set(first)
        u = score(A)
        eligible = [g for g in special if req[g] <= A]
        hist[len(eligible)] += 1
        total += comb(len(common) + len(eligible), 16)
        # For each subset S of eligible, compute what common must supply.
        target = tuple(x + y - z for x, y, z in zip(u, v0, u0))
        requests = [(16, *target)]
        for g in eligible:
            b, t, s, p = vec[g]
            requests += [(k-1, a-b, c-t, d-s, e-p) for k, a, c, d, e in requests]
        lookups += len(requests)
        for k, a, c, d, e in requests:
            assert k >= 0
            low += by_b[k][a]
            if u[0] == u0[0]:
                lowest += D[k][a, c, d, e]
    bins = [hist[j] for j in range(max(hist) + 1)]
    assert bins == [53796, 32868, 22663, 34176, 13302, 6896, 4676, 967, 448, 111, 5, 3]
    print("histogram of extra choices", bins)
    dist = (lowest, low-lowest, total-low)
    print("first sets / lookups / properties", sum(hist.values()), lookups, total)
    print("degrees 24, 25, 26", dist)
    print("gap-two pairs", lowest * (total-low))
    assert sum(hist.values()) == 169911 and lookups == 1522920
    assert dist == (1724547, 2311433824, 235964671609)
    assert total == 238277829980 and lowest * (total-low) == 406932166529286123


def path(X, C, P, Q):
    pairs = [(key(a), key(b)) for a, b in masks("swaps.txt", 2)]
    used = {g for pair in pairs for g in pair}
    assert len(pairs) == 21 and len(used) == 42 and used <= P | Q
    base = C | {a for a, b in pairs}
    F = row(X)
    check_table(base, F)
    assert degree(aggregate(base, True)) == 24
    current, changes = base.copy(), []
    for k, (a, b) in enumerate(pairs, 1):
        assert a in current and b not in current and a.bit_count() == b.bit_count()
        current.remove(a)
        current.add(b)
        check_table(current, F)
        assert (current ^ X) <= rigid
        assert sum(wt[g] for g in base ^ current) == 80640 * k
        coeff = aggregate(current, True)
        assert degree(coeff) == 26
        changes.append(exact(coeff[2], 240))
    assert changes == [5, 9, 12, 14, 15, 16, 17, 16, 15, 16, 17, 18, 19, 18, 19, 19, 19, 18, 17, 15, 10]
    print("adjacent-pair coefficient / 240", changes)
    print("distances 80640 * k for 1 <= k <= 21, maximum", 80640 * len(pairs))


if __name__ == "__main__":
    elementary_checks()
    layers, wt, down, up, opp = generate()
    rigid = {g for g, w in wt.items() if w == GROUP}
    assert len(rigid) == 3696
    signed = {g: (-1)**g.bit_count() * w for g, w in wt.items()}
    patterns, columns = pattern_counts()
    vec = {g: tuple(columns[j][g] for j in (2, 4, 5, 6)) for g in wt}
    X = certificate()
    boundary_checks(X)
    modular_distribution(X)
    C, P, Q, req = reduce(X)
    count(X, P, Q, req)
    path(X, C, P, Q)
    print("PASS")
