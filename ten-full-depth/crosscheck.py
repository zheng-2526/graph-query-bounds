"""Four full-depth labelled inputs of each output. Python 3.10+, no packages.
Input files: truth21.tsv, groups.txt. The two generator rows are from
Wu and Peng, groups10.tsv, commit d22958328ec56c3da42f41dd6bb31a024d822a59.
See LICENSE-Wu-Peng.txt. See also full-depth.pdf.
"""

from pathlib import Path
from itertools import combinations
from collections import Counter, defaultdict
from functools import cache, lru_cache

if not __debug__:
    raise RuntimeError("enable assertions")
ROOT = Path(__file__).resolve().parent
GRP = ROOT / "groups.txt"
V = tuple(range(10))
EDGES = tuple(combinations(V, 2))
E = {(a, b): 1 << i for i, (u, v) in enumerate(EDGES) for a, b in ((u, v), (v, u))}
ALL = (1 << 45) - 1


def join(g, p):
    return sum(E[p[i], p[j]] for i, j in EDGES if E[i, j] & g)


def indices(m):
    while m:
        yield (m & -m).bit_length() - 1
        m &= m - 1


def circ(*ds):
    return sum(E[i, j] for i, j in EDGES if min(j - i, i + 10 - j) in ds)


def complete(S):
    return sum(E[i, j] for i, j in combinations(S, 2))


T = {k: sum(E[i, j] for i, j in EDGES if i < k <= j) for k in range(1, 6)}
U = {k: ALL ^ g for k, g in T.items()}
W = circ(2, 4, 5)
sigma = sum(E[0, i] for i in range(1, 9)) + E[8, 9]
A_yes = [W, U[1], U[2], U[3]]
A_no = [T[1], sigma]

M10 = {1, 4, 10, 14, 15, 16, 18, 19, 20, 21}
TRUTH = ROOT / "truth21.tsv"
a = {}
direction = {}
for i, r in enumerate(TRUTH.read_text(encoding="ascii").splitlines()[1:], 1):
    val, hexg, m, tri = r.split()
    g = int(hexg, 16)
    assert g <= ALL and g.bit_count() == int(m) and int(val) == (i <= 7)
    u, v, w = map(int, tri)
    p = list(V)
    p[u], p[v], p[w] = v, w, u
    assert len(set((u, v, w))) == 3 and join(g, p) == g
    a[i] = g
    direction[i] = int(val)

assert len(a) == 21


@cache
def graph(g):
    ns = [0] * 10
    for k in indices(g):
        i, j = EDGES[k]
        ns[i] |= 1 << j
        ns[j] |= 1 << i
    deg = list(map(int.bit_count, ns))
    triangles = [sum((ns[i] & ns[j]).bit_count() for j in indices(ns[i])) for i in V]
    return ns, deg, triangles, sorted(deg)


@cache
def fits(g, h):
    if g & ~h == 0:
        return True
    if g.bit_count() > h.bit_count():
        return False
    ns, d, a, x = graph(g)
    nt, e, b, y = graph(h)
    if any(u > v for u, v in zip(x, y)):
        return False
    domain = [sum(1 << j for j in V if d[i] <= e[j] and a[i] <= b[j]) for i in V]

    def search(rest, av, dom):
        if not rest:
            return True
        u = min(indices(rest), key=lambda i: ((av & dom[i]).bit_count(), -d[i]))
        rest ^= 1 << u
        options = av & dom[u]
        while options:
            bit = options & -options
            v = bit.bit_length() - 1
            # Unused interchangeable target vertices induce equivalent trials.
            options ^= bit
            for j in indices(options):
                if not (nt[j] ^ nt[v]) & ~(bit | (1 << j)):
                    options ^= 1 << j
            reduced = dom[:]
            for i in indices(rest & ns[u]):
                reduced[i] &= nt[v]
            if search(rest, av ^ bit, reduced):
                return True
        return False

    return search(1023, 1023, domain)


def accepted(g, hosts):
    return any(fits(g, h) for h in hosts)


def reject(g, forb):
    return any(fits(h, g) for h in forb)


def matrix(gs, hs):
    return [[int(fits(g, h)) for h in hs] for g in gs]


def consistent(yes, no):
    return not any(reject(g, no) for g in yes)


# Coarse bucket invariant only. Final isomorphism always requires a bijection.
buckets = defaultdict(list)


@cache
def rep(g):
    ns = [0] * 10
    for k in indices(g):
        i, j = EDGES[k]
        ns[i] |= 1 << j
        ns[j] |= 1 << i
    d = list(map(int.bit_count, ns))
    key = tuple(
        sorted(
            (
                d[i],
                sum(d[j] for j in indices(ns[i])),
                sum((ns[i] & ns[j]).bit_count() for j in indices(ns[i])),
            )
            for i in V
        )
    )
    candidates = buckets[key]
    for h in candidates:
        if fits(g, h):
            assert g.bit_count() == h.bit_count()
            return h
    candidates.append(g)
    return g


def labels(k):
    return tuple(map(int, k))


def mul(p, q):
    return tuple(p[i] for i in q)


def group(gens):
    assert all(tuple(sorted(g)) == V for g in gens)
    seen = {V}
    todo = [V]
    while todo:
        h = todo.pop()
        for g in gens:
            t = mul(g, h)
            if t not in seen:
                seen.add(t)
                todo.append(t)
    return seen


def orbits(gens, remove=0):
    remaining = ALL
    parts = []
    while remaining:
        z = remaining & -remaining
        while True:
            old = z
            for p in gens:
                z |= join(z, p)
            if z == old:
                break
        assert z & ~remaining == 0
        remaining ^= z
        parts.append(z)
    if remove:
        assert remove.bit_count() == 1
        parts.remove(remove)
    return parts


def cube(o, initial=0):
    out = [initial]
    for z in o:
        out += [x | z for x in out]
    return out


def pp(n):
    for q in (2, 3, 5, 7):
        k = n
        while k % q == 0:
            k //= q
        if k == 1:
            return q


def qualifies(gens):
    whole = group(gens)
    # All subsets of the given generators are tried as subgroup generators.
    for k in range(len(gens), -1, -1):
        for subset in combinations(gens, k):
            H = group(subset)
            if not pp(len(H)):
                continue
            if any({mul(g, h) for h in H} != {mul(h, g) for h in H} for g in gens):
                continue
            for x in sorted(whole):
                order = 1
                y = x
                while y not in H:
                    order += 1
                    y = mul(x, y)
                if order * len(H) == len(whole):
                    return len(whole), len(H), order
    raise AssertionError(gens)


g9 = {
    int(j): tuple(map(labels, rest))
    for j, *rest in map(str.split, GRP.read_text("ascii").splitlines())
}

assert set(g9) == {36, 425}


def all_ideals(graphs):
    """Enumerate all antichains as sets of maximal accepted types, including the empty antichain."""
    rows = matrix(graphs, graphs)
    uppers = [sum(v << j for j, v in enumerate(r)) for r in rows]
    lowers = [sum(v << j for j, v in enumerate(r)) for r in zip(*rows)]
    comparable = [i | j for i, j in zip(uppers, lowers)]

    def visit(rest, ideal):
        yield ideal
        while rest:
            i = (rest & -rest).bit_length() - 1
            rest ^= 1 << i
            yield from visit(rest & ~comparable[i], ideal | lowers[i])

    yield from visit((1 << len(graphs)) - 1, 0)


def ranks(faces, q):
    # Cancel a unit boundary incidence and update other column supports.
    # One cardinality grade at a time. No orientation data omitted, even mod 5.
    groups = defaultdict(set)
    for s in faces:
        groups[s.bit_count()].add(s)
    result = []
    for k in range(max(groups) + 1):
        rank = 0
        basis = {}
        for s in sorted(groups[k]):
            col = {s ^ (1 << i): 1 if j % 2 == 0 else q - 1 for j, i in enumerate(indices(s))}
            assert all(t in groups[k - 1] for t in col)
            while col:
                i = min(col)
                x = col[i]
                if i not in basis:
                    scale = pow(x, -1, q)
                    basis[i] = {t: (v * scale) % q for t, v in col.items()}
                    rank += 1
                    break
                for t, v in basis[i].items():
                    u = (col.get(t, 0) - x * v) % q
                    if u:
                        col[t] = u
                    else:
                        col.pop(t, None)
        result.append(len(groups[k]) - rank)
        if k:
            result[k - 1] -= rank
    assert all(v >= 0 for v in result)
    return tuple(result)


def enumeration(yes, no, bound, show=True):
    kinds = list(map(rep, cube(orbits(g9[36]))))
    types = sorted(set(kinds))
    lo = {t for t in types if accepted(t, yes)}
    hi = {t for t in types if reject(t, no)}
    assert not lo & hi
    free = sorted(set(types) - lo - hi)
    hist = Counter()
    n = 0
    output = []
    for ide in all_ideals(free):
        n += 1
        y = lo | {free[i] for i in indices(ide)}
        K = {s for s, t in enumerate(kinds) if t in y}
        e = sum((-1) ** s.bit_count() for s in K)
        if abs(e) > bound:
            continue
        beta = ranks(K, 5)
        assert e == sum((-1) ** j * z for j, z in enumerate(beta))
        hist[e, sum(beta)] += 1
        if sum(beta) > bound:
            continue
        profile = [W, circ(1, 2), circ(1, 3), circ(1, 4), circ(1, 5)]
        assert set(map(rep, profile)) <= set(types)
        output.append((y, set(types) - y, e, beta, "".join(str(int(rep(p) in y)) for p in profile)))
    if show:
        print(
            "classes",
            len(types),
            "in/out/open",
            len(lo),
            len(hi),
            len(free),
            "ideals",
            n,
            "Euler within bound",
            sum(hist.values()),
            "Betti<=bound",
            len(output),
        )
        assert n == 931 and sum(hist.values()) == 107
        print(
            "survivors by Euler, profile and total Betti",
            sorted(Counter((e, z, sum(b)) for _, _, e, b, z in output).items()),
        )
    return output


def signed_pins(J):
    yes = A_yes + [a[i] for i in J if direction[i]]
    no = A_no + [a[i] for i in J if not direction[i]]
    assert consistent(yes, no)
    return yes, no


def stage5():
    low = [a[i] for i in M10 if direction[i]]
    high = [a[i] for i in M10 if not direction[i]]
    surviving = enumeration(low, high, 3)
    assert len(surviving) == 4
    assert all(e == 0 and rep(W) in y for y, n, e, beta, z in surviving)
    assert all(sum(b) == 0 for _, _, _, b, _ in surviving)
    assert [t for t in range(-3, 4) if t % 5 == 0] == [0]


def stage9():
    # F_9 = F_3[u]/(u^2+1).  Translations by 1 and u, then multiply by 1+u.
    def nine(a, b):
        return a % 3 + 3 * (b % 3)

    pairs = [(k % 3, k // 3) for k in range(9)]
    generators = (
        tuple([nine(a + 1, b) for a, b in pairs] + [9]),
        tuple([nine(a, b + 1) for a, b in pairs] + [9]),
        tuple([nine(a - b, a + b) for a, b in pairs] + [9]),
    )
    assert qualifies(generators) == (72, 9, 8)
    assert sorted(o.bit_count() for o in orbits(generators)) == [9, 36]
    p = labels("1234567809")
    star = sum(E[j, 9] for j in range(9))
    internal = orbits([p])
    internal.remove(star)
    ternary = sum(E[i, j] for i, j in combinations(range(9), 2) if (j - i) % 3 == 0)
    assert ternary in internal and fits(ternary, a[1])
    assert all(fits(a[10], star | x) for x in internal)
    # In the contrary case all star terms but the star itself vanish.
    # u1=0, so the internal K9 term is absent.
    z = Counter()
    for k, g in enumerate(cube(internal)):
        if g != ALL ^ star:
            z[rep(g)] += (-1) ** k.bit_count()
    residual = {t: c % 3 for t, c in z.items() if c % 3}
    assert residual == {0: 1, rep(ternary): 2, rep(ALL ^ star ^ ternary): 2}
    assert all((1 - 1 - 1 - i) % 3 for i in (0, 1))
    print("9-cycle internal residues when U1 rejected", [(hex(t), r) for t, r in residual.items()])


def stage7():
    # 7 translations and x -> 2x on 0..6, preserving 7,8,9 separately.
    gs = [labels("1234560789"), tuple([2 * i % 7 for i in range(7)] + [7, 8, 9])]
    assert qualifies(tuple(gs)) == (21, 7, 3)
    o = orbits(gs, E[8, 9])
    assert len(o) == 6
    rows = [list(map(rep, cube(o, b * E[8, 9]))) for b in [0, 1]]
    types = set(rows[0] + rows[1])
    yes = [U[1], W, a[1], a[4]]
    no = [T[1]] + [a[j] for j in M10 if not direction[j]]
    assert consistent(yes, no)
    lo = {g for g in types if accepted(g, yes)}
    hi = {g for g in types if reject(g, no)}
    free = sorted(types - lo - hi)
    assert set(map(rep, (U[2], T[2], U[3], sigma))) <= types
    hist = Counter()
    n = 0
    for ide in all_ideals(free):
        n += 1
        sel = lo | {free[i] for i in indices(ide)}
        d, l = [sum((-1) ** i.bit_count() for i, t in enumerate(row) if t in sel) for row in rows]
        # S_G(root)=0. Since up to two pairs in total, |D_G|+|L_G|<=2.
        if d != l or abs(d) + abs(l) > 2:
            continue
        hist[d, l, tuple(int(rep(g) in sel) for g in [U[2], T[2], U[3], sigma])] += 1
    print(
        "7-cycle extension",
        len(types),
        "classes",
        len(lo),
        len(hi),
        len(free),
        "ideals",
        n,
        "survivors",
        sorted(hist.items()),
    )
    assert n == 27 and hist == Counter({(0, 0, (0, 0, 1, 0)): 1, (0, 0, (1, 0, 1, 0)): 1})


def stage8():
    # On F2^3 represented by low bits, primitive multiplier X mod X^3+X+1.
    gens = [tuple([i ^ c for i in range(8)] + [8, 9]) for c in (1, 2, 4)]
    gens.append(labels("0123456798"))
    gens.append(tuple([(2 * i) ^ (11 if i & 4 else 0) for i in range(8)] + [8, 9]))
    assert qualifies(tuple(gens)) == (112, 16, 7)
    p = orbits(gens, E[8, 9])
    assert len(p) == 2 and sorted(map(int.bit_count, p)) == [16, 28]
    k8 = complete(range(8))
    assert k8 in p and fits(k8, U[1])
    assert all((i - v) % 7 or i == v for i in range(-2, 3) for v in range(-2, 3))
    print("8-point affine action", list(map(hex, p)), "C7 quotient on 2-group")


def compact_star(face, vars, n, by_degree=False):
    # Positions correspond to graph classes. -1 forced, -2 absent.
    # For a fixed apex use the quotient complex K/star(v).
    def cells(j):
        return [
            s
            for s, t in enumerate(face)
            if not (s >> j) & 1 and t != -2 and face[s | (1 << j)] != -1
        ]

    choices = [cells(j) for j in range(n)]
    j = min(range(n), key=lambda j: len(choices[j]))
    pool = choices[j]
    index = {s: i for i, s in enumerate(pool)}
    columns = [sum(1 << index[r] for i in indices(s) if (r := s ^ (1 << i)) in index) for s in pool]

    def code(s):
        return 1 << face[s] if face[s] >= 0 else 0

    pairs = [(code(s), code(s | (1 << j))) for s in pool]
    # Star quotient basis positions as bit masks: F_s in K and F_(s+v) outside K.
    fixed = sum(1 << i for i, (p, q) in enumerate(pairs) if not p and not q)
    yes = [0] * vars
    no = [0] * vars
    for i, (p, q) in enumerate(pairs):
        if p:
            yes[p.bit_length() - 1] |= 1 << i
        elif q:
            fixed |= 1 << i
        if q:
            no[q.bit_length() - 1] |= 1 << i

    @lru_cache(maxsize=65536)
    def rank_total(cells):
        b = cells.bit_count()
        piv = {}
        for i in indices(cells):
            d = cells & columns[i]
            while d:
                k = d.bit_length() - 1
                if k not in piv:
                    piv[k] = d
                    break
                d ^= piv[k]
        total = b - 2 * len(piv)
        if not by_degree:
            return total
        # Each pivot row has size i and its source column has size i+1.
        # The pivot lowers both adjacent homology dimensions by one.
        dims = Counter(pool[k].bit_count() for k in indices(cells))
        for k in piv:
            i = pool[k].bit_count()
            dims[i] -= 1
            dims[i + 1] -= 1
        assert all(v >= 0 for v in dims.values()) and sum(dims.values()) == total
        return tuple(sorted((i - 1, v) for i, v in dims.items() if v))

    def betti(sel):
        left = fixed
        right = 0
        for i in sel:
            left |= yes[i]
            right |= no[i]
        return rank_total(left & ~right)

    return j, len(pool), betti


def inspect(raw, J):
    yes, no = signed_pins(J)
    types = sorted(set(raw))
    pos = {t for t in types if accepted(t, yes)}
    neg = {t for t in types if reject(t, no)}
    assert not pos & neg
    free = sorted(set(types) - pos - neg)
    lookup = {g: i for i, g in enumerate(free)}
    face = [-1 if t in pos else -2 if t in neg else lookup[t] for t in raw]
    weights = Counter()
    for i, v in enumerate(face):
        weights[v] += (-1) ** i.bit_count()
    j, size, betti = compact_star(face, len(free), len(raw).bit_length() - 1)
    hist = Counter()
    count = checked = 0
    kept = []
    for b in all_ideals(free):
        count += 1
        selected = list(indices(b))
        z = weights[-1] + sum(weights[i] for i in selected)
        if z not in (-2, 0, 2):
            continue
        checked += 1
        r = betti(selected)
        assert r >= abs(z) and (r - z) % 2 == 0
        if r > 2:
            continue
        hist[z, r] += 1
        kept.append((b, z, r))
    print(
        "present branch",
        "types",
        len(types),
        "free",
        len(free),
        "apex index",
        j,
        "potential basis",
        size,
        "ideals",
        count,
        "Euler",
        checked,
        "Smith",
        sorted(hist.items()),
        flush=True,
    )
    return free, kept


def marked():
    G = g9[425][:-1]
    assert len(group(G)) == 8
    res = []
    for q in (1, E[8, 9]):
        parts = orbits(G, q)
        assert len(parts) == 15
        raw = list(map(rep, cube(parts, q)))
        res.append(raw)
    return res


def joint_links():
    # An isomorphism may move the marked edge. Common forced types
    # need no cross-check, by transitivity of the embedding relation.
    first, second = marked()
    F, A = inspect(first, M10)
    G, B = inspect(second, M10)
    assert len(F) == 47 and len(A) == 262 and {z for m, z, beta in A} == {-2}
    # Thus m1=2, m0=0; both marked P deletion sums vanish.
    # At the same root this forces equal link sums.
    B = [(m, z, b) for m, z, b in B if z == -2]
    assert len(G) == 35 and len(B) == 264
    must = [sum(int(fits(g, f)) << j for j, g in enumerate(G)) for f in F]
    never = [sum(int(fits(f, g)) << j for j, g in enumerate(G)) for f in F]
    pairs = []
    for m, _, _ in A:
        y = n = 0
        for i in range(len(F)):
            if m >> i & 1:
                y |= must[i]
            else:
                n |= never[i]
        for p, _, _ in B:
            if not (y & ~p or n & p):
                pairs.append((m, p))
    assert len(pairs) == 120
    print(
        "links with sum -2:",
        len(A),
        len(B),
        "pairs",
        len(pairs),
        "distinct projections",
        len(set(m for m, p in pairs)),
        len(set(p for m, p in pairs)),
        flush=True,
    )
    return F, G, pairs


def deletions(F, G, pairs):
    gen = g9[425][:-1]
    parts = orbits(gen)
    assert len(group(gen)) == 8 and len(parts) == 16
    source = list(map(rep, cube(parts)))
    yes, no = signed_pins(M10)
    atlas = set(source)
    lo = {g for g in atlas if accepted(g, yes)}
    hi = {g for g in atlas if reject(g, no)}
    assert not lo & hi
    unforced = atlas - lo - hi
    assert set(F) | set(G) <= unforced
    rest = sorted(unforced - set(F) - set(G))
    print(
        "root types",
        len(atlas),
        "unforced",
        len(unforced),
        "known at links",
        len(set(F) | set(G)),
        "remaining",
        len(rest),
        flush=True,
    )
    deletion = [list(map(rep, cube(orbits(gen, q)))) for q in [1, E[8, 9]]]
    counts = Counter()
    dims = Counter()
    profiles = Counter()
    graded = Counter()
    for m, p in pairs:
        Y = {g for X, z in ((F, m), (G, p)) for j, g in enumerate(X) if z >> j & 1}
        N = (set(F) | set(G)) - Y
        assert all(
            (g in Y) == bool(z >> j & 1) for X, z in ((F, m), (G, p)) for j, g in enumerate(X)
        )
        assert consistent(Y, N)
        pos = lo | Y | {g for g in rest if accepted(g, Y)}
        neg = hi | N | {g for g in rest if reject(g, N)}
        assert not pos & neg
        free = sorted(set(rest) - pos - neg)
        dims[len(free)] += 1
        tests = []
        for r in deletion:
            face = [-1 if g in pos else -2 if g in neg else free.index(g) for g in r]
            weights = Counter()
            for i, g in enumerate(face):
                weights[g] += (-1) ** i.bit_count()
            j, n, rank = compact_star(face, len(free), 15, by_degree=True)
            tests.append((weights, rank))
        for z in all_ideals(free):
            sel = list(indices(z))
            counts["ideal"] += 1
            if any(w[-1] + sum(w[i] for i in sel) for w, rk in tests):
                continue
            counts["Euler"] += 1
            pair = tuple(rk(sel) for w, rk in tests)
            graded[pair] += 1
            profile = tuple(sum(b for i, b in h) for h in pair)
            profiles[profile] += 1
            if profile == (0, 0):
                counts["Smith"] += 1
    print("remaining distributions", sorted(dims.items()))
    print("ideals", counts["ideal"], "Euler", counts["Euler"], "Smith", counts["Smith"])
    print("joint deletion Betti numbers", sorted(profiles.items()))
    assert profiles == Counter({(8, 8): 1040, (16, 16): 1140, (24, 24): 220, (32, 32): 100})
    assert counts["ideal"] == 39200 and counts["Euler"] == 2500 and not counts["Smith"]

    def describe(h):
        return " ".join(f"[{i},{b}]" for i, b in h)

    for (a, b), n in sorted(graded.items()):
        if a != b:
            delta = Counter(dict(a))
            delta.subtract(dict(b))
            assert delta == Counter({4: -2, 6: 2})
        print("Grades 01", describe(a), "89", describe(b), "count", n)
    minima = [min(dict(pair[j]).get(4, 0) for pair in graded) for j in range(2)]
    different = sum(n for (a, b), n in graded.items() if a != b)
    assert len(graded) == 10 and sum(graded.values()) == counts["Euler"]
    assert minima == [2, 4] and different == 1250
    print("Degree 4 minima", *minima, "unequal profiles", different)


if __name__ == "__main__":
    stage5()
    stage9()
    stage7()
    stage8()
    deletions(*joint_links())
    print("PASS ten prescribed values, closed-star quotients")
