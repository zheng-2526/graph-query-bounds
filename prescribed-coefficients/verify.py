"""Exact finite checks for Prescribing high-degree coefficients of graph properties.

Run with Python 3.10+ and the standard library. The default run checks the
certificate at 17, then selected algebraic identities and size estimates.
Use --target Z A B C to select rows for a requested coefficient tuple.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
P = 17
W = factorial(P)
EDGES = tuple(combinations(range(P), 2))
N = len(EDGES)
ALL = (1 << N) - 1


def check(ok, message):
    if not ok:
        raise ValueError(message)


def set_bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def neighbors(mask):
    rows = [0] * P
    for index in set_bits(mask):
        i, j = EDGES[index]
        rows[i] |= 1 << j
        rows[j] |= 1 << i
    return rows


@lru_cache(maxsize=None)
def canonical(mask):
    """Return (canonical complete edge code, order of automorphism group).

    Refinement splits ordered cells, preserving the order between old cells.
    After stabilization every choice of a first vertex in the first unresolved
    cell has a child. A leaf records both endpoints of every edge. No hashing
    approximation or assumption of discreteness after refinement is used.
    """
    rows = neighbors(mask)

    def visit(cells):
        while len(cells) < P:
            refined = []
            for cell in cells:
                if not cell & (cell - 1):
                    refined.append(cell)
                    continue
                parts = {}
                for i in set_bits(cell):
                    signature = tuple((rows[i] & part).bit_count() for part in cells)
                    parts[signature] = parts.get(signature, 0) | (1 << i)
                refined.extend(parts[s] for s in sorted(parts))
            if len(refined) > len(cells):
                cells = refined
                continue
            pos = next(i for i, c in enumerate(cells) if c & (c - 1))
            best, count = None, 0
            for v in set_bits(cells[pos]):
                rest = cells[pos] ^ (1 << v)
                child = cells[:pos] + [1 << v, rest] + cells[pos + 1:]
                key, multiplicity = visit(child)
                if best is None or key < best:
                    best, count = key, multiplicity
                elif key == best:
                    count += multiplicity
            return best, count

        order = [c.bit_length() - 1 for c in cells]
        # Bit i*P+j (i<j) records adjacency in the leaf order.
        key = 0
        for i, u in enumerate(order):
            for j in range(i + 1, P):
                if rows[u] & (1 << order[j]):
                    key |= 1 << (i * P + j)
        return key, 1

    return visit([(1 << P) - 1])


def parse_witness():
    a, b, u = [], [], []
    data = (HERE / "witness-p17.txt").read_text(encoding="ascii").splitlines()
    for i, line in enumerate(data, 1):
        check(re.fullmatch(r"L [0-9a-f]{34} [0-9a-f]{34}|U [0-9a-f]{34}", line),
              f"invalid row {i}")
        tag, *fields = line.split()
        if tag == "L":
            x, y = [int(s, 16) for s in fields]
            check((x & y).bit_count() == 30, f"wrong overlap at row {i}")
            a.append(x)
            b.append(y)
        else:
            u.append(int(fields[0], 16))
    check((len(a), len(b), len(u)) == (288, 288, 578), "wrong family sizes")
    return a, b, u


def verify_family(graphs, size, low):
    keys = set()
    for mask in graphs:
        check(mask.bit_count() == size, "wrong edge count")
        degrees = [row.bit_count() for row in neighbors(mask)]
        check(degrees[0] == 10 if low else 5 <= max(degrees) <= 8,
              "wrong degree condition")
        key, order = canonical(mask)
        check(order == 1 and key not in keys, "nonrigid or repeated type")
        keys.add(key)
    return keys


def distance(x):
    return min(x % P, (-x) % P)


def orbit(pair):
    return frozenset(tuple(sorted(distance(k * i) for i in pair)) for k in range(1, P))


def verify_top(upper_keys):
    chosen = ((1, 2), (1, 3), (1, 5))
    orbits = {orbit(t) for t in combinations(range(1, 9), 2)}
    full = {o for o in orbits if len(o) == 8}
    check(sorted(map(len, orbits)) == [4, 8, 8, 8], "distance orbit sizes")
    check({orbit(t) for t in chosen} == full, "chosen distance orbits")
    codes, forced = set(), {}
    orders = []
    for t in chosen + (min(next(o for o in orbits if o not in full)),):
        g = sum(1 << i for i, (a, b) in enumerate(EDGES) if distance(b - a) in t)
        check(g.bit_count() == 34 and all(s.bit_count() == 4 for s in neighbors(g)),
              "circulant degrees")
        key, order = canonical(g)
        check(key not in codes, "circulant types coincide")
        codes.add(key)
        orders.append(order)
        if t in chosen:
            for i in set_bits(g):
                key, order = canonical(g ^ (1 << i))
                check(key not in upper_keys, "forced adjuster")
                check(forced.setdefault(key, order) == order, "inconsistent stabilizer")
    check(orders == [34, 34, 34, 68], "circulant automorphisms")
    top = sum(W // b for b in orders[:3])
    below = sum(W // b for b in forced.values())
    check(len(forced) == 6 and below == 34 * top == 3 * W, "top shadow")
    print("p=17 distance orbit sizes=8,8,8,4 automorphism orders=34,34,34,68")
    print(f"top types=3 labeled={top} single-deletion types={len(forced)} labeled={below}")
    return top, below


def verify_shadow(a, b_keys):
    seen = set()
    histogram = Counter()
    for g in a:
        for i in set_bits(ALL ^ g):
            key, order = canonical(g | (1 << i))
            check(key not in seen, "duplicate extension type")
            check(key not in b_keys, "lower pair containment")
            seen.add(key)
            histogram[order] += 1
    check(histogram == {1: 29521, 2: 719}, "shadow stabilizers")
    total = sum(count * (W // order) for order, count in histogram.items())
    check(total == 10628118195222528000, "shadow size")
    print(f"upper shadow types={len(seen)} rigid={histogram[1]} "
          f"order-two={histogram[2]} labeled={total}")
    return total


def coefficients(counts):
    """Full and one-missing-edge coefficients by transitivity of edges."""
    full, omitted = 0, 0
    for j, count in enumerate(counts):
        avoid, remainder = divmod((N - j) * count, N)
        check(count >= 0 and remainder == 0, "invalid invariant layer size")
        sign = (-1) ** (N - j)
        full += sign * count
        omitted -= sign * avoid
    return full, omitted


def choose(base, z, a):
    """Counts of U and L rows, in file order, for one target."""
    t, c1 = base
    unit = W // N
    check(z % P == 0, "Z must be a multiple of 17")
    c = ((t - z) // P) * pow(W // P, -1, 289) % 289
    if t == c * W:
        c += 289
    h = ((a - c1) * pow(unit, -1, 289) - 103 * c) % 289
    check(0 <= c <= 578 and 0 <= h <= 288, "prefix too long")
    return c, h


def verify_original():
    a, b, u = parse_witness()
    a_keys = verify_family(a, 31, True)
    b_keys = verify_family(b, 32, True)
    upper_keys = verify_family(u, 33, False)
    check(len(a_keys | b_keys | upper_keys) == 1154, "types overlap")
    print("witness graphs=1154 rigid distinct lower pairs=288 upper choices=578")
    top, below = verify_top(upper_keys)
    shadow = verify_shadow(a, b_keys)
    sizes = [comb(N, j) for j in range(33)] + [below, top]
    sizes[31] -= len(a) * W
    sizes[32] -= shadow + len(b) * W
    base = coefficients(sizes)
    t, c1 = base
    check(base == (10325103619435317025420838831100, -7877671650383964854241723686780),
          "base coefficient mismatch")
    print(f"base full={t} one-missing={c1}")

    unit = W // N
    reached = set()
    for c in range(len(u) + 1):
        for h in range(len(a) + 1):
            full, missing = t - c * W, c1 + (103 * c + h) * unit
            if full != 0:
                reached.add((full % 4913, missing % 289))
    for z, y in product(range(0, 4913, P), range(289)):
        check((z, y) in reached, "unreachable residue pair")
        c, h = choose(base, z, y)
        # Recompute from layer counts, independently of the closed formulas.
        counts = sizes.copy()
        counts[31] += h * W
        counts[32] += h * W
        counts[33] += c * W
        full, missing = coefficients(counts)
        check(full != 0 and full % 4913 == z and missing % 289 == y,
              "incorrect prescription")
    check(len(reached) == 83521, "residue count")
    print(f"reachable pairs={len(reached)} verified prescriptions={len(reached)}")


def edge_mask(edges):
    return sum(1 << EDGE_NUMBER[tuple(sorted(e))] for e in edges)


EDGE_NUMBER = {e: i for i, e in enumerate(EDGES)}
HUB = edge_mask((v, 16) for v in range(16))
PLACEMENTS = (((0, 1), (1, 2)), ((0, 1), (2, 3)))
CODES = (((4, 5), (4, 6)), ((7, 8), (7, 9)))


def group(base, kind):
    """Masks in order empty, {1}, {2}, {1,2} for the placed edges."""
    f = PLACEMENTS[kind]
    graphs = []
    for i in range(4):
        selected = [(i >> j) & 1 for j in range(2)]
        pairs = [CODES[j][selected[j]] for j in range(2)]
        placed = [f[j] for j in range(2) if selected[j]]
        graphs.append(base | edge_mask(pairs + placed))
    return tuple(graphs)


def generated_bases():
    """Deterministic source of 576 short masks. No randomness is assumed."""
    state = 732706

    def take(items, count):
        nonlocal state
        pool = list(items)
        result = []
        for _ in range(count):
            state = (48271 * state) % 2147483647
            result.append(pool.pop(state % len(pool)))
        return result

    for kind in range(2):
        f = PLACEMENTS[kind]
        forbidden = edge_mask(f + CODES[0] + CODES[1])
        kept = 0
        while kept < 288:
            route = take(range(16), 16)
            path = edge_mask(zip(route, route[1:]))
            if path & forbidden:
                continue
            extra = take(set_bits(ALL ^ (HUB | forbidden | path)), 3)
            base = path | sum(1 << i for i in extra + take(set_bits(HUB), 11))
            graphs = group(base, kind)
            if any(max(row.bit_count() for row in neighbors(g)[:-1]) > 9 for g in graphs):
                continue
            types = [canonical(g) for g in graphs]
            if any(b != 1 for _, b in types):
                continue
            keys = {k for k, _ in types}
            # Cheap filter. The complete containment test is done separately.
            if any(canonical(g ^ (1 << i))[0] in keys
                   for g in graphs for i in set_bits(g & edge_mask(f))):
                continue
            kept += 1
            yield kind, base



def load_bases():
    """Check the compact input against its deterministic generation rule."""
    lines = (HERE / "two-edge-bases.txt").read_text(encoding="ascii").splitlines()
    generated = list(generated_bases())
    check(lines == [f"{kind} {base:034x}" for kind, base in generated],
          "fixed masks disagree with generator")
    check(Counter(k for k, _ in generated) == {0: 288, 1: 288}, "wrong group counts")
    return generated


def exact_ratio(x, d):
    q, r = divmod(x, d)
    check(r == 0, "nonintegral count")
    return q


def add(*vectors):
    return tuple(sum(values) for values in zip(*vectors))


def minus(x, y):
    return tuple(a - b for a, b in zip(x, y))


def prefixes(rows):
    totals = [(0, 0, 0, 0)]
    for row in rows:
        totals.append(add(totals[-1], row))
    return totals


def contribution(mask):
    """Four signed coefficients of an entire type, computed by avoidance."""
    labelings = exact_ratio(W, canonical(mask)[1])
    j = mask.bit_count()
    signed = (-1) ** j * labelings
    # Counts of adjacent and disjoint edge pairs in the complement.
    wedges = sum(comb(16 - row.bit_count(), 2) for row in neighbors(mask))
    matchings = comb(N - j, 2) - wedges
    return (signed, -exact_ratio(signed * (N - j), N),
            exact_ratio(signed * wedges, 2040), exact_ratio(signed * matchings, 7140))


def forced_types():
    top = []
    forced = {}
    for t in ((1, 2), (1, 3), (1, 5)):
        g = edge_mask(e for e in EDGES if distance(e[0] - e[1]) in t)
        top.append(g)
        for i in set_bits(g):
            h = g ^ (1 << i)
            forced[canonical(h)[0]] = h
    check(len(forced) == 6, "wrong number of forced 33-edge types")
    return top + list(forced.values())


def rank_two_base(a, b, u, groups):
    """Check the entire antichain, then compute the initial four-vector."""
    listed = {31: list(a), 32: list(b), 33: list(u)}
    for kind, g in groups:
        check((g & HUB).bit_count() == 11 and g.bit_count() == 29,
              "incorrect fixed edge set")
        reserved = edge_mask(PLACEMENTS[kind] + CODES[0] + CODES[1])
        check(g & reserved == 0, "edge reuse")
        for mask, j in zip(group(g, kind), (31, 32, 32, 33)):
            check(mask.bit_count() == j, "incorrect expansion size")
            listed[j].append(mask)

    keys = {}
    for j, family in listed.items():
        keys[j] = set()
        for g in family:
            key, order = canonical(g)
            check(order == 1 and key not in keys[j], "repetition or nonrigid type")
            check(max(row.bit_count() for row in neighbors(g)) > 4, "degree too small")
            keys[j].add(key)
    check(tuple(len(keys[j]) for j in (31, 32, 33)) == (864, 1440, 1154),
          "wrong number of types")
    print("joint antichain: rigid distinct types at 31,32,33 edges=864,1440,1154")

    # All possible one-edge extensions suffice for the 31-to-32 test.
    shadow = {}
    for g in listed[31]:
        for i in set_bits(ALL ^ g):
            h = g | (1 << i)
            key, _ = canonical(h)
            check(key not in shadow and key not in keys[32], "repeated or listed extension")
            shadow[key] = h
    hist = Counter(canonical(g)[1] for g in shadow.values())
    check(hist == {1: 89247, 2: 1469, 4: 4}, "joint upper shadow")
    print(f"joint shadow types={len(shadow)} order-one={hist[1]} "
          f"order-two={hist[2]} order-four={hist[4]}")
    # Any inclusion 31 -> 33 factors through an omitted 32-edge type.
    for g in listed[33]:
        for i in set_bits(g):
            key, _ = canonical(g ^ (1 << i))
            check(key not in shadow and key not in keys[32], "inclusion in a 33-edge type")

    all_low = tuple(sum((-1) ** (N - t - j) * comb(N - t, j) for j in range(33))
                    for t in (0, 1, 2, 2))
    base = all_low
    for g in listed[31] + listed[32]:
        base = minus(base, contribution(g))
    for g in shadow.values():
        base = minus(base, contribution(g))
    for g in forced_types():
        base = add(base, contribution(g))
    check(base[0] % 17 == 0, "joint full coefficient")
    print("joint base:", *base)
    return base


def verify_joint(target):
    a, b, u = parse_witness()
    groups = load_bases()
    base = rank_two_base(a, b, u, groups)
    upper = prefixes(contribution(g) for g in u)
    low = prefixes(add(contribution(x), contribution(y)) for x, y in zip(a, b))
    increments = [[], []]
    for kind, g in groups:
        change = add(*(contribution(x) for x in group(g, kind)))
        increments[kind].append(change)
    corrections = [prefixes(rows) for rows in increments]
    units = (-W // 2040, -W // 7140)
    for kind, rows in enumerate(increments):
        expected = [0] * 4
        expected[2 + kind] = units[kind]
        check(all(v == tuple(expected) for v in rows), "rank-two increment")
        check({v[2 + kind] % 289 for v in corrections[kind]} == set(range(289)),
              "rank-two coverage")
    print(f"joint diagonal increments={units[0]},{units[1]} residues per axis=289,289")

    # Verify the two initial coordinates for every target pair. Each of
    # the two independent corrections then has a full period modulo 289.
    check(all(minus(v, u)[0] == -W for u, v in zip(upper, upper[1:])),
          "full increment")
    check(all(minus(v, u)[:2] == (0, W // N) for u, v in zip(low, low[1:])),
          "one-edge increment")
    first_pairs = set()
    for z, y in product(range(0, 4913, P), range(289)):
        c, h = choose(base[:2], z, y)
        start = add(base, upper[c], low[h])
        check(start[0] != 0 and start[0] % 4913 == z and start[1] % 289 == y,
              "joint prescription failed")
        first_pairs.add((z, y))
    check(len(first_pairs) == 289**2, "joint initial pairs")
    print(f"joint targets by Cartesian product={len(first_pairs) * 289**2}")

    z, y, path, matching = target
    c, h = choose(base[:2], z, y)
    start = add(base, upper[c], low[h])
    i = (path - start[2]) * pow(units[0], -1, 289) % 289
    j = (matching - start[3]) * pow(units[1], -1, 289) % 289
    final = add(start, corrections[0][i], corrections[1][j])
    moduli = (4913, 289, 289, 289)
    check(final[0] != 0 and all((a - b) % m == 0 for a, b, m in zip(final, target, moduli)),
          "requested target failed")
    print("target:", *(v % m for v, m in zip(target, moduli)))
    print(f"prefix lengths: U={c} L={h} adjacent={i} disjoint={j}")
    print("integers:", *final)



def verify_directions():
    """Two separate 17-vertex columns illustrating determinant averaging.

    This local check is independent of both certificates. All direction
    choices give rigid graphs. The resulting two-column matrices may still
    be singular. Each graph has 26 fixed edges and two active code edges.
    """
    specs = (
        (0x08802050700212200040480805E2040288, (0, 16), ((13, 5), (67, 76))),
        (0x0B42A18049030010040A80400040118030, (0, 31), ((101, 73), (10, 120))),
    )
    columns = []
    for fixed, placed, options in specs:
        variable = placed + options[0] + options[1]
        check(fixed.bit_count() == 26 and len(set(variable)) == 6 and
              all(not (fixed >> k) & 1 for k in variable), "test layout")
        choices = []
        for direction in range(4):
            graphs = []
            for i in range(4):
                g = fixed
                for r in range(2):
                    g |= 1 << options[r][((direction ^ i) >> r) & 1]
                    if (i >> r) & 1:
                        g |= 1 << placed[r]
                check(canonical(g)[1] == 1, "test stabilizer")
                graphs.append(g)
            v = add(*(contribution(g) for g in graphs))
            check(v[:2] == (0, 0), "lower rank did not cancel")
            choices.append(v[2:])
        columns.append(choices)
    normalized = [[(exact_ratio(v[0], W // 2040), exact_ratio(v[1], W // 7140))
                   for v in c] for c in columns]
    check(normalized == [[(x, 1 - x) for x in seq]
                         for seq in ((2, 0, 0, 2), (-2, 0, 2, 0))],
          "normalized columns")
    means = [tuple(exact_ratio(s, 4) for s in add(*c)) for c in columns]
    check(means == [(W // 2040, 0), (0, W // 7140)], "mean columns")
    singular = sum((a * d - b * c) % P == 0
                   for (a, b), (c, d) in product(*columns))
    check(singular == 6, "direction enumeration")
    print(f"separate two-column test: choices=16 singular modulo 17={singular}")


def verify_bases():
    """Rank two, changing coordinates each round; no floating point.

    For each column, multiply by its linear part if the product survives,
    otherwise skip it. This variant only tests the top-degree identity and
    group-ring expansion. The proof in the paper gives the general bound.
    """
    for p, m in ((2, 2), (2, 4), (3, 3), (3, 9), (5, 25)):
        poly = {(0, 0): 1}
        selected = []
        for k in range(2 * (m - 1)):
            # Determinant one. The columns may change between rounds.
            for u, v in ((1, k), (k + 1, k * (k + 1) + 1)):
                trial = Counter()
                for (i, j), a in poly.items():
                    if i < m - 1:
                        trial[i + 1, j] += a * u
                    if j < m - 1:
                        trial[i, j + 1] += a * v
                alive = {ij: a % p for ij, a in trial.items() if a % p}
                if alive:
                    selected.append((u, v))
                    poly = alive
        check(set(poly) == {(m - 1, m - 1)} and len(selected) == 2 * (m - 1),
              "truncated polynomial did not reach the top")
        ring = {(0, 0): 1}
        for u, v in selected:
            trial = Counter()
            for (i, j), a in ring.items():
                trial[(i + u) % m, (j + v) % m] += a
                trial[i, j] -= a
            ring = {ij: a % p for ij, a in trial.items() if a % p}
        check(len(ring) == m * m and set(ring.values()) == set(poly.values()),
              "group-ring coefficient mismatch")
    print("changing bases in dimension 2: cyclic factor orders 2,4,3,9,25 verified")


def verify_budgets():
    """Integer tests of the three code pools, including the extra w pairs.

    These are size calculations at large odd orders, with no assumption of
    primality. Compare rigorous base-two log bounds without forming binomials.
    Use delta=1/d, epsilon=1/10 and theta=1/100.
    """
    def ceiling_log2(x):
        return (x - 1).bit_length()

    def capacity(pool, count):
        check(0 < count <= pool, "invalid binomial parameters")
        return count * ((pool // count).bit_length() - 1)

    def width(n, c):
        lo, hi = 1, n.bit_length()
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if (c * mid) << mid <= n:
                lo = mid
            else:
                hi = mid
        return 1 << lo, lo

    root = (1 << 512) + 1
    for d in (2, 3, 5, 12):
        p = root ** (2 * d)
        q = p // d
        n_star = 2 * q + 1
        w = 2 * p - 2 - 4 * q
        k = w + q // 10
        check(0 <= w and 4 * q + w == 2 * p - 2, "edge budget")
        # 4^(2q) times exp(2q) is less than 2^(7q).
        terms = ceiling_log2(2 * q * q) + 7 * q
        log_f = terms + q * ceiling_log2(q)
        log_fa = terms + ((4 * q) // 5) * ceiling_log2(q)
        log_m = k * ceiling_log2(p)
        log_b = log_m + ceiling_log2(1 + log_f + log_m)
        r0, _ = width(n_star, 1 << 20)
        for n in (n_star, 2 * (q // 128 + 1) + 2, 2 * (q - 128) + 2):
            r, ell = width(n, (1 << 20) if n == n_star else 128)
            xi = int(n % 2 == 0)
            h0, left = divmod(n - 1 - xi, r)
            H = h0 - 4 * ell - 2
            check(left % 2 == 0 and r >= 1024 and 8 * r * H >= 7 * n,
                  "tree layout")
            check(r == r0 if n == n_star else r >= 2 * r0, "root separation")
            pool = H * comb(r // 2 - 127, 2) // 2
            check(capacity(pool, q + w) > log_fa + log_b, "tree capacity")
        check(2 * r0 <= q // 100, "mandatory pairs")
        pool = comb(q // 100, 2) // 2
        check(capacity(pool, q + w - r0) > log_fa + log_b, "path capacity")
        m = (102 * q + 99) // 100
        u, h = (2 * q + 4) // 5, (q + 99) // 100
        r = u + h + 3
        c = 3 * q + w - m - 2 * r
        check(q <= c and 2 * r + 2 < m < n_star and 100 * (m - 1) > 101 * q + 400,
              "cone placement")
        check(capacity(comb(h, 2) // 2, c) > log_f + log_b, "cone capacity")
        core = root ** (2 * d - 1)
        check(core < r0 and capacity(comb(core // 2, 2) - 4, 2 * p - core - 3) > log_m,
              "full coefficient supply")
    print("integer size tests at four odd orders: delta=1/2,1/3,1/5,1/12 epsilon=1/10")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=int, nargs=4, default=(0, 1, 2, 3),
                        metavar=("Z", "A", "B", "C"),
                        help="full, one missing, adjacent pair, disjoint pair")
    args = parser.parse_args()
    if args.target[0] % P:
        parser.error("Z must be a multiple of 17")
    verify_original()
    verify_joint(args.target)
    verify_directions()
    verify_bases()
    verify_budgets()
    print("PASS")


if __name__ == "__main__":
    main()

