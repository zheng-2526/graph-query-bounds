"""Finite checks for Block cancellation and the degree of graph properties modulo four.

Python >= 3.10, standard library. Run python -I -B verify.py --check to
compare against expected.txt. All counts use labeled graphs and integers.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, inf
from pathlib import Path
import sys


def val(n, p):
    if not n:
        return inf
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return e


def power_index(n, p):
    """The exponent if n is a p-power, otherwise None."""
    e = val(n, p)
    return e if p ** e == n else None


def predicted(m, sizes, p):
    """Theorem 2. All experimental counts below are computed separately."""
    if max(sizes) == 1:
        return (inf,) * 3
    counts = Counter(power_index(n, p) for n in sizes)
    if None in counts:
        return (0,) * 3
    a = val(m, p)
    e = min(val(c, p) for d, c in counts.items() if d)
    e2 = e + min(e, val(2 * counts[0], p))
    b_i = max(1, a) if p == 2 else a + 1
    b_g = a if p == 2 and a and not e else 1 + a + e
    return b_i, b_g, 1 + val(comb(m, 2), p) + e2


def orbit(start, moves):
    """Positive words in a finite permutation group suffice."""
    seen = {start}
    todo = [start]
    for x in todo:
        for move in moves:
            y = move(x)
            if y not in seen:
                todo.append(y)
                seen.add(y)
    return frozenset(seen)


@lru_cache(None)
def subgroups(n):
    """Return every labeled subgroup of S_n together with generators."""
    ident = tuple(range(n))
    group = tuple(permutations(ident))
    first = frozenset([ident])
    known = {first: ()}
    queue = [first]
    for H in queue:
        for g in group:
            if g in H:
                continue
            gens = known[H] + (g,)
            maps = tuple(lambda x, t=t: tuple(t[i] for i in x) for t in gens)
            K = orbit(ident, maps)
            if K not in known:
                known[K] = gens
                queue.append(K)
    assert len(known) == (0, 1, 2, 6, 30)[n]
    return tuple(known.items())


def point_sizes(n, H):
    return tuple(sorted(map(len, {frozenset(g[i] for g in H) for i in range(n)})))


def edge_move(edges, g):
    """Tabulate two halves of a bit permutation, at most 256 entries each."""
    index = {e: j for j, e in enumerate(edges)}
    bits = [1 << index[tuple(sorted((g[u], g[v])))] for u, v in edges]
    h = len(bits) // 2

    def table(positions):
        a = [0]
        for b in positions:
            a += [v | b for v in a]
        return a

    low, high = table(bits[:h]), table(bits[h:])
    return lambda mask: low[mask & ((1 << h) - 1)] | high[mask >> h]


def inner_moves(m, q, edges, generators):
    """Extend one copy of a generator at a time."""
    return tuple(edge_move(edges, tuple(v if v // q != b else q * b + g[v % q]
                                        for v in range(m * q)))
                 for b in range(m) for g in generators)


def outer_moves(m, q, edges, generators):
    return tuple(edge_move(edges, tuple(q * g[v // q] + v % q for v in range(m * q)))
                 for g in generators)


def uncolored_key(n, edges, mask):
    """Order degree classes, then try all orders inside each class."""
    chosen = [e for j, e in enumerate(edges) if mask & (1 << j)]
    deg = Counter(v for e in chosen for v in e)
    classes = {}
    for v in range(n):
        classes.setdefault(deg[v], []).append(v)
    options = []
    first = 0
    for d in sorted(classes):
        block = classes[d]
        options.append([tuple(zip(block, perm)) for perm in
                        permutations(range(first, first + len(block)))])
        first += len(block)
    best = None
    for order in product(*options):
        g = dict(pair for block in order for pair in block)
        code = sum(1 << (n * min(g[u], g[v]) + max(g[u], g[v])) for u, v in chosen)
        if best is None or code < best:
            best = code
    return best


def ambient_types(m, q, edges):
    """Only one expensive ordinary-isomorphism test per block-preserving orbit."""
    def swaps(n):
        return tuple(tuple((i + 1 if j == i else i if j == i + 1 else j)
                           for j in range(n)) for i in range(n - 1))

    moves = inner_moves(m, q, edges, swaps(q)) + outer_moves(m, q, edges, swaps(m))
    types = [None] * (1 << len(edges))
    count = 0
    for x in range(len(types)):
        if types[x] is not None:
            continue
        count += 1
        key = uncolored_key(m * q, edges, x)
        for y in orbit(x, moves):
            types[y] = key
    return types, count


def prefix(d):
    """Alternating prefixes with the final coefficient omitted."""
    assert d[0] == d[-1] == 0
    total = 0
    result = []
    for j, x in enumerate(d[:-1]):
        total += (-1) ** j * x
        result.append(total)
    return result


def exhaustive(report):
    # I is the minimum valuation of a nonfixed orbit size under <U,R>.
    # G is the minimum valuation of a nonfixed count per ordinary type.
    # Appending a type to the threshold one edge earlier realizes its
    # signed count as a difference of two decreasing graph properties.
    cases = 0
    for m, q in [(2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (4, 1)]:
        edges = tuple((u, v) for u, v in combinations(range(m * q), 2)
                      if u // q != v // q)
        types, ambient = ambient_types(m, q, edges)
        ordinary = len(set(types))
        if (m, q) == (2, 4):
            assert (ambient, ordinary) == (192, 191)
        n_cases = 0
        for P, pgens in subgroups(q):
            inside = inner_moves(m, q, edges, pgens)
            sizes = point_sizes(q, P)
            fixed = bytearray(all(move(x) == x for move in inside)
                              for x in range(len(types)))
            assert sum(fixed) == 2 ** (comb(m, 2) * len(sizes) ** 2)
            counts = Counter()
            layer = [0] * (len(edges) + 1)
            for x, kind in enumerate(types):
                if not fixed[x]:
                    counts[kind] += 1
                    layer[x.bit_count()] += 1
            totals = prefix(layer)
            for R, rgens in subgroups(m):
                if point_sizes(m, R) != (m,):
                    continue
                moves = inside + outer_moves(m, q, edges, rgens)
                done = fixed.copy()
                lengths = []
                for x in range(len(types)):
                    if done[x]:
                        continue
                    members = orbit(x, moves)
                    lengths.append(len(members))
                    for y in members:
                        assert not done[y]
                        done[y] = 1
                assert sum(lengths) == sum(counts.values())
                for p in (2, 3, 5):
                    def least(seq):
                        return min((val(x, p) for x in seq), default=inf)

                    actual = least(lengths), least(counts.values()), least(totals)
                    assert actual == predicted(m, sizes, p), (m, sizes, p, actual)
                    # Check attainability using the actual descending families.
                    best = actual[2]
                    for kind, number in counts.items():
                        k = kind.bit_count()
                        assert 0 < k < len(edges)
                        best = min(best, val(totals[k - 1] + (-1) ** k * number, p))
                    assert best == actual[1]
                    n_cases += 1
        cases += n_cases
        report.append(f"m={m} q={q} graphs={len(types)} block_types={ambient} "
                      f"ordinary_types={ordinary} cases={n_cases}")
    assert cases == 162
    report.append(f"Exhaustive (m,q,P,R,p) cases: {cases}")


def binary_stabilizers(report):
    """Two cells of size two per block. Enumerate all low-rank equations.

    In a 2-by-2 binary rectangle independent swaps give a subgroup of F_2^2
    as stabilizer. Equations are single bits, xor of the two bits, or both
    single bits. A row space is stored as its FULL set of xor combinations.
    The orbit of the row space is an equivariant image of a graph orbit.
    """
    edges = ((0, 2), (0, 3), (1, 2), (1, 3))
    flips = inner_moves(2, 2, edges, ((1, 0),))
    local = Counter()
    for x in range(16):
        keep = set()
        for code in range(4):
            y = x
            for j, flip in enumerate(flips):
                if code >> j & 1:
                    y = flip(y)
            if y == x:
                keep.add(code)
        local[frozenset(keep)] += 1
    assert len(local) == 5 and sum(local.values()) == 16
    for m in (2, 3, 4):
        vertices = tuple(range(2 * m))
        bits = [1 << i for i in vertices]
        rows = bits + [(1 << i) | (1 << j) for i, j in combinations(vertices, 2)
                       if i // 2 != j // 2]
        rotate = tuple((i + 2) % (2 * m) for i in vertices)
        maps = [rotate] + [tuple(i ^ (i // 2 == b) for i in vertices) for b in range(m)]

        def space_move(g):
            table = [0]
            for i in g:
                table += [v | (1 << i) for v in table]
            return lambda space: frozenset(table[v] for v in space)

        moves = tuple(map(space_move, maps))
        bound = predicted(m, (2, 2), 2)[1]
        spaces = {frozenset([0])}
        for t in range(1, bound):
            spaces = {V | frozenset(v ^ u for v in V)
                      for V in spaces for u in rows if u not in V}
            done = set()
            totals = []
            tight = 0
            for V in spaces:
                if V in done:
                    continue
                members = orbit(V, moves)
                assert members <= spaces and len(V) == 2 ** t
                done.update(members)
                L = len(members)
                totals.append(t + val(L, 2))
                active = sum(b for b in bits if any(b & v for v in V))
                if active.bit_count() == 2 * t and t <= 2:
                    pairs = [v for v in V if v.bit_count() == 2]
                    assert len(pairs) == t and sum(pairs) == active
                    assert all(not (a & b) for a, b in combinations(pairs, 2))
                    assert val(L * t, 2) >= val(m, 2) + 1
                    tight += 1
            assert min(totals) >= bound
            report.append(f"Two pairs per block: m={m} rank={t} spaces={len(spaces)} "
                          f"orbits={len(totals)} min_v2={min(totals)} exceptional_orbits={tight}")


def four_vertices(report):
    edges = tuple(combinations(range(4), 2))
    maps = [edge_move(edges, g) for g in permutations(range(4))]
    classes = sorted({frozenset(f(x) for f in maps) for x in range(64)}, key=min)
    assert len(classes) == 11
    residues = Counter()
    minima = [inf, inf]
    for choices in product((0, 1), repeat=len(classes) - 2):
        accepted = {0}
        for keep, kind in zip(choices, classes[1:-1]):
            if keep:
                accepted.update(kind)
        if not all((x ^ (1 << j)) in accepted for x in accepted
                   for j in range(6) if x >> j & 1):
            continue
        signed = sum((-1) ** x.bit_count() for x in accepted)
        assert signed % 4 == len(accepted) % 4 != 0
        residues[signed % 4] += 1
        table = [int(x in accepted) for x in range(64)]
        for j in range(6):
            for x in range(64):
                if x >> j & 1:
                    table[x] -= table[x ^ (1 << j)]
        assert table[-1] == signed
        for i, modulus in enumerate((2, 4)):
            degree = max(x.bit_count() for x, a in enumerate(table) if a % modulus)
            minima[i] = min(minima[i], degree)
    assert sum(residues.values()) == 22 and minima == [4, 6]
    report.append(f"Four vertices: 22 proper nonempty downsets, "
                  f"residue counts at 1,2,3 = {tuple(residues[x] for x in (1, 2, 3))}")
    path = sum(1 << edges.index((i, i + 1)) for i in range(3))
    paths = {edge_move(edges, g)(path) for g in permutations(range(4))
             if sum(u > v for u, v in combinations(g, 2)) % 2 == 0}
    accepted = {x for x in range(64) if x.bit_count() <= 2} | paths
    assert len(accepted) == 28 and sum((-1) ** x.bit_count() for x in accepted) == 4
    report.append("Alternating group counterexample: unsigned=28 signed=4")


def counterexamples(report):
    edges = tuple(product(range(4), range(4, 8)))
    generators = ((1, 0, 2, 3), (0, 1, 3, 2))
    flips = inner_moves(2, 4, edges, generators)
    totals = [0, 0, 0]
    x0 = x1 = 0
    for x in range(1 << len(edges)):
        k = x.bit_count()
        if k > 4 or all(f(x) == x for f in flips):
            continue
        degree = Counter(v for j, e in enumerate(edges) if x >> j & 1 for v in e)
        x0 += (-1) ** k * (k < 4)
        x1 += (-1) ** k * (k < 4 or sorted(degree.values()) == [1, 1, 1, 1, 4])
        if k < 2:
            totals[k] += (-1) ** k
        if k == 2:
            degree.update((0, 1, 4, 5))  # The two prescribed internal edges.
            # A simple graph with exactly four degree-two vertices and no
            # other nonisolated vertices is a four-cycle.
            if sorted(degree.values()) == [2] * 4:
                totals[2] += 1
    assert (x0, x1) == (-456, -448) and totals == [0, -16, 2]
    report.append(f"Empty interiors: X0={x0} X1={x1}. With interiors: "
                  f"signed layers={totals} delta={sum(totals)}")
    all_sum, fixed_sum = 0, 0
    for x in range(1 << 12):
        if x.bit_count() <= 4:
            all_sum += (-1) ** x.bit_count()
            if all((x >> (4 * i)) & 15 in (0, 15) for i in range(3)):
                fixed_sum += (-1) ** x.bit_count()
    assert (all_sum, fixed_sum) == (330, 4)
    report.append(f"Even quotient: all={all_sum} fixed={fixed_sum} delta={all_sum-fixed_sum}")


def parts(n, lo=1):
    if n == 0:
        yield ()
    for a in range(lo, n + 1):
        for rest in parts(n - a, a):
            yield (a,) + rest


def subset_counts(sizes):
    """Multiply (1 + x^d) over all d, with repeated sizes retained."""
    coeff = [1]
    for d in sizes:
        coeff += [0] * d
        for i in range(len(coeff) - 1, d - 1, -1):
            coeff[i] += coeff[i - d]
    return coeff


def power_sums(poly):
    """Newton's recurrence, taking coefficients from the leading end."""
    assert poly[-1] == 1
    sums = [len(poly) - 1]
    for j in range(1, len(poly)):
        sums.append(-j * poly[-j - 1] -
                    sum(poly[-1-i] * sums[j-i] for i in range(1, j)))
    return sums


def arithmetic(report):
    count = prefixes = 0
    for p in (2, 3, 5):
        for h in product(range(4), repeat=4):
            if not any(h[1:]):
                continue
            sizes = [p ** j for j, c in enumerate(h) for _ in range(c)]
            H = sum(sizes)
            F = subset_counts(sizes)
            roots = power_sums(F)
            v, first = min((val(h[j], p), j) for j in range(1, len(h)))
            differences = []
            partial = inf
            running = inf
            for n in range(1, H + 1):
                D = H * (-1) ** n - roots[n]
                r = val(n, p)
                formula = (-1) ** n * sum(p ** j * h[j] for j in range(r+1, len(h)))
                if p == 2 and 0 < r < len(h):
                    formula += 2 ** (r+1) * h[r]
                assert D == formula
                partial = min(partial, val(D, p) - r)
                diff = val(comb(H, n) - F[n], p)
                running = min(running, diff)
                assert partial == running
                differences.append((diff, n))
            assert min(differences) == (1 + v, p ** (first-1))
            prefixes += H
            count += 1
    report.append(f"Coefficient lemma: {count} multiplicity vectors, {prefixes} Newton prefixes")


def data_for_blocks(m, sizes):
    rect = [i * j for i, j in product(sizes, repeat=2)] * comb(m, 2)
    fixed = subset_counts(rect)
    M = sum(rect)
    assert M == comb(m, 2) * sum(sizes) ** 2
    return prefix([comb(M, i) - x for i, x in enumerate(fixed)])


def check_threshold_and_witnesses(m, sizes, p, totals):
    i, g, t = predicted(m, sizes, p)
    assert i <= g <= t
    t_min, pos = min((val(x, p), j) for j, x in enumerate(totals))
    assert t_min == t
    if not 0 < t < inf:
        return
    # Count rectangles individually and find the first least-divisible multiplicity.
    mult = Counter(power_index(x * y, p) for x, y in product(sizes, repeat=2))
    v, first = min((val(comb(m, 2) * c, p), d) for d, c in mult.items() if d)
    assert v + 1 == t and pos == p ** (first - 1)
    q = sum(sizes)
    fixed_sides = subset_counts(sizes)
    diff_val, r = min((val(comb(q, j) - fixed_sides[j], p), j) for j in range(1, q))
    multiplicities = Counter(power_index(size, p) for size in sizes)
    e, j0 = min((val(c, p), j) for j, c in multiplicities.items() if j)
    assert (diff_val, r) == (1 + e, p ** (j0 - 1))
    blocks = []
    start = 0
    for size in sizes:
        blocks.append(set(range(start, start + size)))
        start += size
    fixed = sum(all(not side & block or block <= side for block in blocks)
                for side in map(set, combinations(range(q), r)))
    assert fixed == fixed_sides[r]
    k = r * (m - 1) * q
    delta0 = totals[k - 1]
    delta1 = delta0 + (-1) ** k * m * (comb(q, r) - fixed_sides[r])
    assert val(delta1 - delta0, p) == val(m, p) + diff_val
    assert min(val(delta1, p), t) == g
    if t > g:
        assert val(delta1, p) == g
    # Explicit class-I weights on just one orbit of size Q in each block.
    Q = max(sizes)
    if p == 2 and m % 2 == 0:
        witness = comb(comb(m, 2) * Q ** 2, Q ** 2 // 2)
    else:
        witness = m * comb(Q, Q // p)
    assert val(witness, p) == i


def threshold_checks(report):
    count = 0
    for q in range(1, 9):
        for sizes in parts(q):
            for m in (2, 3, 4):
                totals = data_for_blocks(m, sizes)
                for p in (2, 3, 5, 7):
                    check_threshold_and_witnesses(m, sizes, p, totals)
                    count += 1
    extra = [(3, (3, 3, 3), 3), (4, (3, 3, 3), 3), (2, (1, 1, 1, 1, 4, 4, 4, 4), 2),
             (3, (1, 1, 2, 2, 4, 4), 2), (5, (5,), 5), (8, (2,), 2), (9, (3,), 3)]
    for m, sizes, p in extra:
        check_threshold_and_witnesses(m, sizes, p, data_for_blocks(m, sizes))
    assert count == 792
    report.append(f"All thresholds and witness counts: {count} partition cases + {len(extra)} additional")
    triple = predicted(3, (2, 2), 2)
    totals = data_for_blocks(3, (2, 2))
    witnesses = comb(3, 2) * 2, totals[7] + 12, totals[2]
    assert witnesses == (6, -62891500, 1080)
    assert triple == tuple(val(x, 2) for x in witnesses) == (1, 2, 3)
    report.append(f"Twelve vertices: exponents={triple}, differences={witnesses}")


def degrees(report):
    # Direct Pascal sums by the recurrence for adding a variable.
    count = 0
    for N in range(1, 81):
        coefficients = []
        for L in range(1, N + 1):
            values = [int(j < L) for j in range(N + 1)]
            c = []
            while values:
                c.append(values[0])
                values = [b - a for a, b in zip(values, values[1:])]
            assert c == [1] + [0] * (L - 1) + [
                (-1) ** (t + L - 1) * comb(t - 1, L - 1) for t in range(L, N + 1)]
            coefficients.append(c)
        for p in (2, 3, 5, 7):
            scale = 1
            while p * scale <= N:
                scale *= p
            L = N // scale * scale
            for k in range(1, 9):
                unit = max(1, scale // p ** (k - 1))
                target = N // unit * unit
                by_threshold = [max(t for t, a in enumerate(c) if a % p ** k)
                                for c in coefficients]
                assert min(by_threshold) == by_threshold[L-1] == target
                count += 1
    report.append(f"Symmetric threshold minima: {count} triples (N,p,k), all cutoffs tested")
    for q in (1, 2, 4, 8, 16):
        N, L = comb(4*q, 2), 4*q*q
        degree = [max(t for t in range(L, N+1) if comb(t-1, L-1) % mod)
                  for mod in (2, 4)]
        assert degree == [4*q*q, 6*q*q] and comb(6*q*q-1, L-1) % 4 == 2
        report.append(f"n={4*q} cutoff={L} degree_mod_2={degree[0]} degree_mod_4={degree[1]}")


def transfer(report):
    """Compare both integer expressions in Section 7 and the fixed sum."""
    count = 0
    for d in range(4):
        q = 2 ** d
        M = 6 * q * q
        for L in range(1, comb(4*q, 2) + 1):
            interiors = [2*q * (2 ** i - 1) for i in range(d+1)]
            a = max(size for size in interiors if size < L)
            assert a < L <= a + M
            restricted = (-1) ** (M + L - a - 1) * comb(M-1, L-a-1)
            original = sum(comb(a, j) * (-1) ** (M+j+L-1) * comb(M+j-1, L-1)
                           for j in range(a+1) if M + j >= L)
            fixed = sum((-1) ** (M - h*q*q) * comb(6, h) for h in range(7)
                        if a + h*q*q < L)
            assert restricted == original
            assert original % 4 == fixed % 4 != 0
            count += 1
    report.append(f"Four-block restriction and transfer: {count} thresholds at n=4,8,16,32")
    q = 5
    L = 5*q*q
    degree = max(t for t in range(L, comb(4*q, 2)+1) if comb(t-1, L-1) % 5)
    assert degree == L < 6*q*q
    report.append(f"Other characteristic: n=20 degree_mod_5={degree}")


def main():
    if not __debug__:
        raise SystemExit("Run without optimization so assertions are enabled.")
    if sys.argv[1:] not in ([], ["--check"]):
        raise SystemExit("Usage: python -I -B verify.py [--check]")
    report = []
    for test in (exhaustive, binary_stabilizers, arithmetic, threshold_checks,
                 four_vertices, counterexamples, degrees, transfer):
        test(report)
    report.append("PASS")
    if sys.argv[1:]:
        expected = Path(__file__).with_name("expected.txt").read_text(encoding="utf-8")
        if report != expected.splitlines():
            raise SystemExit("Output differs from expected.txt")
    print("\n".join(report))


if __name__ == "__main__":
    main()
