"""Finite checks for The top coefficient of a graph property.

Use Python 3.10 or later, with assertions enabled. No external modules,
network access, floating point arithmetic or temporary files are needed.
"""
from collections import Counter
from itertools import combinations
import json
from math import comb, factorial, gcd, isqrt, lcm, perm
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "cases.json").read_text(encoding="utf-8"))
REPORT = []


def record(*args):
    REPORT.append(" ".join(map(str, args)))


def prime(n):
    if n == 2:
        return True
    return n > 2 and n % 2 == 1 and all(n % j for j in range(3, isqrt(n) + 1, 2))


def valuation(n, q):
    assert n >= 1 and q >= 2
    a = 0
    while n % q == 0:
        n //= q
        a += 1
    return a


def floor_log(x, p):
    lo, hi = 0, x.bit_length()
    while hi > lo + 1:
        m = (hi + lo) // 2
        if p**m <= x:
            lo = m
        else:
            hi = m
    assert p**lo <= x < p**(lo + 1)
    return lo


def core_count(m):
    return comb(comb((m - 1) // 2, 2) - 4, m - 3)


def start(p):
    s = 23
    while core_count(s) < p:
        s += 2
    return s


def disjoint_stars(p, h):
    """Count ordered-by-label centers, disjoint leaves and completions to b edges."""
    N, b = comb(p, 2), 2*p - 1
    assert 2*h <= p-2 and 2*h <= b
    completions = comb(N-2*h, b-2*h)
    count = N * comb(p-2, h) * comb(p-2-h, h) * completions
    # Independent count by assigning distinct labels to the two stars.
    assert 2 * factorial(h)**2 * count == perm(p, 2*h+2) * completions
    # Compare with the probability expression in Section 8.
    assert count * factorial(h)**2 * perm(N, 2*h) == (
        comb(N, b) * N * perm(p-2, 2*h) * perm(b, 2*h))
    return count


def star_endpoints():
    """Check all numerical endpoints in the uniform deficit estimate."""
    # h < 20 if and only if 2*p + 7 < 130.
    low = [p for p in range(53, 62) if prime(p)]
    assert 2*61 + 7 < 130 <= 2*62 + 7 and low == [53, 59, 61]
    for p in low:
        h = 2 * ((2*p+7)//13)
        assert h < 20
        num = 10**15 * 10 * disjoint_stars(p, h)
        den = 9 * comb(comb(p, 2), 2*p-1)
        if p == 53:
            assert 542 * den < num < 543 * den
        else:
            assert num < den
        record("Disjoint stars p, h, ceil(10^15 * (10/9) * eta_*)",
               p, h, (num+den-1)//den)
    # The factor inside the square decreases with ratio 20/(7h).
    h = 20
    assert 20 < 7*h
    assert 5 * 10**15 * (7*h * 20**h)**2 < 9 * (2 * 7**h * factorial(h))**2
    # The two ranges for the remaining terms start at 53 and above C_23.
    cutoff = 6 * 10**13
    assert core_count(23) > cutoff
    assert (53+1) * 10**14 < 2 * 53**13
    assert (cutoff+2) * 10**14 < 2 * cutoff**2
    assert 543 + 20 < 1000
    record("For h >= 20 the star term is below B/10^15.")
    record("The other two terms total less than 2*B/10^14. Deficit below B/10^12.")


def finite_bounds():
    primes = parameters = touching = 0
    pmin, pmax = DATA["prime_range"]
    for p in range(pmin, pmax + 1):
        if not prime(p):
            continue
        primes += 1
        s = start(p)
        D0 = (2 * p + 7) // 13
        h, m0 = 2 * D0, 4 * D0 - 3
        assert 13 * D0 - 7 <= 2 * p <= 13 * D0 + 5
        assert s == 23 < m0 < p <= 2 * m0 and 2 * p <= 7 * h
        assert (m0 - 2) // 2 + 1 <= h - 2 < h < p - m0 + 2
        assert 3 * m0 - 7 >= p and 4 * m0 - 4 - 2 * p >= 3
        N, b = comb(p, 2), 2 * p - 1
        B, M, d = comb(N, b), factorial(p), perm(p, s)
        U = comb(N - 1, b) - 3 * M // (2 * p)
        K = floor_log(B, p) - 34
        assert B > M * p**36 and 9 * B < 10 * U < 10 * B
        assert K >= (2 * p - 71) // 26
        last = comb(3 * p - 7, p - 3)
        assert last >= d
        assert (3*p-4)*(3*p-5)*(3*p-6)*(p-22) > (p-2)*(2*p-2)*(2*p-3)*(p+1)
        # Count a union bound for forbidden b-edge graphs without rounding.
        bad = p * comb(p - 1, h) * comb(N - h, b - h)
        assert 6 * bad < B and 10 * b < N - b + 1
        assert 6 * p * 11**h < h**h
        span = B - bad - (6 * p + d - 1) * M
        assert 2 * span > B and 2 * p**(K - 1) <= span // d + 1
        # The one-center estimate suffices for the span. The deficit uses both centers.
        stars = disjoint_stars(p, h)
        assert 4*p - 14*h - 1 < 0 and (p-2)*b < 4*N
        assert 10**15 * 10 * stars < (543 if h < 20 else 1) * 9 * B
        rest = (d-1)*M + d*p**(K-1)
        assert 10**14 * rest < 2 * B
        assert 10**12 * (10 * stars + 9 * rest) < 9 * B
        for k in range(1, (2 * p - 71) // 26 + 1):
            parameters += 1
            D = (2 * p - 5 - 4 * k) // 11
            r = comb(2 * D, 2)
            assert 8 <= D0 <= D and D >= 2 * k + 6
            assert 4 * D + 8 + 2 * k <= p
            assert 11 * D + 4 + 4 * k <= b
            touching += 11 * D + 4 + 4 * k == b
            assert comb(r, D + 2*k) > 2 * p**k * comb(r, D)
        if p == 53:
            assert (D0, m0, last // d, K) == (8, 29, 2782, 58)
            record("p=53: D0, switch order, floor(A_p/w), K_max", D0, m0, last // d, K)
    record("Finite primes, (p,k) pairs, boundary equalities", primes, parameters, touching)


def check_steps():
    p = DATA["start_transition_prime"]
    assert core_count(23) == 77535155627160
    assert prime(p) and all(not prime(n) for n in range(core_count(23)+1, p))
    assert start(p) == 25 and start(p-13) == 23
    end = DATA["last_odd_s_for_bound"]
    seq = [1]
    for v in range(1, 2 * end + 1):
        seq.append(lcm(seq[-1], v))
        assert seq[v] <= 4**v
        assert comb(v, v//2) % (seq[v] // seq[(v+1)//2]) == 0
    for m in range(23, end + 1):
        assert core_count(m+1) >= core_count(m) >= 2**(m-3)
        if m % 2:
            assert start(core_count(m)) == m
            assert start(core_count(m) + 1) == m + 2
    for s in range(35, end + 1, 2):
        a = factorial(s-1) * factorial(s-24) * seq[2*s] * seq[s-24]
        assert a < core_count(s-2)**7
        assert core_count(s-2) * 10**(s-5) >= s**(s-5)
        assert s**(5*s - 10) > 10**(7*s - 35) * 2**(4*s - 23)
    assert 4 * 35**5 > 16*10**7 and 44**5 > 16*10**7 and 10**21 > 2**67
    record("First prime beyond C_23, new s, largest tested odd s", p, start(p), end)


def edge(a, b):
    assert a != b
    return min(a, b), max(a, b)


def adjacency(n, edges):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        assert a != b and a not in adj[b]
        adj[a].add(b)
        adj[b].add(a)
    return adj


def quotient(n, edges):
    """Group vertices with identical open neighborhoods before counting isomorphisms."""
    adj = adjacency(n, edges)
    blocks = {}
    for v, neighbors in enumerate(adj):
        blocks.setdefault(frozenset(neighbors), []).append(v)
    index = {v: i for i, block in enumerate(blocks.values()) for v in block}
    reduced = [{index[w] for w in neighbors} for neighbors in blocks]
    sizes = [len(group) for group in blocks.values()]
    return reduced, sizes


def count_isos(n, left, right, transitive=False):
    # Joint color refinement and individualization on the two quotients.
    ga, sa = quotient(n, left)
    gb, sb = quotient(n, right)
    if sorted(sa) != sorted(sb):
        return 0
    # A prescribed image of 0 distinguishes its color class.
    ca, cb = sa.copy(), sb.copy()
    if transitive:
        assert all(m == 1 for m in sa)
        ca[0] = cb[0] = -1

    def visit(ca, cb):
        while True:
            ids = {}

            def refine(g, colors):
                out = []
                for v, nbrs in enumerate(g):
                    key = colors[v], tuple(sorted(colors[w] for w in nbrs))
                    out.append(ids.setdefault(key, len(ids)))
                return out

            a, b = refine(ga, ca), refine(gb, cb)
            if Counter(a) != Counter(b):
                return 0
            stable = len(set(ca)) == len(ids)
            ca, cb = a, b
            if stable:
                break
        if len(ids) == len(ca):
            # Verify the unique possible mapping directly.
            f = [cb.index(c) for c in ca]
            return int(all({f[x] for x in ga[v]} == gb[f[v]] for v in range(len(ga))))
        _, color = min((n, c) for c, n in Counter(ca).items() if n > 1)
        v = ca.index(color)
        new_a = ca.copy()
        new_a[v] = -1
        count = 0
        for w, c in enumerate(cb):
            if c == color:
                new_b = cb.copy()
                new_b[w] = -1
                count += visit(new_a, new_b)
        return count

    number = visit(ca, cb)
    for size in sa:
        number *= factorial(size)
    return number * (n if transitive else 1)


def shifted(items, shift):
    return items[shift:] + items[:shift]


def rigid_graph(p, m, small, shift):
    # In even order the additional endpoint is vertex 0.
    off = 1 - m % 2
    j = (m - 1) // 2
    w = [off + 2*i + 1 for i in range(j)]
    if small:
        pool = set(combinations(w, 2))
        need = m
    else:
        assert m % 2 == 1 and j >= 14
        pool = {edge(w[i], w[(i+d) % j]) for i in range(j) for d in range(1, 7)}
        assert len(pool) == 6*j
        need = 2*p - m
    must = {edge(w[0], w[i]) for i in (1, 2, 3)}
    ban = {edge(w[-2], w[-1])}
    assert must | ban <= pool
    choices = shifted(sorted(pool - must - ban), shift)
    assert len(choices) >= need - 3
    edges = {(i, i+1) for i in range(m-1)} | must | set(choices[:need-3])
    if small:
        edges |= {(u, v) for u in (0, m-1) for v in range(m, p)}
    assert len(edges) == 2*p - 1
    return edges


def core_graphs():
    tested = 0
    for p in DATA["full_core_checks"]:
        s = start(p)
        h = 2 * ((2*p+7)//13)
        m0 = 2*h - 3
        Z = 0
        for m in [*range(s, m0), *range(m0, p+1, 2)]:
            small = m < m0
            normalized = perm(p-s, m-s)
            count = core_count(m) if small else comb(3*m - 7, 2*p - m - 3)
            assert normalized <= Z+1 and count >= (p if small else p*p)
            Z += normalized * count
            pair = [rigid_graph(p, m, small, shift) for shift in (0, 1)]
            for graph in pair:
                adj = adjacency(p, graph)
                assert max(map(len, adj)) >= 5
                if not small:
                    assert max(map(len, adj)) <= 14
                for nbrs in adj:
                    if len(nbrs) >= h:
                        assert all(not nbrs.intersection(adj[x]) for x in nbrs)
                assert count_isos(p, graph, graph) == factorial(p-m)
                tested += 1
            assert count_isos(p, *pair) == 0
        assert Z >= factorial(p)
    record("Rigid graphs with exact automorphism counts", tested)


def circulants(p):
    def unsigned(a):
        return min(a % p, (-a) % p)

    half = (p - 1) // 2
    reps = []
    for pair in combinations(range(1, half+1), 2):
        orbit = {tuple(sorted(unsigned(t*d) for d in pair)) for t in range(1, half+1)}
        if min(orbit) == pair and len(orbit) == half:
            reps.append({edge(i, (i+d) % p) for i in range(p) for d in pair})
    return reps


def check_circulants():
    total = comparisons = 0
    for q in DATA["circulant_orders"]:
        reps = circulants(q)
        assert prime(q) and len(reps) == (q-3)//4
        total += len(reps)
        for i, graph in enumerate(reps):
            assert {len(nb) for nb in adjacency(q, graph)} == {4}
            assert count_isos(q, graph, graph, True) == 2*q
            for other in reps[:i]:
                comparisons += 1
                assert count_isos(q, graph, other, True) == 0
    record("Full circulant types, different-type comparisons", total, comparisons)


def marked(p, k, pattern, shift, mask):
    D = (2*p - 5 - 4*k)//11
    P = list(range(2*D))
    W = list(range(2*D, 4*D))
    a, b, c = 4*D, 4*D+1, 4*D+2
    G = {edge(a, i) for i in P} | {edge(b, i) for i in W}
    path = [x for pair in zip(P, W) for x in pair]
    G |= set(edge(u,v) for u,v in zip(path, path[1:]))
    G |= {(c, i) for i in range(c+1, c+6+2*k)}
    G |= set(shifted(list(combinations(W, 2)), shift)[:D+2*k])
    G |= {edge(c, W[2*i + ((mask >> i) & 1)]) for i in range(D)}
    G |= {edge(*e) for i, e in enumerate(pattern) if mask & (1 << i)}
    adj = adjacency(p, G)
    assert len(G) == 10*D + 4 + 4*k + mask.bit_count()
    assert len(G) <= 2*p - 1
    assert adj[a] == set(P) and adj[b] == set(W) and adj[a].isdisjoint(adj[b])
    assert 2*D >= 2*((2*p+7)//13) and any(adj[b] & adj[j] for j in adj[b])
    assert sorted(map(len, adj))[-3:] == [D+5+2*k, 2*D, 2*D]
    return G


def has_embedding(n, left, right):
    """Search for an ordinary spanning embedding, ignoring source isolates."""
    if len(left) > len(right):
        return False
    ga, gb = adjacency(n, left), adjacency(n, right)
    todo = {i for i in range(n) if ga[i]}
    free = {i for i in range(n) if gb[i]}
    # Degree and sorted neighbor degree bounds are necessary for an embedding.
    da = [sorted((len(ga[x]) for x in vs), reverse=True) for vs in ga]
    db = [sorted((len(gb[x]) for x in vs), reverse=True) for vs in gb]
    dom = {i: {j for j in free if len(da[i]) <= len(db[j])
               and all(x <= y for x,y in zip(da[i], db[j]))} for i in todo}

    def visit(dom):
        if not dom:
            return True
        v = min(dom, key=lambda x: (len(dom[x]), -len(ga[x])))
        for w in dom[v]:
            updated = {}
            for x in dom:
                if v == x:
                    continue
                choices = dom[x] - {w}
                if x in ga[v]:
                    choices &= gb[w]
                if not choices:
                    break
                updated[x] = choices
            else:
                if visit(updated):
                    return True
        return False

    return visit(dom)


def shape(masks):
    # On at most three edges the support size and the star test separate types.
    if not masks:
        return (0, 0, False)
    union, intersection = 0, masks[0]
    for x in masks:
        union |= x
        intersection &= x
    return (len(masks), union.bit_count(), bool(intersection))


def edge_masks(edges):
    return [(1 << u) | (1 << v) for u, v in sorted(edges)]


def check_marks():
    templates = DATA["templates"]
    assert Counter(map(len, templates)) == {1:1, 2:2, 3:5}
    assert len({shape(edge_masks(F)) for F in templates}) == len(templates)
    subgraphs = graphs = 0
    by_rank = Counter()
    small = []
    for index, pattern in enumerate(templates):
        t = len(pattern)
        for copy in (0, 1):
            deltas = Counter()
            for I in range(1 << t):
                G = marked(53, 1, pattern, index * 2 + copy, I)
                if t <= 2:
                    small.append(G)
                assert count_isos(53, G, G) == factorial(7)*factorial(11)
                graphs += 1
                by_rank[t] += 1
                edges = edge_masks(G)
                sign = (-1)**len(G)
                for r in range(t + 1):
                    for chosen in combinations(edges, r):
                        deltas[shape(chosen)] += sign
                    subgraphs += comb(len(G), r)
            actual = {key: n for key, n in deltas.items() if n}
            assert actual == {shape(edge_masks(pattern)): (-1)**t}
    assert by_rank == {1: 4, 2: 16, 3: 80}
    for i, left in enumerate(small):
        for j, right in enumerate(small):
            assert has_embedding(53, left, right) == (i == j)
    record("p=53 marked graphs, edge subsets, ordered embedding tests",
           graphs, subgraphs, len(small)**2)
    for p, k in DATA["mark_examples"]:
        D = (2*p-5-4*k)//11
        pattern = [(2*i, 2*i+1) for i in range(D)]
        G = marked(p, k, pattern, 13, (1 << D)-1)
        assert count_isos(p, G, G) == factorial(5+2*k)*factorial(p-4*D-8-2*k)
        if p == 109:
            assert (k, D, len(G)) == (1, 19, 217)
        record("Full switch example p, k, D, edges", p, k, D, len(G))


def modular_coverage(weights, modulus):
    """Use one bit per residue and a cyclic shift per object."""
    cap = (1 << modulus) - 1
    reach = 1
    for item in weights:
        jump = item % modulus
        reach |= ((reach << jump) & cap) | (reach >> (modulus - jump))
    return reach.bit_count()


def count_component_aut(n, edges):
    """Find connected components, group isomorphic ones and use the product rule."""
    g = adjacency(n, edges)
    unseen, types = set(range(n)), []
    while unseen:
        todo = [min(unseen)]
        component = set()
        while todo:
            v = todo.pop()
            if v in component:
                continue
            component.add(v)
            todo.extend(g[v] - component)
        unseen -= component
        order = len(component)
        index = {v: i for i, v in enumerate(sorted(component))}
        sub = {edge(index[x], index[y]) for x in component for y in g[x]}
        for rec in types:
            if rec[0] == order and count_isos(order, sub, rec[1]):
                rec[2] += 1
                break
        else:
            types.append([order, sub, 1])
    ans = 1
    for m, sub, count in types:
        ans *= factorial(count) * count_isos(m, sub, sub)**count
    return ans


def auxiliary():
    # Here s is a supplied odd order. These are local tests of Section 6.
    shared = {}
    for p, s, q, r in DATA["auxiliary_examples_p_s_q_r"]:
        assert prime(p) and prime(q) and q >= 11 and q != p
        assert 23 <= r < s < p and s % 2
        a = valuation(p-r, q)
        n, u = q**a, q**(a-1)
        t = p-r-n
        beta = valuation(factorial(s-r-1), q)
        assert n >= 2*s and (not beta or a >= beta+3)
        assert t == 0 or t >= n
        assert r + t + u*q == p and 2*r - 1 + 2*t + 2*u*q == 2*p - 1
        assert core_count(r) * ((q-3)//4) >= q-1
        w = perm(p, s)
        g0, remainder = divmod(factorial(p), factorial(t) * (2*q)**u * factorial(u))
        modulus = q**(a + beta)
        scale = w // modulus
        assert remainder == 0 and w // gcd(g0, w) == modulus
        residues = [g0 % w] * (q-1)
        for i in range(1, u):
            residue = (g0 % w) * comb(u, i) % w
            assert w // gcd(residue, w) == q**(beta + 1 + valuation(i, q))
            assert residue % scale == 0
            residues.append(residue)
        assert len(residues) == u + q - 2
        assert modular_coverage((x // scale for x in residues), modulus) == modulus
        record("Auxiliary p, s, q, r, a, beta, covered", p, s, q, r, a, beta, modulus)
        if q != 11:
            shared.setdefault((w, r), []).extend(residues)
        if p in (149, 269):
            # Reconstruct the exceptional component, independently of its copies.
            core = rigid_graph(r + t, r, True, 0)
            assert count_isos(r + t, core, core) == factorial(t)
            qgraphs = circulants(q)
            for i in (0, 1, u//2, u-1):
                edges = set(core)
                for j in range(u):
                    offset = r + t + q*j
                    edges |= {(x+offset, y+offset) for x,y in qgraphs[int(j < i)]}
                assert len(edges) == 2*p-1 and all(adjacency(p, edges))
                assert count_component_aut(p, edges) == factorial(t)*(2*q)**u*factorial(i)*factorial(u-i)
    for (w, r), residues in shared.items():
        d = gcd(w, *residues)
        assert w // d == 67 * 149
        assert modular_coverage((x // d for x in residues), w // d) == w // d
        record("Two primes sharing r, combined coverage", r, w // d)


def blocks():
    tests = 0
    for d in DATA["block_differences"]:
        # Small abstract weights for Lemma 8, independent of the graph tests.
        assert prime(d)
        w, M = 3*d, 6*d
        third = [d, 2*d]
        L = len(third)
        Z = (L + 1)*M
        assert modular_coverage(third, w) == 3
        for seed in range(1, 21):
            rest = [1 + (i*i + i*seed + 7*seed) % M for i in range(8*d + seed)]
            all_weights = [w] * Z + third + rest
            reach = 1
            for val in all_weights:
                reach |= reach << val
            first, last = L*M, w*Z
            assert (last-first) // d >= M
            while len(rest) >= d:
                prefix = {0: 0}
                r = 0
                for j in range(1, d+1):
                    r = (r + rest[j-1]) % d
                    if r in prefix:
                        i = prefix[r]
                        step = sum(rest[i:j])
                        assert d <= step <= d*M and step % d == 0
                        last += step
                        rest = rest[:i] + rest[j:]
                        break
                    prefix[r] = j
                else:
                    raise AssertionError("no zero-sum block")
            assert last-first >= sum(all_weights) - (2*L+d-1)*M
            assert all((reach >> x) & 1 for x in range(first, last+1, d))
            for K in range(1, 4):
                modulus, T0 = d**K, 10*M
                for target in range(0, modulus, d):
                    # d is prime in this test. Compare the largest solution with enumeration.
                    valid = [x for x in range(first, last+1, d)
                             if (T0-x-target) % modulus == 0]
                    best = last - ((last-T0+target) % modulus)
                    assert len(valid) >= 2 and best == max(valid)
                    assert last-best < d * d**(K-1)
                    tests += 1
    record("Congruences checked on independently enumerated block sums", tests)


def main():
    if sys.argv[1:] not in ([], ["--check"]):
        raise SystemExit("Usage: python -I -B verify.py [--check]")
    finite_bounds()
    check_steps()
    core_graphs()
    check_circulants()
    check_marks()
    auxiliary()
    blocks()
    star_endpoints()
    record("All checks passed.")
    output = "\n".join(REPORT) + "\n"
    if "--check" in sys.argv:
        expected = (HERE / "expected.txt").read_text(encoding="utf-8")
        if output != expected:
            raise SystemExit("Results differ from expected.txt\n" + output)
    sys.stdout.write(output)


if __name__ == "__main__":
    main()
