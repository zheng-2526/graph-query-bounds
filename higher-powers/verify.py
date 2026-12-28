"""Exact checks for the eight-vertex completion laws. Run python -I -B verify.py."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Assertions are required.")

# Edge bits run from 01 (least significant) to 67 in lexicographic order.
EDGES = tuple(combinations(range(8), 2))
BIT = [[0] * 8 for _ in range(8)]
for j, (a, b) in enumerate(EDGES):
    BIT[a][b] = BIT[b][a] = 1 << j

# The two lists in Section 3. The last three masks in the first list are odd.
MASK64 = """
00d7773 00d75eb 0016755 004abbb 000aa4d 00489bb 0006d1f
0006539 00065af 00026ae 00026af 0004527 000652f
"""
MASK128 = """
006af3f 0cab9ec 00d7773 00d75eb 00f5d3e 0016755 004abbb 004f9bf
000aa4d 00489bb 004a8dd 004abf3 0006d1f 0006539 00065af 00026ae
"""

# Input data for the example only. These are the 171 maximal graph types
# in eight-vertices/maxima.txt at 94666e99ba19050402508ee5eb700c88ea9739e5
# of zheng-2526/graph-query-bounds (the reference [1] in the paper).
MAXIMA = """
b168211 78488c4 b164411 f046421 b622421 ba22411 a9610d0 d268821 ee07005
b719009 7968085 f1a4809 f922211 ec2310c f12830c e155250 b730211 f822314
6963250 d714811 b70c841 ec93041 f264421 cde1003 ee61003 f206330 e555041
fc22105 d999041 ae22198 fe02103 d264c30 eda1003 ae69041 7d110c4 df80083
b659424 ee3110c 7959250 f299228 78d5460 f560886 f8e0886 dd18544 f63090c
dd99005 fab0109 f748803 f2b0628 fab0409 f171118 ff20103 f6068a4 ea70518
fcd1003 dc930c4 f8c28c2 d5590c4 9e99424 f8b110c 7b0e841 deb0421 6e71844
baa8c48 b730c48 7671824 baa9818 d558c44 d718c0c f523128 f730809 fb19011
b730a50 f330a18 fb30211 9f19414 e8f1148 dab0c18 f0d4c48 7e31124 d758421
fd23005 7af1021 beb1011 f9a8841 f268928 fb25011 f8f0211 fe23005 aea9848
d730a30 dfa1003 2de10c3 7b30a50 7f31041 fb19041 7f30841 b731818 fb30411
ff82203 ff91003 df98841 7f31814 fb06518 fcb0944 d779041 fb31860 d26ba70
fea9860 dfa9830 faf1860 fe6a9a0 d7dd881 ff78181 9ff9c10 fb79640 ffa98c0
ffa32c0 7ff18c0 fef18c0 ffb18c0 fff10a0 7fb9860 dfb9c20 dfb9c40 7ff1860
eef7c01 fb787c0 dff8cc0 ffb3a10 d77be40 ffb8381 ff974c0 ffb9a10 fbed8c0
ffe4cc0 ffb83c0 effd240 ffb7440 fff9840 fff90c0 fbfc640 fff82c0 ffb7420
ff7a640 ffb9340 fffc840 fffc084 fffd040 9fb9c70 fff8380 dfbbe00 fffd100
fffc180 ffafa20 ffb7604 fff9284 fff3620 ffb9388 ffb7c01 fbfd604 fff9a02
fff9888 fff9302 cffde40 ff9f340 fbfdc08 fffd804 fff9c02 fbfde00 fffdc00
"""


def indices(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask -= low


def canonical(g, n=8):
    """Least mask under orderings sorted by a vertex invariant, and multiplicity."""
    edges = [EDGES[j] for j in indices(g)]
    nbr = [[] for _ in range(n)]
    for a, b in edges:
        nbr[a].append(b)
        nbr[b].append(a)
    cells = {}
    for i in range(n):
        sig = tuple(sorted(len(nbr[j]) for j in nbr[i]))
        cells.setdefault(sig, []).append(i)
    best, aut = 1 << 28, 0
    pos = [0] * n
    for blocks in product(*(permutations(cells[s]) for s in sorted(cells))):
        for new, old in enumerate(sum(blocks, ())):
            pos[old] = new
        value = sum(BIT[pos[a]][pos[b]] for a, b in edges)
        if value < best:
            best, aut = value, 1
        elif value == best:
            aut += 1
    return best, aut


def atlas():
    """Adjoin one vertex with each possible neighbourhood, then deduplicate."""
    graphs = {0: 1}
    sizes = []
    for n in range(1, 9):
        stars = [sum(BIT[i][n-1] for i in indices(u)) for u in range(1 << (n-1))]
        grown = {}
        for g in graphs:
            for star in stars:
                h, aut = canonical(g | star, n)
                assert grown.setdefault(h, aut) == aut
        graphs = grown
        counts = Counter()
        for h, aut in graphs.items():
            assert factorial(n) % aut == 0
            counts[h.bit_count()] += factorial(n) // aut
        pairs = comb(n, 2)
        assert all(counts[i] == comb(pairs, i) for i in range(pairs + 1))
        sizes.append(len(graphs))
    print("Types on 1 to 8 vertices", sizes)
    assert sizes == [1, 2, 4, 11, 34, 156, 1044, 12346]
    return graphs


def counts(g):
    """Classify triples of edges by pairwise intersections and a common vertex."""
    ends = [(1 << i) | (1 << j) for i, j in (EDGES[k] for k in indices(g))]
    m = len(ends)
    b = sum(bool(x & y) for x, y in combinations(ends, 2))
    h = [0] * 5
    for x, y, z in combinations(ends, 3):
        k = bool(x & y) + bool(y & z) + bool(z & x)
        h[4 if x & y & z else k] += 1
    w, u, p, t, s = h
    assert (m-2)*b == 3*(s+t) + 2*p + u
    assert w + u + p + s + t == comb(m, 3)
    return u, b, s, t, p, m, comb(m, 3), comb(m, 2)


def column(g):
    return tuple((-1)**g.bit_count() * x for x in counts(g))


def moduli(k):
    return tuple(1 << max(k-v, 0) for v in (3, 4, 4, 4, 4, 5, 5, 6))


def add(x, y, mod):
    return tuple((a+b) % q for a, b, q in zip(x, y, mod))


def project(x):
    u, b, s, t, p, m, r, c = x
    return (m + 2*c) % 4, r % 4, (u+s+t) % 2


def keys(text):
    return [canonical(int(token, 16))[0] for token in text.split()]


def check_list(k, text, cols):
    mod = moduli(k)
    rows = keys(text)
    assert len(rows) == len(set(rows)) == {6: 13, 7: 16}[k]
    assert set(rows) <= cols.keys()
    if k == 7:
        assert all(g.bit_count() % 2 == 0 for g in rows)
    span = {(0,)*8: 0}
    doubles, parity = [], []
    for j, g in enumerate(rows):
        v = add((0,)*8, cols[g], mod)
        u, b, s, t, p, m, r, c = v
        if k == 7:
            assert project(v) == (0, 0, 0)
            coords = ((u+s+t)//2 % 4, b, s, u, p, c)
        else:
            coords = v[:-1]
        parity.append(sum((a % 2) << i for i, a in enumerate(coords)))
        assert v not in span and add(v, v, mod) in span
        doubles.append(f"{span[add(v, v, mod)]:04x}")
        other = {add(z, v, mod): i + (1 << j) for z, i in span.items()}
        assert span.keys().isdisjoint(other)
        span.update(other)
        assert len(span) == 1 << (j+1)
    basis = {6: [2, 4, 6, 10, 11, 12, 13], 7: [1, 4, 7, 10, 14, 16]}[k]
    generated = {0}
    for j in basis:
        generated |= {x ^ parity[j-1] for x in generated}
    assert len(generated) == 1 << len(basis)
    if k == 6:
        assert len(span) == prod(mod) == 8192
        hist = Counter()
        for u, b, s, t, p, m, r, c in span:
            hist[27 if m else 26 if b or c else 25 if u or s or t or p or r else 24] += 1
        assert [hist[j] for j in range(24, 28)] == [1, 1023, 3072, 4096]
        print("d64 weights out of 8192", [hist[j] for j in range(24, 28)])
    else:
        assert len(span) * 32 == prod(mod) == 1 << 21
        assert all(project(z) == (0, 0, 0) for z in span)
    print("Modulus", 1 << k, "distinct subset sums", len(span))
    print("Doubles expressed on earlier columns", *doubles)


def example(graphs, cols):
    """Rebuild the decreasing example by deleting edges up to isomorphism."""
    stack = keys(MAXIMA)
    assert len(stack) == len(set(stack)) == 171
    accepted = set(stack)
    while stack:
        g = stack.pop()
        for j in indices(g):
            h = canonical(g ^ (1 << j))[0]
            if h not in accepted:
                accepted.add(h)
                stack.append(h)
    assert len(accepted) == 5056
    # Check all high moments and one nonzero coefficient, using matchings.
    matchings = [sum(1 << j for j in sub) for sub in combinations(range(28), 4)
                 if len({i for j in sub for i in EDGES[j]}) == 8]
    assert len(matchings) == 105
    total, perfect = 0, 0
    high = [0]*9
    for g in accepted:
        weight = factorial(8) // graphs[g]
        total += weight
        signed = weight * (-1)**g.bit_count()
        high = [a + signed*b for a, b in zip(high, (*counts(g), 1))]
        perfect += signed * sum(not (g & h) for h in matchings)
    assert total == 102744608 and high == [0]*9 and perfect == -438 * 105
    subset = accepted & cols.keys()
    shift = tuple(sum(cols[g][j] for g in subset) for j in range(8))
    odd = [g for g in subset if g.bit_count() % 2]
    params = (len(odd), sum(g.bit_count() % 4 == 3 for g in odd),
              sum(cols[g][1] % 2 for g in odd))
    assert len(subset) == 1306 and params == (654, 344, 404)
    assert shift == (-371, -68, -37, -10, -179, -26, -676, -162)
    print("X24 types / rigid / (N,J,B)", len(accepted), len(subset), params)
    print("X24 labelled / matching coefficient", total, perfect // 105)
    print("X24 signed rigid sum", shift)
    print("X24 quotient shift", project(shift))
    assert project(shift) == (2, 0, 0)
    exchanges(graphs, accepted, matchings)
    return project(shift)



# Each exchange lists the types to remove and the types to insert.

TRADES = (
    ("00d52f1", "004f974 04d31e1"),
    ("04d3266", "00cf86a 04d1366"),
    ("00cf8e8 00d5569 04d3664", "004f8f4 00d5770 04d3866"),
)


def exchanges(graphs, accepted, matchings):
    """Check the common histogram and all eight choices of exchanges."""
    expected_orders = [(1, 2, 2), (1, 2, 2), (2, 1, 2, 2, 1, 2)]
    expected_sums = [(2, 44, 20, 4, 72), (2, 44, 20, 6, 68), (4, 86, 36, 8, 139)]
    pairs = [(keys(a), keys(b)) for a, b in TRADES]
    edited = [g for pair in pairs for side in pair for g in side]
    assert len(edited) == len(set(edited)) == 12
    for g in edited:
        assert g.bit_count() == 11
        assert all(canonical(g ^ (1 << j))[0] in accepted for j in indices(g))
        assert all(canonical(g | (1 << j))[0] not in accepted
                   for j in indices(g ^ ((1 << 28)-1)))
    for i, (out, ins) in enumerate(pairs):
        assert set(out) <= accepted and set(ins).isdisjoint(accepted)
        assert tuple(graphs[g] for g in out + ins) == expected_orders[i]
        for side in (out, ins):
            totals = [0]*5
            for g in side:
                u, b, s, t, p, m, r, c = counts(g)
                totals = [a + (2 // graphs[g])*x for a, x in zip(totals, (1, b, s, t, p))]
            assert tuple(totals) == expected_sums[i]
    print("Exchange weights (1,b,s,t,p) in units of 20160", expected_sums)

    # The first nine entries count present subgraphs before division by
    # orbit sizes. The tenth counts avoidance of a perfect matching.
    rows = {}
    for g in accepted | set(edited):
        u, b, s, t, p, m, r, c = counts(g)
        w = factorial(8) // graphs[g]
        signed = (-1)**m*w
        avoid = sum(not (g & h) for h in matchings)
        raw = (1, m, b, c-b, s, t, p, u, r-s-t-p-u, avoid)
        # Also check ordinary high coefficients using avoidance directly.
        U, B, S, T, P, M, R, C = counts(g ^ ((1 << 28)-1))
        direct = (1, -M, B, C-B, -S, -T, -P, -U, -R+S+T+P+U)
        rows[g] = (m, w, b % 2, tuple(signed*x for x in raw + direct))
    found = set()
    for mask in range(8):
        base = accepted.copy()
        for i, (out, ins) in enumerate(pairs):
            if mask >> i & 1:
                base.difference_update(out)
                base.update(ins)
        hist = [0]*29
        high = [0]*19
        n = j = b = 0
        for g in base:
            m, w, odd_b, row = rows[g]
            hist[m] += w
            high = [x+y for x, y in zip(high, row)]
            if graphs[g] == 1 and m % 2:
                n += 1
                j += int(m % 4 == 3)
                b += odd_b
        reference = ([comb(28, size) for size in range(11)] +
                     [19416180, 20674927, 16792384, 11864520, 6717536, 2204048, 253680] +
                     [0]*11)
        assert hist == reference and high[:9] == high[10:] == [0]*9
        a, e, f = (mask >> i & 1 for i in range(3))
        assert high[9] == 105 * (-438 + 384*a - 192*e + 192*f) != 0
        assert (n, j, b) == (654-a-e, 344-a-e, 404+f)
        sigma = (1, 0, -1, 0)[n % 4]
        tau = sigma * int(j % 2 == b % 2 == 0)
        found.add((sigma, tau))
        print("I,II,III", (a, e, f), "matching", high[9]//105, "N,J,B", (n, j, b),
              "sigma,tau", (sigma, tau))
    assert found == {(-1, -1), (-1, 0), (0, 0), (1, 0), (1, 1)}
    print("All eight bases: signed counts and ordinary coefficients above 24 vanish")
    print("Common labelled counts from 11 through 17", reference[11:18])
    print("Five distinct laws at the same labelled edge histogram")


Q = tuple(product(range(4), range(4), range(2)))


def quotient(cols):
    """Compute the distribution directly by 32-state integer addition."""
    odd = Counter()
    ways = {z: int(z == (0, 0, 0)) for z in Q}
    for g, x in cols.items():
        m = g.bit_count()
        if m % 2:
            j, c = (m//2) % 4, x[1] % 2
            odd[j, c] += 1
            assert project(x) == (3, -j % 4, c)
        else:
            assert project(x) == (0, 0, 0)
        a, b, c = project(x)
        ways = {(r, s, t): ways[r, s, t] + ways[(r-a) % 4, (s-b) % 4, (t-c) % 2]
                for r, s, t in Q}
    table = [[odd[j, c] for c in range(2)] for j in range(4)]
    assert table == [[135, 223]]*2 + [[223, 343]]*2
    print("Odd types by j and wedge parity", table)
    n = len(cols)
    assert sum(ways.values()) == 1 << n
    # Independent Fourier check using integer pairs for real and imaginary parts.
    active = []
    for a, b, c in Q:
        if (a, b, c) == (0, 0, 0):
            continue
        h = Counter((a*r + b*s + 2*c*t) % 4 for r, s, t in map(project, cols.values()))
        real, imag = 1, 0
        if h[2]:
            real = 0
        else:
            real <<= h[0]
            for sign in (1, -1):
                for _ in range(h[sign % 4]):
                    real, imag = real-sign*imag, imag+sign*real
        if (real, imag) != (0, 0):
            assert (real, imag) == (1 << (n-924), 0)
            active.append((a, b, c))
    assert active == list(product((1, 3), (0, 2), range(2)))
    print("Nontrivial frequencies with moment 2^-924", active)
    for (r, s, t), count in ways.items():
        sign = (1, 0, -1, 0)[r] * int(s % 2 == t == 0)
        assert count == (1 << (n-5)) + sign * (1 << (n-5-921))
    variation_twice = sum(abs(w - (1 << (n-5))) for w in ways.values())
    assert variation_twice == 1 << (n+1-925)
    print("Quotient counts relative to 2^3691: 2 high, 2 low, 28 equal")
    print("Total variation from uniformity: 2^-925")
    return ways


def cdf(ways, n, example_shift):
    """Count allowed targets per quotient value for each degree threshold."""
    # Enumerate (m, C2, C3, u+s+t mod 2). The other coordinates are free
    # up to wedge constraints, and every required parity has equal multiplicity.
    fibre = {degree: Counter() for degree in range(24, 28)}
    fibre[24][0, 0, 0] = 1
    for m, c, r, parity in product(range(4), range(2), range(4), range(2)):
        z = ((m+2*c) % 4, r, parity)
        base = 8*8**3  # u (one parity), s, t, p
        fibre[27][z] += base * 8  # all choices of b
        if m == 0:
            fibre[26][z] += base * 8
            if c == 0:
                fibre[25][z] += base  # b must vanish too
    assert all(fibre[27][z] == 1 << 16 for z in Q)
    for shift in Q:
        a, b, c = shift
        sign = (1, 0, -1, 0)[a]
        delta = sign * int(b % 2 == c == 0)
        predicted = [(1 << (n-21)) + delta * (1 << (n-21-921)),
                     (1 << (n-6)) + sign * (1 << (n-6-923)), 1 << (n-2), 1 << n]
        for d, count in enumerate(predicted, 24):
            mass = sum(mult * ways[add(y, shift, (4, 4, 2))] for y, mult in fibre[d].items())
            assert mass == count * (1 << 16)
        if shift == example_shift:
            assert delta == sign == -1
            assert predicted[0] == (1 << 3675) - (1 << 2754)
    print("Checked all 32 shifts and four d128 thresholds")
    print("X24 d128 CDF: 2^-21(1-2^-921), 2^-6(1-2^-923), 1/4, 1")


def main():
    graphs = atlas()
    cols = {g: column(g) for g, aut in graphs.items() if aut == 1}
    assert len(cols) == 3696
    print("Rigid types", len(cols))
    check_list(6, MASK64, cols)
    check_list(7, MASK128, cols)
    shift = example(graphs, cols)
    ways = quotient(cols)
    cdf(ways, len(cols), shift)
    print("PASS")


if __name__ == "__main__":
    main()
