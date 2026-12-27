"""One moving triple. Rank of a marked inclusion on reduced homology over F_3."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations

from ten import B16, G12, W, bits, connected, neighbors, unions

# A 21-bit mask labels a graph on the seven fixed vertices.
EDGES = tuple(combinations(range(7), 2))
BIT = {e: 1 << k for k, e in enumerate(EDGES)}
NG = 1 << 21
ALL_GRAPHS = (1 << NG) - 1
# ZERO[i] has bit q set iff the i-th edge of graph q is absent.
ZERO = [ALL_GRAPHS // ((1 << (1 << i)) + 1) for i in range(21)]


def image(p, edges):
    return sum(BIT[tuple(sorted((p[i], p[j])))] for i, j in edges)


def pairs(g):
    return [EDGES[i] for i in bits(g)]


def downward(raw, a):
    """Close under permutations preserving the first a vertices, then deletion."""
    tops = []
    for g in sorted(raw, key=int.bit_count, reverse=True):
        if not any(g & ~h == 0 for h in tops):
            tops.append(g)
    code = bytearray(NG // 8)
    for g in tops:
        edges = pairs(g)
        for p in permutations(range(a)):
            for q in permutations(range(a, 7)):
                h = image(p + q, edges)
                code[h >> 3] |= 1 << (h & 7)
    family = int.from_bytes(code, "little")
    for i, mask in enumerate(ZERO):
        family |= (family >> (1 << i)) & mask
    return family


@cache
def connected_after_stars(a):
    """With a>0 the first a singletons lie in the moving triple's component."""
    good = ALL_GRAPHS
    for s in range(1, 1 << (7 - a)):
        subset = s << a
        separated = good
        for j, (x, y) in enumerate(EDGES):
            if ((subset >> x) ^ (subset >> y)) & 1:
                separated &= ZERO[j]
        good ^= separated
    return good


def cells(hosts, a):
    """Quotient by the closed star of the triangle, at exactly a specified stars.

    Every disconnected input is accepted in either family. With a star present,
    filling the triangle cannot change connectedness. The only surviving cells
    are therefore connected and occur without, but not with, that triangle.
    """
    raw = [set(), set()]
    for h in hosts:
        if not connected(h):
            continue
        adj = neighbors(h)
        for i, j, k in combinations(range(10), 3):
            common = adj[i] & adj[j] & adj[k]
            if common.bit_count() < a:
                continue
            triangle = bool(adj[i] >> j & 1 and adj[i] >> k & 1 and adj[j] >> k & 1)
            rest = 1023 ^ (1 << i) ^ (1 << j) ^ (1 << k)
            for targets in combinations(bits(common), a):
                order = targets + tuple(bits(rest ^ sum(1 << v for v in targets)))
                g = sum(bit for (x, y), bit in BIT.items()
                        if adj[order[x]] >> order[y] & 1)
                raw[triangle].add(g)
    # Faces with a triangular embedding have a triangular extension, even if
    # they also have embeddings with no triangle.
    result = downward(raw[0], a) & ~downward(raw[1], a) & connected_after_stars(a)
    out = set()
    for i, v in enumerate(result.to_bytes(NG // 8, "little")):
        if v:
            out.update(8 * i + k for k in bits(v))
    return out


def relative_bases(hosts):
    # Zero stars give no cells, since the moving triple is isolated.
    return [set()] + [cells(hosts, a) for a in range(1, 8)]


def boundary(x, available, offset=0):
    """The one star is placed last. Its deletion gives zero in the quotient."""
    return {offset + y: 1 + j % 2 for j, i in enumerate(bits(x))
            if (y := x ^ (1 << i)) in available}


def extend_basis(basis, columns):
    """Reduce fresh columns modulo the previous span. Only basis is mutated."""
    for column in columns:
        c = column.copy()
        while c:
            row = max(c)
            if row not in basis:
                basis[row] = c
                break
            prev = basis[row]
            # Every nonzero element of F_3 is its own inverse.
            scale = -c[row] * prev[row]
            for i, v in prev.items():
                t = (c.get(i, 0) + scale * v) % 3
                if t:
                    c[i] = t
                else:
                    c.pop(i, None)
    return len(basis)


def image_rank(lower, upper, k):
    """rank([d_low,0; f,d_up]) - rank(d_up) - rank(d_low) at dimension k."""
    source = [x for x in lower if x.bit_count() == k]
    if not any(x in upper for x in source):
        return 0
    pivots = {}
    high = extend_basis(pivots, (boundary(y, upper) for y in upper
                                 if y.bit_count() == k + 1))
    # Distinct row ranges: [0,NG) in upper, [NG,2*NG) in lower.
    cols = [boundary(x, lower, NG) for x in source]
    low = extend_basis({}, cols)
    block = extend_basis(pivots, (dict(c) | ({x: 1} if x in upper else {})
                                   for x, c in zip(source, cols)))
    rank = block - high - low
    assert 0 <= rank <= len(source) - low
    return rank


@cache
def canonical(z, o, star=-1):
    """Canonical colored mark, with optional distinguished star target."""
    assert not z & o
    active = {v for e in pairs(z | o) for v in e} - {star}
    start = int(star >= 0)
    values = []
    for p in permutations(range(start, start + len(active))):
        mapping = dict(zip(active, p))
        if star >= 0:
            mapping[star] = 0
        values.append((image(mapping, pairs(z)), image(mapping, pairs(o))))
    return min(values)


def restrict(cells, z, o):
    return {h ^ o for h in cells if h & (z | o) == o}


def tables(lower, upper):
    @cache
    def one_star(z, o):
        x, y = restrict(lower, z, o), restrict(upper, z, o)
        # The source before marking has 7 to 11 singleton edges, plus a star.
        # Delete all forced-present edges when measuring free dimension.
        return sum(image_rank(x, y, j - o.bit_count()) for j in range(7, 12))

    @cache
    def direct(z, o):
        counts = Counter(canonical(z, o, star) for star in range(7))
        return sum(m * one_star(*key) for key, m in counts.items())

    @cache
    def bound(z, o, left):
        now = direct(z, o)
        if left == 0:
            return now
        assert (z | o).bit_count() <= 2
        # No more than four vertices are already incident to a mark.
        # All ways of introducing two more endpoints thus fit on seven.
        children = {(canonical(z | e, o), canonical(z, o | e))
                    for e in BIT.values() if not e & (z | o)}
        cost = min(bound(*p, left - 1) + bound(*q, left - 1) for p, q in children)
        return max(now, cost)

    answer = []
    for depth in range(4):
        row = []
        for mask in (0, 1, 3, 1 | BIT[2, 3]):
            left = depth - mask.bit_count()
            if left < 0:
                continue
            row.append([bound(*canonical(mask ^ o, o), left)
                        for o in unions([1 << i for i in bits(mask)])])
        answer.append(row)
    assert one_star.cache_info().currsize == 104
    assert direct.cache_info().currsize == 33
    return answer


EXPECTED = {
    "W+D": [
        [[0]],
        [[400], [400, 0]],
        [[640], [540, 100], [352, 188, 188, 24], [576, 100, 100, 0]],
        [[796], [632, 164], [400, 232, 232, 36], [624, 132, 132, 32]],
    ],
    "W+D+G12": [
        [[0]],
        [[420], [400, 20]],
        [[702], [556, 146], [352, 204, 204, 32], [624, 118, 118, 28]],
        [[911], [667, 244], [412, 255, 255, 58], [672, 168, 168, 76]],
    ],
}


def verify():
    top = relative_bases(B16)
    sizes = list(map(len, top))
    assert sizes == [0, 47880, 420, 648, 432, 0, 0, 0]
    print("B16 relative cells by specified star count", sizes)
    by_edges = Counter(h.bit_count() for h in top[1])
    assert by_edges == {6: 90, 7: 5580, 8: 20430, 9: 16140, 10: 5100, 11: 540}
    print("B16 one-star cells at 6 through 11 singleton edges", *(by_edges[j] for j in range(6, 12)))
    # No boundary from a two-star cell reaches the one-star summand.
    # Keep target 0 and put the deleted target at every other position.
    for target in range(1, 7):
        p = list(range(7))
        p[1], p[target] = p[target], p[1]
        assert not any(image(p, pairs(g)) in top[1] for g in top[2])
    for name, hosts, size in (("W+D", [W], 20340), ("W+D+G12", [W, G12], 23760)):
        low = relative_bases(hosts)
        assert list(map(len, low)) == [0, size, 0, 0, 0, 0, 0, 0]
        assert {h.bit_count() for h in low[1]} == set(range(7, 12))
        results = tables(low[1], top[1])
        assert results == EXPECTED[name]
        print(name, "one-star cells", size, "marked types", 33, "with target", 104)
        for depth, row in enumerate(results):
            print("depth", depth, *row)

