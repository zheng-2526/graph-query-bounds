"""Offline checks for the eight-vertex rigid exchange and its minimal order."""

from collections import Counter
from itertools import combinations, groupby, permutations, product
from math import comb, factorial, gcd
from pathlib import Path


if not __debug__:
    raise SystemExit("Run with assertions enabled.")


class Graphs:
    """Bit 0 is 01. Continue in lexicographic order on vertex pairs."""

    def __init__(self, n):
        self.n = n
        self.edges = list(combinations(range(n), 2))
        self.bits = [[0] * n for _ in range(n)]
        for j, (u, v) in enumerate(self.edges):
            self.bits[u][v] = self.bits[v][u] = 1 << j
        self.stars = [sum(row) for row in self.bits]
        self.full = (1 << len(self.edges)) - 1

    def adjacent(self, g):
        return sum(comb((g & star).bit_count(), 2) for star in self.stars)

    def canonical(self, g):
        """Return the minimum code in color order and the automorphism order."""
        edges = [e for j, e in enumerate(self.edges) if g & (1 << j)]
        deg = [(g & star).bit_count() for star in self.stars]
        neighbors = [[] for _ in deg]
        for u, v in edges:
            neighbors[u].append(deg[v])
            neighbors[v].append(deg[u])
        colors = [(d, *sorted(t)) for d, t in zip(deg, neighbors)]
        order = sorted(range(self.n), key=colors.__getitem__)
        blocks = []
        start = 0
        for _, vertices in groupby(order, key=colors.__getitem__):
            end = start + len(list(vertices))
            blocks.append(permutations(range(start, end)))
            start = end
        best = self.full + 1
        multiplicity = 0
        image = [0] * self.n
        for labels in product(*blocks):
            for u, v in zip(order, sum(labels, ())):
                image[u] = v
            y = sum(self.bits[image[u]][image[v]] for u, v in edges)
            if y < best:
                best, multiplicity = y, 1
            elif y == best:
                multiplicity += 1
        return best, multiplicity

    def extend(self, previous, layers):
        """Attach one new vertex to each subset of the old vertices."""
        old = [self.bits[u][v] for u, v in combinations(range(self.n - 1), 2)]
        new = self.bits[-1][:-1]
        additions = {j: [sum(s) for s in combinations(new, j)]
                     for j in range(self.n)}
        orders = {}
        for f in previous:
            g = sum(x for j, x in enumerate(old) if f & (1 << j))
            for m in layers:
                for extra in additions.get(m - f.bit_count(), ()):
                    h, a = self.canonical(g | extra)
                    assert orders.setdefault(h, a) == a
        counts = Counter()
        for g, a in orders.items():
            assert factorial(self.n) % a == 0
            counts[g.bit_count()] += factorial(self.n) // a
        assert counts == {m: comb(len(self.edges), m) for m in layers}
        return orders

    def deletions(self, g):
        return {self.canonical(g ^ (1 << i))[0] for i in range(len(self.edges))
                if g & (1 << i)}


def check_six(space, orders):
    """Enumerate nonconstant ideals with four vanishing signed totals."""
    all_types = set(orders)
    below = {}
    above = {g: set() for g in orders}
    vector = {}
    for g in sorted(orders, key=int.bit_count):
        lower = space.deletions(g)
        below[g] = {g}.union(*(below[h] for h in lower))
        for h in below[g]:
            above[h].add(g)
        m = g.bit_count()
        w = (-1)**m * (720 // orders[g])
        vector[g] = (w, w * m, w * comb(m, 2), w * space.adjacent(g))

    def extend(pending, yes, no):
        if not pending:
            yield yes, no
            return
        g = min(pending)
        yield from extend(pending - below[g], yes | below[g], no)
        yield from extend(pending - above[g], yes, no | above[g])

    covered = set()
    states = [({0}, {space.full})]
    print("six  divisor  covered  tested  kept  coordinate gcds")
    for divisor in (5, 9, 16, 8, 3, 4, 2, 1):
        covered.update(g for g, a in orders.items() if a % divisor == 0)
        rest = all_types - covered
        moduli = tuple(gcd(*(vector[g][j] for g in rest)) for j in range(4))
        kept = []
        tested = 0
        for yes, no in states:
            for y, z in extend(covered - yes - no, yes, no):
                tested += 1
                assert not y & z and covered <= y | z
                totals = map(sum, zip(*(vector[g] for g in y & covered)))
                if all((t % d if d else t) == 0 for t, d in zip(totals, moduli)):
                    kept.append((y, z))
        states = kept
        print("six", divisor, len(covered), tested, len(states), moduli)
    rigid = {g for g, a in orders.items() if a == 1}
    assert len(rigid) == 8 and covered == all_types
    result = []
    for yes, no in states:
        assert yes | no == all_types and all(below[g] <= yes for g in yes)
        assert all(sum(vector[g][j] for g in yes) == 0 for j in range(4))
        third = sum(vector[g][0] * comb(g.bit_count(), 3) for g in yes)
        result.append((sum(720 // orders[g] for g in yes), len(yes & rigid), third))
    assert sorted(result) == [(6352, 0, -330), (26416, 8, 330)]
    dual = {g: space.canonical(space.full ^ g)[0] for g in orders}
    assert {dual[g] for g in states[0][0]} == states[1][1]
    print("six  (accepted labels, accepted rigid types, third moment)", sorted(result))
    print("six  the two families are dual")


def check_seven(space):
    distance = [sum(space.bits[u][(u + k) % 7] for u in range(7))
                for k in (1, 2, 3)]
    assert sum(distance) == space.full and all(g.bit_count() == 7 for g in distance)
    assert not any(x & y for x, y in combinations(distance, 2))
    for j in range(4):
        types = {space.canonical(sum(s))[0] for s in combinations(distance, j)}
        assert len(types) == 1
    sums = [sum((-1)**k * comb(3, k) for k in range(j + 1)) for j in range(3)]
    assert sums == [1, -2, 1]
    print("seven  signed sums on cyclically fixed graphs", sums)


# Three exceptional complementary pairs. Both members are taken in the
# middle pair below and neither member in the other two pairs.
EXCEPTIONS = (0xf8cf860, 0x31eda70, 0x3eab861)
SELF = {0x78cf861, 0xf96ac48, 0xf96aa50, 0x7f78841}
REMOVE = 0xfa8f828
INSERT = 0xf9e9242


def rebuild_top(orders, deletions, dual, forbidden):
    """Reproduce the 15-edge input using only six scans in decreasing code."""
    selected = set()
    blocked = set(forbidden)
    available = sorted((g for g in orders if g.bit_count() == 15), reverse=True)
    for order, needed in ((32, 1), (36, 1), (6, 1), (4, 1), (1, 108), (2, 41)):
        for g in available:
            if orders[g] != order:
                continue
            boundary = deletions[g]
            opposite = {dual[h] for h in boundary}
            if boundary & (blocked | opposite):
                continue
            selected.add(g)
            blocked.update(opposite)
            needed -= 1
            if not needed:
                break
        assert needed == 0
    return selected


def check_eight(space, orders):
    layers = {j: {g for g in orders if g.bit_count() == j} for j in (13, 14, 15)}
    assert [len(layers[j]) for j in layers] == [1557, 1646, 1557]
    weight = {g: 40320 // a for g, a in orders.items()}
    b = {g: space.adjacent(g) for g in orders}
    dual = {g: space.canonical(space.full ^ g)[0] for g in orders}
    deletions = {g: space.deletions(g) for g in layers[14] | layers[15]}
    for g, h in dual.items():
        assert dual[h] == g and weight[g] == weight[h]
        assert b[h] == b[g] + 168 - 12 * g.bit_count()
    for g, lower in deletions.items():
        assert lower <= layers[g.bit_count() - 1]

    def totals(types):
        return sum(weight[g] for g in types), sum(weight[g] * b[g] for g in types)

    # Read the certificate first. Checking its boundary needs no search.
    words = Path(__file__).with_name("masks15.txt").read_text("ascii").split()
    top = {int(s, 16) for s in words}
    assert len(words) == len(top) == 153 and top <= layers[15]
    assert totals(top) == (5200300, 244359360)
    shadow = set().union(*(deletions[g] for g in top))
    assert len(shadow) == 671 and totals(shadow) == (18513600, 750022560)
    assert not shadow & {dual[g] for g in shadow}
    omitted = {dual[g] for g in top}
    print("eight  type counts in layers 13, 14, 15", [len(s) for s in layers.values()])
    print("eight  top, types and (labels, adjacent pairs)", len(top), totals(top))
    print("eight  shadow, types and (labels, adjacent pairs)", len(shadow), totals(shadow))

    self_dual = {g for g in layers[14] if dual[g] == g}
    paired = {g for g in layers[14] if g < dual[g]}
    assert len(self_dual) == 10 and len(paired) == 818 and SELF <= self_dual
    assert totals(self_dual) == (98280, 3911040)
    assert totals(SELF) == (51660, 2061360)
    print("eight  self-complementary, all and chosen", totals(self_dual), totals(SELF))

    four = {REMOVE, dual[REMOVE], INSERT, dual[INSERT]}
    special = set(EXCEPTIONS) | {dual[g] for g in EXCEPTIONS} | four
    assert len(special) == 10 and special <= layers[14] - self_dual
    assert not special & shadow
    assert len(four) == 4 and all(orders[g] == 1 for g in four)
    assert (b[REMOVE], b[INSERT]) == (40, 41)
    # A common labeling exhibits a single edge deletion and addition.
    image = (0, 1, 4, 3, 7, 2, 5, 6)
    moved = sum(space.bits[image[u]][image[v]] for i, (u, v) in enumerate(space.edges)
                if INSERT & (1 << i))
    assert moved == 0xea9f828
    assert (REMOVE & ~moved, moved & ~REMOVE) == (space.bits[4][7], space.bits[2][6])
    assert top == rebuild_top(orders, deletions, dual, special)

    free = {g for g in paired if g not in special and not {g, dual[g]} & shadow}
    assert len(free) == 142 and all(orders[g] > 1 for g in free)
    opposite_free = {dual[g] for g in free}
    assert len(opposite_free) == len(free) and not free & opposite_free
    assert all((weight[g], b[g]) == (weight[dual[g]], b[dual[g]]) for g in free)
    assert paired == {min(g, dual[g]) for g in shadow | special | free}
    mid = SELF | shadow | free | {EXCEPTIONS[1], dual[EXCEPTIONS[1]]}
    assert len(mid) == 819 and not mid & (four | opposite_free)
    print("eight  free complementary pairs", len(free))
    print("eight  rigid pairs", sorted((f"{g:07x}", b[g]) for g in four))

    # All graphs through 12 edges are present. No graph above 15 is present.
    # A fixed adjacent pair belongs to C(26,m-2) labeled m-edge graphs.
    initial = [comb(28, m) for m in range(13)]
    base_adj = sum((-1)**m * 168 * comb(26, m - 2) for m in range(2, 13))
    lower = layers[13] - omitted
    assert all(deletions[g] <= lower for g in mid | opposite_free | four)
    assert all(deletions[g] <= mid - free for g in top)

    def check_choice(choice):
        middle = mid | choice
        assert len(middle) == 821
        data = [totals(t) for t in (lower, middle, top)]
        counts = initial + [s for s, _ in data] + [0] * 13
        assert counts[13:16] == [32241860, 20058300, 5200300]
        assert len(counts) == 29 and sum(counts) == 2**27
        moments = [sum((-1)**m * comb(m, j) * v for m, v in enumerate(counts))
                   for j in range(4)]
        assert moments == [0, 0, 0, -2704156]
        adjacent = base_adj - data[0][1] + data[1][1] - data[2][1]
        assert adjacent == 40320 * (sum(b[g] for g in choice) - 81)
        assert adjacent % 168 == 0 and (-adjacent) % 210 == 0
        degree = 26 if adjacent else 25
        return degree, adjacent // 168, (-adjacent) // 210

    results = {frozenset(t): check_choice(set(t))
               for t in combinations(sorted(four), 2)}
    x = frozenset((REMOVE, dual[INSERT]))
    y = frozenset((INSERT, dual[INSERT]))
    assert results[x] == (25, 0, 0) and results[y] == (26, 240, -192)
    assert totals(mid | x) == (20058300, 811246800)
    print("eight  labeled counts in layers 13, 14, 15", [32241860, 20058300, 5200300])
    print("eight  signed binomial moments 0 through 3", [0, 0, 0, -2704156])
    print("eight  (degree, adjacent mark, disjoint mark)", "x", results[x], "y", results[y])
    degrees = Counter(d for d, _, _ in results.values())
    assert len(results) == 6 and degrees == {25: 4, 26: 2}
    assert Counter(a for _, a, _ in results.values()) == {0: 4, -240: 1, 240: 1}
    pairs = [(v, w) for v, w in combinations(results, 2) if results[v][0] != results[w][0]]
    assert len(pairs) == 8 and len(pairs) * 2**len(free) == 2**145
    assert all(len(v ^ w) == 2 and totals(v ^ w)[0] == 2 * factorial(8) for v, w in pairs)
    print("eight  degrees 25 and 26, choices", degrees[25], degrees[26])
    print("eight  different-degree pairs per orientation", len(pairs), "distance", 2 * factorial(8))
    print("eight  one member per free pair, unordered pairs", "2^145")

    # Allow zero or two members of a free pair as well. Label the smaller
    # code left. From the all-right selection add left members on P and
    # remove right members on Q. Equal vector sums preserve both totals.
    exceptional = {g for g in free if orders[g] == 14}
    ordinary = free - exceptional
    assert len(exceptional) == 1 and len(ordinary) == 141
    assert all(weight[g] % 840 == 0 for g in ordinary)
    vectors = [(weight[g] // 840, (b[g] - 40) * (weight[g] // 840))
               for g in ordinary]
    assert all(u > 0 for u, v in vectors)
    width = sum(u for u, v in vectors)
    height = sum(abs(v) for u, v in vectors)
    assert (width, height) == (1666, 3446)
    # The vertical range runs from the sum of negative entries to the
    # sum of positive entries. Its length is the sum of absolute values.
    boxes = (width + 1) * (height + 1)
    assert boxes == 5746149 < 2**23
    # Cauchy-Schwarz gives at least numerator / boxes ordered choices (P,Q).
    # Each determines a distinct selection of nonrigid types. The order-14
    # pair contributes two choices, each with eight different-degree pairs.
    numerator = 2**(2 * len(ordinary))
    assert numerator > boxes * 2**259
    assert 2 * numerator > boxes * 2**260
    assert 2 * len(pairs) * numerator > boxes * 2**263
    print("eight  extended selection, order-14 pairs and remaining pairs",
          len(exceptional), len(ordinary))
    print("eight  subset-sum coordinate widths", width, height, "box size", boxes)
    print("eight  distinct restrictions to nonrigid graphs > 2^260")
    print("eight  unordered different-degree pairs > 2^263")


def main():
    orders = {0: 1}
    for n in range(2, 9):
        space = Graphs(n)
        layers = range(len(space.edges) + 1) if n < 8 else (13, 14, 15)
        orders = space.extend(orders, layers)
        if n < 8:
            print("order", n, "types", len(orders), "rigid", sum(a == 1 for a in orders.values()))
        if n <= 5:
            assert 1 not in orders.values()
        elif n == 6:
            check_six(space, orders)
        elif n == 7:
            check_seven(space)
        else:
            check_eight(space, orders)
    print("PASS")


if __name__ == "__main__":
    main()
