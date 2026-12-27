"""Finite checks for the four-block and five-pair restrictions.

Run with Python 3.10 or later. No imports outside the standard library.
The Wu--Peng pivot data are credited in README.md and LICENSE-Wu-Peng.txt.
"""

from collections import Counter, defaultdict
from functools import cache, lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path

__version__ = "1.0.0"


def check(condition, what):
    if not condition:
        raise ValueError(f"check failed: {what}")


def bits(mask):
    while mask:
        j = mask.bit_length() - 1
        yield j
        mask ^= 1 << j


def join(mask, sets):
    out = 0
    for j in bits(mask):
        out |= sets[j]
    return out


def unions(blocks):
    """All unions in binary order, with the first block in the low bit."""
    result = [0]
    for block in blocks:
        result += [s | block for s in result]
    return result


# Graph masks and spanning subgraphs -----------------------------------------

POINTS = tuple(range(10))
EDGES = tuple(combinations(POINTS, 2))
FULL = (1 << len(EDGES)) - 1
EDGE = {e: 1 << j for j, e in enumerate(EDGES)}


def edge(i, j):
    return EDGE[min(i, j), max(i, j)]


def graph(test):
    return sum(bit for (i, j), bit in EDGE.items() if test(i, j))


@lru_cache(maxsize=2048)
def rows(g):
    r = [0] * 10
    for k in bits(g):
        i, j = EDGES[k]
        r[i] |= 1 << j
        r[j] |= 1 << i
    return tuple(r)


def connected(g):
    neighbors = rows(g)
    reached = 1
    while True:
        new = reached | join(reached, neighbors)
        if new == reached:
            return reached == 1023
        reached = new


@lru_cache(maxsize=512)
def search_order(g):
    """An order for the pattern vertices and their already placed neighbors."""
    neighbors = rows(g)
    unused = (1 << 10) - 1
    order = []

    def score(v):
        return (neighbors[v] & ~unused).bit_count(), neighbors[v].bit_count()

    while unused:
        i = max(bits(unused), key=score)
        order.append((i, tuple(bits(neighbors[i] & ~unused))))
        unused ^= 1 << i
    return order


@lru_cache(maxsize=32768)
def embeds(pattern, host):
    """Try every injection compatible with degrees and previously mapped edges."""
    if (pattern & ~host) == 0:
        return True
    if pattern.bit_count() > host.bit_count():
        return False
    d = tuple(map(int.bit_count, rows(pattern)))
    e = tuple(map(int.bit_count, rows(host)))
    if any(x > y for x, y in zip(sorted(d), sorted(e))):
        return False
    order = search_order(pattern)
    allowed = [sum(1 << j for j in POINTS if e[j] >= x) for x in d]
    target = rows(host)
    image = [-1] * 10

    def search(k, free):
        if not free:
            return True
        i, back = order[k]
        options = allowed[i] & free
        for v in back:
            options &= target[image[v]]
        for j in bits(options):
            image[i] = j
            if search(k + 1, free ^ (1 << j)):
                return True
        return False

    return search(0, 1023)


def signature(g):
    """Bucket only. An embedding at equal edge count certifies isomorphism."""
    r = rows(g)
    d = tuple(map(int.bit_count, r))
    return tuple(sorted((d[i], tuple(sorted(d[j] for j in bits(r[i])))) for i in POINTS))


def predecessors(graphs):
    return [sum(1 << i for i, x in enumerate(graphs) if embeds(x, y)) for y in graphs]


def circ(*distances):
    return graph(lambda i, j: min(j-i, 10+i-j) in distances)


# Pattern B, using the whole transitive profile in Wu--Peng.
G12, G13, G14, G15, G245 = (circ(*ds) for ds in ((1, 2), (1, 3), (1, 4), (1, 5), (2, 4, 5)))
CUTS = [graph(lambda i, j: i < k <= j) for k in range(1, 6)]
YES = [G12, G245] + [FULL ^ cut for cut in CUTS[:4]]
NO = [G14, G15] + CUTS[:4]


def check_seeds():
    petersen = sum(edge(i, (i+1) % 5) + edge(5+i, 5+(i+2) % 5) + edge(i, 5+i)
                   for i in range(5))
    check(embeds(FULL ^ CUTS[4], G245) and embeds(G15, CUTS[4]), "balanced cut")
    check(embeds(petersen, G245) and embeds(G15, FULL ^ petersen), "Petersen pair")
    check(embeds(G15, G13) and not embeds(G15, G14), "distinct prohibitions")
    check(not any(embeds(n, y) for n in NO for y in YES), "Pattern B consistency")
    print("Pattern B: balanced cut, Petersen pair, G13/G14 distinction passed")


def samples():
    """U and V have six internal layers each. The last two tables use five pairs."""
    blocks = [range(4), (4, 5), (6, 7), (8, 9)]
    layers = [0, edge(0, 1), edge(0, 1) | edge(2, 3),
              graph(lambda i, j: j < 4 and (i ^ j) in (1, 2)),
              graph(lambda i, j: j < 4 and (i, j) != (0, 1)),
              graph(lambda i, j: j < 4)]
    triples = unions([edge(*pair) for pair in blocks[1:]])
    result = []
    for order in ((0, 1, 2, 3), (1, 0, 2, 3)):
        links = sum(edge(i, j) for a, b in zip(order, order[1:])
                    for i in blocks[a] for j in blocks[b])
        result.extend(links | x | y for x in layers for y in triples)
    path = graph(lambda i, j: j//2 == i//2 + 1)
    chord = graph(lambda i, j: i//2 == 1 and j//2 == 3)
    loops = unions([edge(2*i, 2*i+1) for i in range(5)])
    result.extend(q | s for q in (path, path | chord) for s in loops)
    check(len(result) == 160, "sample size")
    return result


# Total reduced Betti number over F_2 ----------------------------------------

def betti(faces):
    """Bit s means the face indexed by s. Work in all degrees at once.

    Face 0 (the empty face) has zero boundary. Its bit is present in
    an ordinary nonvoid augmented complex, including the complex {empty face}.
    """
    pivots = {}
    for s in bits(faces):
        v = sum(1 << (s ^ (1 << i)) for i in bits(s))
        check((v & ~faces) == 0, "downward closure of the chain basis")
        while v:
            j = v.bit_length() - 1
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return faces.bit_count() - 2*len(pivots)


# The four-block projection --------------------------------------------------

@cache
def ideals(n):
    """All downsets of the Boolean n-cube, via two nested slices."""
    if n == 0:
        return (0, 1)
    smaller = ideals(n-1)
    return tuple(a | (b << (1 << (n-1))) for a in smaller for b in smaller if not b & ~a)


def four_tables():
    small = ideals(3)
    check(len(small) == 20, "three-bit downsets")
    for a, b, c, d in product(small, repeat=4):
        if not (b & ~a or c & ~b or d & ~c):
            yield a | (b << 8) | (c << 16) | (d << 24)


def classified(t, k):
    if (t & 255) == t >> 24:
        return True
    active = sum(any(((t >> b) ^ (t >> (b ^ (1 << i)))) & 1 for b in range(32))
                 for i in range(3))
    return active <= 2-k


@cache
def fixed_cells(marked, ones):
    # The three low bits of a face select the three perfect matchings of K4.
    return tuple((s | (b << 3), 8*s.bit_count() + b + ones)
                 for s in range(8) for b in range(8) if not b & marked)


@cache
def acyclic(faces):
    return betti(faces) == 0


def passes_four(t, k):
    for marked in range(8):
        if marked.bit_count() != k:
            continue
        for ones in range(8):
            if ones & ~marked:
                continue
            family = sum(1 << s for s, i in fixed_cells(marked, ones) if t >> i & 1)
            if not acyclic(family):
                return False
    return True


def four_projection(sample):
    reduced = [sample[start + 8*i + b] for start in (0, 48)
               for i in (0, 2, 3, 5) for b in range(8)]
    pred = predecessors(reduced)
    for j, requirements in enumerate(pred):
        position, cell = divmod(j, 32)
        expected = sum(1 << i for i in range(32)
                       if i//8 <= cell//8 and ((i & 7) & ~cell) == 0)
        # For the first position the same check also excludes V <= U.
        check((requirements >> (32*position)) == expected, "within-position order")
    cross = [x & 0xffffffff for x in pred[32:]]
    check(sum(d.bit_count() for d in cross) == 296, "cross-position order")

    all_tables = list(four_tables())
    demands = {v: join(v, cross) for v in all_tables}
    # Count each distinct demand once, retaining the number of V's producing it.
    n = sum(mult * sum((r & ~u) == 0 for u in all_tables)
            for r, mult in Counter(demands.values()).items())
    check((len(all_tables), n) == (3490, 2070691), "unrestricted four-block counts")
    print("Four blocks: 296 cross comparisons, 3490 tables, 2070691 ordered pairs")
    pairs = {}
    for k, target in enumerate(((50, 579), (23, 94), (20, 72)), start=1):
        selected = []
        for t in all_tables:
            ok = passes_four(t, k)
            check(ok == classified(t, k), f"table criterion at k={k}")
            if ok:
                selected.append(t)
        pairs[k] = {(u, v) for v in selected for u in selected if (demands[v] & ~u) == 0}
        check((len(selected), len(pairs[k])) == target, f"four-block counts at k={k}")
        print(f"  k={k}: {len(selected)} tables, {len(pairs[k])} ordered pairs")
    return pairs


# Upper bounds from the five-pair action ------------------------------------

def aggregate(h, k):
    """Euler sum for k fixed pair edges with j positive answers, up to scale."""
    weights = [s.bit_count() for s in bits(h)]
    return all(sum((-1)**(r-j) * comb(r, j) * comb(5-r, k-j)
                   for r in weights if r >= j) == 0 for j in range(k+1))


def reflection(h):
    """The two additional Euler sums after adjoining a double transposition."""
    def value(u, v, w):
        return (h >> (17*u + 10*v + 4*w)) & 1  # bits u,v,w,v,u
    return all(sum((-1)**(u+v) * value(u, v, w) for u, v in product((0, 1), repeat=2))
               == 0 for w in (0, 1))


def five_projection(sample, pairs):
    # Here the four-block tables are independent of their internal layer.
    # Retain all four original layers for graph containment checks.
    reduced = [sample[start + 8*i + b] for start in (0, 48)
               for i in (0, 2, 3, 5) for b in range(8)] + sample[96:]
    pred = predecessors(reduced)
    uv = [(u | (v << 32), join(u | (v << 32), pred)) for u, v in sorted(pairs[3])]
    sym = [p for p in ideals(5)
           if all((p >> int(f"{i:05b}"[::-1], 2)) & 1 for i in bits(p))]
    check((len(ideals(5)), len(sym)) == (7581, 309), "five-variable ideals")
    stages = [Counter() for _ in range(5)]
    tested = 0
    for p, bull in product(sym, repeat=2):
        if bull & ~p:
            continue
        tested += 1
        both = (p << 64) | (bull << 96)
        req = join(both, pred)
        possible = [s for s, d in uv if (s | both) == (d | req)]
        if not possible:
            continue
        h = p ^ bull  # bitwise support of the nonnegative difference p - bull
        first = aggregate(h, 1)
        checks = (True, first, first and reflection(h), aggregate(h, 2), aggregate(h, 3))
        for keep, counts in zip(checks, stages):
            if keep:
                counts.update(possible)
    check(tested == 24302, "path / bull containment")
    print(f"Five pairs: 7581 ideals, {len(sym)} reversal-invariant, {tested} nested pairs")
    titles = ("containment", "k=1 Euler", "k=1 Euler + reflection", "k=2 Euler", "k=3 Euler")
    targets = ((10251, 72), (551, 70), (406, 68), (152, 58), (48, 39))
    for label, counts, target in zip(titles, stages, targets):
        n = sum(counts.values())
        check((n, len(counts)) == target, label)
        print(f"  {label}: {n} quadruples, {len(counts)} ordered pairs")
    upper = {}
    for k, counts in enumerate(stages[2:], start=1):
        survivors = {(s & 0xffffffff, s >> 32) for s in counts}
        # No exclusion for an active four-point coordinate is made in this step.
        upper[k] = (pairs[k] - pairs[3]) | survivors
    return upper


# Edge orbits and graph lookup -----------------------------------------------

def swaps(*transpositions):
    p = list(POINTS)
    for i, j in transpositions:
        p[i], p[j] = p[j], p[i]
    return tuple(p)


def orbit_masks(generators, order):
    elements = [POINTS]
    seen = {POINTS}
    for p in elements:
        for g in generators:
            q = tuple(g[x] for x in p)
            if q not in seen:
                seen.add(q)
                elements.append(q)
    check(len(elements) == order, "group order")
    masks = {sum({edge(p[i], p[j]) for p in elements}) for i, j in EDGES}
    check(sum(masks) == FULL, "edge orbit partition")
    return sorted(masks)


def lookup(samples):
    by_type = defaultdict(list)
    for i, x in enumerate(samples):
        by_type[signature(x)].append((i, x))

    def find(g):
        for i, x in by_type[signature(g)]:
            if embeds(x, g):
                return i
        raise ValueError(f"unclassified graph {g:x}")

    return find


def star_patterns(name, generators, marked, locate):
    """For each marked state, prepare the quotient by one free internal star.

    A relative face is represented by (mask, low, high): it occurs if the
    sample bit low is 1 and the bit high, after adding the apex, is 0.
    """
    masks = orbit_masks(generators, 32)
    singles = [edge(*e) for e in marked]
    check(set(singles) == {x for x in masks if x.bit_count() == 1}, f"{name} singletons")
    internal = singles + [x for x in masks if x.bit_count() == 2]
    external = [x for x in masks if x.bit_count() >= 4]
    ni = len(internal)
    check((ni, len(external)) == ((6, 6) if name == "P" else (5, 10)), "block orbits")
    apex = 1 << (ni-1)
    fillings = unions(internal)
    states = {}
    for t, graph0 in enumerate(unions(external)):
        # All fillings in any skipped row agree at the two ends of the apex.
        if not connected(graph0 | fillings[-1]) or not connected(FULL ^ graph0):
            continue
        if embeds(G14, graph0):
            continue
        states[t] = [1 << locate(graph0 | s) for s in fillings]
    check(len(states) == (12 if name == "P" else 360), f"{name} external rows")
    print(f"  {name}: {len(masks)} orbits, {len(states)} rows, "
          f"{len(states)*len(fillings)} sample lookups")

    out = {}
    for k in (1, 2, 3):
        # Whole-pair permutations are transitive on answers of a fixed weight.
        for j in range(k+1):
            ones = (1 << j) - 1
            out[k, j] = [((q << ni) | s, row[s | ones], row[s | ones | apex])
                         for q, row in states.items() for s in range(0, apex, 1 << k)]
    return out


def star_acyclic(pattern, truth):
    """Direct boundary reduction in the relative chain basis."""
    kept = [s for s, off, on in pattern if truth & off and not truth & on]
    index = {s: i for i, s in enumerate(kept)}
    pivots = {}
    for s in kept:
        column = 0
        for j in bits(s):
            i = index.get(s ^ (1 << j))
            if i is not None:
                column |= 1 << i
        while column:
            r = column.bit_length() - 1
            if r not in pivots:
                pivots[r] = column
                break
            column ^= pivots[r]
    return len(kept) == 2*len(pivots)


def project(t):
    return sum(((t >> (8*i)) & 255) << (8*j) for j, i in enumerate((0, 2, 3, 5)))


def certificate(path):
    for number, line in enumerate(path.read_text(encoding="ascii").splitlines(), start=1):
        words = line.split()
        check(list(map(len, words)) == [12, 12, 8, 8]
              and all(c in "0123456789abcdef" for c in "".join(words)), f"{path.name}:{number}")
        yield number, tuple(int(word, 16) for word in words)


def verify_extensions(sample, upper):
    print("Checking extensions by orbit unions and relative boundary ranks")
    pairs = [(2*i, 2*i+1) for i in range(5)]
    flips = [swaps(e) for e in pairs]
    translations = [swaps((0, 1), (2, 3)), swaps((0, 2), (1, 3))]
    locate = lookup(sample)
    p = star_patterns("P", translations + flips[2:], pairs[2:], locate)
    q = star_patterns("Q", flips, pairs, locate)
    pred = predecessors(sample + YES + NO)
    forced = ((1 << len(YES)) - 1) << len(sample)
    for k in (1, 2, 3):
        seen = set()
        path = Path(__file__).with_name(f"active_k{k}.txt")
        for number, (x, y, a, b) in certificate(path):
            label = f"{path.name}:{number}"
            truth = x | (y << 48) | (a << 96) | (b << 128) | forced
            check(join(truth, pred) == truth, f"{label} monotone extension")
            projection = project(x), project(y)
            check(projection not in seen and projection in upper[k], f"{label} projection")
            seen.add(projection)
            for name, patterns in (("P", p), ("Q", q)):
                for j in range(k+1):
                    check(star_acyclic(patterns[k, j], truth), f"{label} {name}, weight {j}")
        check(seen == upper[k] and len(seen) == (575, 80, 39)[k-1], f"k={k} coverage")
        print(f"  k={k}: {len(seen)} distinct projections, all certified")


# The two Wu--Peng pivot cubes -----------------------------------------------

def poset_ideals(down):
    """Split on membership of a point, removing its lower or upper cone."""
    up = [sum(1 << j for j, s in enumerate(down) if s >> i & 1) for i in range(len(down))]

    def visit(free):
        if not free:
            yield 0
            return

        def score(i):
            return (down[i] & free).bit_count() * (up[i] & free).bit_count()

        i = max(bits(free), key=score)
        include = free & down[i]
        yield from visit(free & ~up[i])
        for rest in visit(free ^ include):
            yield include | rest

    yield from visit((1 << len(down)) - 1)


def pivot_cube(masks, mark, present, yes, no):
    check(mark in masks and len(masks) == 10, "nine free pivot orbits")
    check(not any(embeds(n, y) for n in no for y in yes), "pivot pins")
    const = 0
    optional = []
    classes = []
    buckets = defaultdict(list)
    for s, part in enumerate(unions([m for m in masks if m != mark])):
        g = part | (mark if present else 0)
        if any(embeds(g, y) for y in yes):
            const |= 1 << s
        elif not any(embeds(n, g) for n in no):
            bucket = buckets[signature(g)]
            i = next((j for j in bucket if embeds(classes[j], g)), None)
            if i is None:
                i = len(classes)
                bucket.append(i)
                classes.append(g)
                optional.append(0)
            optional[i] |= 1 << s

    euler_zero = 0
    ranks = Counter()
    for t in poset_ideals(predecessors(classes)):
        family = const | join(t, optional)
        euler_zero += sum((-1)**s.bit_count() for s in bits(family)) == 0
        ranks[betti(family)] += 1
    return (len(classes), sum(ranks.values()), euler_zero, ranks[0]), ranks


def verify_pivot():
    # Wu--Peng, v2.0.0, data/pivot_implications.json and groups10.tsv, row 252.
    g = 0x1fffb0c26463
    h = 0x7f20987300f
    generators = [swaps((4, 5)), swaps((0, 1), (6, 7)), swaps((2, 3), (8, 9)),
                  swaps((0, 2), (1, 3), (6, 8), (7, 9))]
    masks = orbit_masks(generators, 16)
    check(g.bit_count() == 26, "pivot graph")
    row1, _ = pivot_cube(masks, edge(4, 5), False, YES + [g], NO + [h])
    row2, ranks = pivot_cube(masks, edge(6, 7) | edge(8, 9), True, YES + [g, h], NO)
    check(row1 == (8, 17, 2, 0) and row2 == (24, 11544, 174, 0), "pivot counts")
    check(min(ranks) == 2 and ranks[2] == 91, "minimum total Betti number")
    print("Wu--Peng pivot: free types, ideals, Euler zero, acyclic")
    print(f"  deletion {row1}, disjoint present {row2}")
    print(f"  disjoint present: minimum total Betti number {min(ranks)}, "
          f"attained {ranks[2]} times")


def main():
    check(betti(0) == 0 and betti(1) == 1 and betti(3) == 0, "augmentation")
    check_seeds()
    sample = samples()
    pairs = four_projection(sample)
    upper = five_projection(sample, pairs)
    verify_extensions(sample, upper)
    verify_pivot()
    print("All checks passed.")


if __name__ == "__main__":
    main()
