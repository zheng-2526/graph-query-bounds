"""Recompute the B33 incidence table and verify the balanced extensions."""

import argparse
from collections import Counter, defaultdict
from contextlib import redirect_stdout
import csv
from io import StringIO
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path
from shutil import which
from subprocess import run
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit("Assertions must be enabled.")
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import fixed
import ten
from ten import (B33, CUT_COMPLEMENTS, E, EULER, FULL, bits, circ, connected,
                 covered, edge, embeds, neighbors, profile, representatives,
                 signature, unions)

UNIT = factorial(10) // 16
ENDS = [(1 << i) | (1 << j) for i, j in E]
SHAPES = ("", "01", "01 02", "01 23", "01 02 12", "01 02 03",
          "01 12 23", "01 02 34", "01 23 45")
SIZES = (1, 45, 360, 630, 120, 840, 2520, 7560, 3150)
MOD = (4, 8, 2, 4, 2)
TARGET = (0, 0, 0, 0, 2907450, 638280, 976950, -127860, -151008)


def triple(i, j, k):
    """Index a triple of distinct edge numbers by pairwise intersections."""
    a, b, c = ENDS[i], ENDS[j], ENDS[k]
    count = bool(a & b) + bool(a & c) + bool(b & c)
    if count == 3:
        return 5 if a & b & c else 4
    return 8 - count


def incidences(g):
    """Directly count subconfigurations of up to three edges in this graph."""
    edges = list(bits(g))
    m = len(edges)
    adjacent = sum(bool(ENDS[i] & ENDS[j]) for i, j in combinations(edges, 2))
    out = [1, m, adjacent, comb(m, 2) - adjacent, 0, 0, 0, 0, 0]
    for i, j, k in combinations(edges, 3):
        out[triple(i, j, k)] += 1
    return tuple(out)


def disconnected(mark):
    """Signed sum for disconnected inputs containing the specified edges."""
    blocks = [{v} for v in range(10)]
    for code in mark.split():
        i, j = map(int, code)
        x = next(s for s in blocks if i in s)
        y = next(s for s in blocks if j in s)
        if x != y:
            blocks.remove(y)
            x.update(y)
    m = len(mark.split())
    if sum(comb(len(s), 2) for s in blocks) != m:
        return 0  # Toggle a missing edge inside a marked connected component.
    r = len(blocks)
    return (-1) ** (r + m) * factorial(r - 1)


def normalize(row):
    assert len(row) == 9
    assert all(a % n == 0 for a, n in zip(row, SIZES))
    return tuple(a // n for a, n in zip(row, SIZES))


def baseline(compiler, pool):
    queries = sorted(set(pool) | {g ^ (1 << i) for g in pool for i in bits(g)})
    assert len(queries) <= 50000
    with TemporaryDirectory() as directory:
        exe = Path(directory) / ("layers.exe" if sys.platform == "win32" else "layers")
        run([compiler, "-O3", "-std=c11", str(HERE / "balance.c"), "-o", str(exe)],
            check=True)
        data = " ".join(f"{g:x}" for g in B33) + f" {len(queries)} " + " ".join(
            f"{g:x}" for g in queries)
        text = run([str(exe)], input=data, text=True, stdout=-1, check=True).stdout
    rows, results = [], {}
    for line in text.splitlines():
        if line.startswith("q "):
            i, y = map(int, line.split()[1:])
            assert 0 <= i < len(queries) and i not in results and y in (0, 1)
            results[i] = y
        else:
            rows.append(tuple(map(int, line.split())))
    assert len(results) == len(queries)
    accepted = {queries[i] for i, y in results.items() if y}
    # Independent direct embedding checks on a fixed subsample of the queries.
    assert all((q in accepted) == covered(q, B33) for q in queries[::257])
    assert [row[0] for row in rows] == list(range(25, 8, -1))
    assert sum(row[1] for row in rows) == 133429
    assert incidences(FULL) == SIZES
    values = list(map(disconnected, SHAPES))
    assert values == [362880, 40320, 0, 5040, -5040, 0, 0, 0, 720]
    print("K10 multiplicities", *SIZES)
    print("disconnected corrections", *values)
    print("B33 edges, connected types, nine labelled incidences")
    for row in rows:
        m, count, *stats = row
        assert 0 < count <= stats[0] <= count * factorial(10)
        assert stats[1] == m * stats[0]
        assert stats[2] + stats[3] == comb(m, 2) * stats[0]
        assert sum(stats[4:]) == comb(m, 3) * stats[0]
        for j, v in enumerate(normalize(stats)):
            values[j] += (-1) ** m * v
        print(*row)
    assert values == [326138400, 96228720, 22826160, 27036000,
                      2890440, 4030020, 5251140, 5957280, 6837384]
    print("B33 signed sums", *values)
    return tuple(values), accepted


class Types:
    """Search a signature bucket by exact isomorphism, returning an input mask."""
    def __init__(self, graphs):
        self.groups = defaultdict(list)
        for g in graphs:
            assert self.find(g) is None
            self.groups[signature(g)].append(g)

    def find(self, g):
        # Every candidate has the same degree sequence and hence the same
        # number of edges. A spanning edge-preserving map is an isomorphism.
        for h in self.groups.get(signature(g), ()):
            if embeds(g, h):
                return h
        return None


def automorphism_order(g):
    """Enumerate all compatible bijections, with no twin pruning."""
    adj = neighbors(g)
    colors = list(zip(*profile(g)))
    targets = [[j for j in range(10) if colors[i] == colors[j]] for i in range(10)]
    order = sorted(range(10), key=lambda i: (len(targets[i]), -colors[i][0]))
    image = [-1] * 10

    def count(depth, used):
        if depth == 10:
            return 1
        x = order[depth]
        answer = 0
        for y in targets[x]:
            if (used >> y) & 1:
                continue
            if any((adj[x] >> v & 1) != (adj[y] >> image[v] & 1)
                   for v in order[:depth]):
                continue
            image[x] = y
            answer += count(depth + 1, used | (1 << y))
        return answer

    return count(0, 0)


def read_types(name, length):
    result = [int(t, 16) for t in (HERE / name).read_text(encoding="ascii").split()]
    assert len(result) == len(set(result)) == length
    assert all(0 < g < FULL for g in result)
    return result


def check_pool(original, spare, inside):
    """The two lists are complete sets of new types, not just facet lists."""
    pool = original + spare
    index = Types(pool)
    accepted = Types(original)
    chosen = set(original)
    old_tops = Types(B33)
    used = set()
    attributes = {}
    deletions = Counter()
    for g in pool:
        assert connected(g) and connected(FULL ^ g) and g not in inside
        k = automorphism_order(g)
        adj = neighbors(g)
        twins = sum(not ((adj[i] ^ adj[j]) & ~(1 << i | 1 << j)) for i, j in E)
        assert k in (1, 2, 4, 8, 16) and twins < 4
        attributes[g] = (k, twins, incidences(g))
        initial = g in chosen
        for i in bits(g):
            h = g ^ (1 << i)
            smaller = accepted.find(h)
            assert (h in inside) == (smaller is None)
            if smaller is None:
                if initial:
                    # No maximal B33 type is swallowed by a new type. If it
                    # were, upward continuation to the next size would detect it.
                    assert old_tops.find(h) is None
            elif initial:
                used.add(smaller)
            else:
                assert smaller.bit_count() in (12, 15)
            deletions[initial, smaller is not None] += 1

    maximal = chosen - used
    active = {g for g in maximal if g.bit_count() in (13, 16)}
    assert (len(used), len(maximal), len(maximal) + len(B33), len(active)) == (727, 1075, 1108, 603)
    assert Counter(g.bit_count() for g in original) == {12: 117, 13: 197, 14: 334, 15: 744, 16: 410}
    assert Counter(g.bit_count() for g in spare) == {13: 728, 16: 241}
    for label, graphs, flag in (("added", original, True), ("extra", spare, False)):
        orders = Counter(attributes[g][0] for g in graphs)
        twins = Counter(attributes[g][1] for g in graphs)
        if flag:
            assert orders == {1: 857, 2: 610, 4: 255, 8: 72, 16: 8}
        print(label, "types", len(graphs), "automorphism orders", dict(sorted(orders.items())))
        print(label, "twin pairs", dict(sorted(twins.items())))
        print(label, "deletions into B33, original additions",
              deletions[flag, False], deletions[flag, True])
    print("B+ maximal types from B33 and additions", len(B33), len(maximal), "total", 1108)
    print("eligible originals and extras", len(active), len(spare))
    return index, attributes, active


def unchanged(index):
    """A possible addition must avoid all specified old inputs and action cubes."""
    pins = fixed.local160() + fixed.free66() + EULER
    old = representatives(pins)
    assert len(old) == 460
    assert all(index.find(g) is None and not covered(g, B33) for g in old)
    for number, state, _, _, cube, _ in fixed.old_actions():
        assert all(index.find(g) is None for g in cube)
        print("unchanged action", number, state, len(cube))

    pet = 0
    for i in range(5):
        pet |= edge(i, (i + 1) % 5) | edge(i, i + 5) | edge(i + 5, (i + 2) % 5 + 5)
    catalog = representatives([circ(*[i + 1 for i in bits(s)]) for s in range(32)]
                              + [pet, FULL ^ pet])
    accepted = [circ(*s) for s in ((), (1,), (2,), (5,), (1, 2), (2, 4),
                                   (2, 5), (2, 4, 5))] + [pet]
    positives = Types(accepted)
    assert len(catalog) == 22 and len(accepted) == 9
    assert sum(covered(g, B33) for g in catalog) == 9
    for g in catalog:
        assert index.find(g) is None
        assert covered(g, B33) == (positives.find(g) is not None)
    star = sum(edge(0, v) for v in range(1, 9)) | edge(8, 9)
    for g in [star, 0x1FFFB0C26463] + [FULL ^ h for h in CUT_COMPLEMENTS]:
        assert index.find(g) is None and not covered(g, B33)
    print("unchanged sample types", len(old), "catalogue", len(accepted), "of", len(catalog))
    print("BI endpoints and cut signs checked")

def row_103(index):
    """A different elementary abelian group detects all these examples."""
    # Wu and Peng, groups10.tsv line 103. See README and LICENSE-Wu-Peng.txt.
    generators = [ten.perm("01", "23"), ten.perm("45", "67", "89"),
                  ten.perm("02", "13", "68", "79")]
    assert ["".join(map(str, p)) for p in generators] == [
        "1032456789", "0123547698", "2301458967"]
    identity = tuple(range(10))
    group = {identity}
    todo = [identity]
    for p in todo:
        for q in generators:
            composition = tuple(p[i] for i in q)
            if composition not in group:
                todo.append(composition)
                group.add(composition)
    assert len(group) == 8 and all(tuple(p[i] for i in p) == identity for p in group)
    coords = ten.orbits(generators)
    cube = unions(coords)
    assert len(coords) == 12 and len(cube) == 4096
    assert all(index.find(g) is None for g in cube)
    accepted = fixed.faces(cube)
    signed = sum((-1) ** u.bit_count() for u in accepted)
    assert len(accepted) == 1140 and signed == 4
    assert fixed.betti(accepted, 2) == {3: 4}
    print("action 103: order, orbits, inputs, accepted, orbit signed sum",
          len(group), len(coords), len(cube), len(accepted), signed)


def layer_totals(graphs, attrs):
    by_size = defaultdict(lambda: [0] * 9)
    for g in graphs:
        k, _, stats = attrs[g]
        row = by_size[g.bit_count()]
        for i, t in enumerate(stats):
            row[i] += (factorial(10) // k) * t
    return dict(sorted(by_size.items()))


def combine(base, table):
    totals = list(base)
    for m, row in table.items():
        for i, v in enumerate(normalize(row)):
            totals[i] += (-1) ** m * v
    return tuple(totals)


def derivatives(values):
    return tuple((-1) ** j * factorial(j) *
                 sum(n * v for mark, n, v in zip(SHAPES, SIZES, values)
                     if len(mark.split()) == j)
                 for j in range(4))


def prefix_certificate(values, expected):
    """Use whole-graph signs. Split each all-present sum by inclusion-exclusion."""
    assert values[:4] == (0,) * 4
    all_present = {}
    counts = Counter()
    for length in range(4):
        for chosen in combinations(range(45), length):
            if length == 3:
                j = triple(*chosen)
            elif length == 2:
                a, b = chosen
                j = 2 if ENDS[a] & ENDS[b] else 3
            else:
                j = length
            counts[j] += 1
            all_present[sum(1 << i for i in chosen)] = values[j]
    assert tuple(counts[j] for j in range(9)) == SIZES
    top = 0
    floors = []
    states = [0] * 4
    for mark, value in all_present.items():
        length = mark.bit_count()
        for positive in unions([1 << i for i in bits(mark)]):
            absent = mark ^ positive
            signed = sum((-1) ** t.bit_count() * all_present[positive | t]
                         for t in unions([1 << i for i in bits(absent)]))
            states[length] += 1
            assert signed == (-1) ** absent.bit_count() * value
            if length == 3:
                floors.append(abs(signed))
            else:
                assert signed == 0
            if positive == 0:
                # Coefficient of the monomial on the complementary set of edges.
                coefficient = (-1) ** (45 - length) * signed
                if length == 3:
                    assert coefficient
                    top += 1
                else:
                    assert coefficient == 0
    assert top == comb(45, 3) and 8 * min(floors) == expected
    assert states == [1, 90, 3960, 113520]
    print("prefix states through depth three", *states)
    print("nonzero degree-42 coefficients", top, "per-output certificate", expected)


def order_three_congruences(base):
    """Ten factorial has 3-part 81. Multiplicities count embeddings of marks."""
    from math import gcd
    assert factorial(10) % 81 == 0 and factorial(10) % 243 != 0
    moduli = tuple(81 // gcd(n, 81) for n in SIZES)
    residues = tuple(v % t for v, t in zip(base, moduli))
    assert moduli == (81, 9, 9, 9, 27, 27, 9, 3, 9)
    assert residues == (0, 0, 0, 0, 9, 0, 0, 0, 3)
    for pair, shape in ((2, 4), (3, 8)):
        modulus = moduli[shape]
        assert all(c * moduli[i] % modulus == 0 for c, i in [(1, 0), (3, 1), (3, pair)])
        val = base[0] - 3*base[1] + 3*base[pair] - base[shape]
        assert val % modulus == -residues[shape] % modulus != 0
    assert SIZES[4] + SIZES[8] == 3270
    print("order-three moduli", *moduli)
    print("B33 residues", *residues, "guaranteed degree-42 terms", 3270)


def grouping(graphs, attrs):
    """One partition for aggregate sums and one for individual congruences."""
    coarse = defaultdict(list)
    aggregate = defaultdict(list)
    for g in sorted(graphs):
        k, _, v = attrs[g]
        key = v[1], v[2], k
        weight = 16 // k
        extra = tuple(weight * z % modulus for z, modulus in zip(v[4:], MOD))
        coarse[key + extra].append(g)
        aggregate[key].append(g)
        tri, star, path, mixed, match = v[4:]
        assert (v[1] - 2) * v[2] == 3*tri + 3*star + 2*path + mixed
        assert tri + star + path + mixed + match == comb(v[1], 3)
    assert len(coarse) == 75 and len(aggregate) == 65
    return coarse, aggregate


def congruences(blocks, selected, values):
    count = positions = 0
    product = 1
    for members in blocks.values():
        n = len(members)
        take = len(selected.intersection(members))
        if 0 < take < n:
            count += 1
            positions += n
            product *= comb(n, take)
    assert (count, positions) == (63, 1559)
    assert 2**1052 < product < 2**1053
    assert all(UNIT * r % n == 0 for r, n in zip(MOD, SIZES[4:]))
    moduli = [UNIT * r // n for r, n in zip(MOD, SIZES[4:])]
    lower = [min(v % r, (-v) % r) for v, r in zip(values[4:], moduli)]
    assert moduli == [7560, 2160, 180, 120, 144]
    assert lower == [3150, 1080, 90, 60, 48] and 8 * min(lower) == 384
    print("congruence groups, active groups, active positions", len(blocks), count, positions)
    print("congruence family size", product)
    print("three-edge moduli", *moduli)
    print("absolute bounds", *lower, "per-output certificate", 8 * min(lower))


def completion_intervals(pending, target, count):
    """Necessary intervals for each coordinate before the final count choices."""
    lo = [target]
    hi = [target]
    ordered = sorted(pending)
    for i in range(min(count, len(ordered))):
        lo.append(lo[-1] - ordered[-1-i])
        hi.append(hi[-1] - ordered[i])
    return list(zip(lo, hi))


def aggregate_coefficient(group, selected, attrs):
    """Count subsets with the prescribed size and totals of triangle, star and path."""
    n = len(group)
    take = selected.intersection(group)
    if len(take) > n // 2:
        take = set(group) - take
    k = len(take)
    if not k:
        return 1
    # Each coordinate may be translated by a constant at fixed cardinality.
    triples = {g: attrs[g][2][4:7] for g in group}
    origin = tuple(map(min, zip(*triples.values())))
    vectors = {g: tuple(t - d for t, d in zip(x, origin)) for g, x in triples.items()}
    triangle, star, path = map(sum, zip(*(vectors[g] for g in take)))
    # In each packed integer the digit at offset j stores the coefficient
    # of path^j. No coefficient exceeds C(n,k), since we keep at most k<=n/2
    # chosen elements, so digit additions cannot carry.
    width = comb(n, k).bit_length()
    mask = (1 << (width * (path + 1))) - 1
    # Process equal triples together using the binomial theorem.
    bins = sorted(Counter(vectors.values()).items(), key=lambda r: (r[0][1], r[0][0], r[0][2]))
    state = {(0, 0, 0): 1}
    for i, ((a, b, c), size) in enumerate(bins):
        remaining = [v for v, mult in bins[i+1:] for _ in range(mult)]
        ti = completion_intervals((v[0] for v in remaining), triangle, k)
        si = completion_intervals((v[1] for v in remaining), star, k)
        factors = [comb(size, j) for j in range(min(size, k) + 1)]
        updated = {}
        for (used, ta, sb), poly in state.items():
            for j in range(max(0, k - used - len(remaining)), min(size, k - used) + 1):
                r = k - used - j
                u, v = ta + j*a, sb + j*b
                if not (ti[r][0] <= u <= ti[r][1] and si[r][0] <= v <= si[r][1]):
                    continue
                z = ((poly * factors[j]) << (j * c * width)) & mask
                if z:
                    key = used + j, u, v
                    updated[key] = updated.get(key, 0) + z
        state = updated
    value = state[k, triangle, star] >> (path * width)
    assert 1 <= value <= comb(n, k)
    return value


def aggregate_counts(groups, selected, attrs):
    counts = []
    print("aggregate groups: m, adjacent pairs, automorphism order, size, take, coefficient")
    for key, members in sorted(groups.items()):
        t = aggregate_coefficient(members, selected, attrs)
        counts.append(t)
        print(*key, len(members), len(selected.intersection(members)), t)
    product = prod(counts)
    active = sum(t > 1 for t in counts)
    assert len(counts) == 65 and active == 40
    assert 2**637 < product < 2**638
    print("aggregate groups, nontrivial coefficients", len(counts), active)
    print("aggregate family size", product)

def swap_certificate(blocks, active, original, attrs, base):
    """Check that the congruence family's numerical lower bound can be tight."""
    ids = {g: j for j, key in enumerate(sorted(blocks), 1) for g in blocks[key]}
    source = set(original)
    removed, added = set(), set()
    gain = 0
    with (HERE / "swaps48.tsv").open(encoding="ascii", newline="") as stream:
        for line in csv.DictReader(stream, delimiter="\t"):
            x, y = int(line["remove"], 16), int(line["add"], 16)
            assert x in active and y not in source
            assert ids[x] == ids[y] == int(line["group"])
            assert x not in removed and y not in added
            removed.add(x)
            added.add(y)
            k, _, before = attrs[x]
            order, _, after = attrs[y]
            assert k == order and before[1:3] == after[1:3]
            change = (-1) ** x.bit_count() * (16 // k) * (after[8] - before[8])
            assert change == int(line["weighted_matching_delta"])
            gain += change
    assert len(removed) == len(added) == 20 and gain == 2098
    replacement = (source - removed) | added
    table = layer_totals(replacement, attrs)
    signed = combine(base, table)
    assert signed == (0, 0, 0, 0, 2892330, 687960, 1134090, -248460, 48)
    assert signed[-1] - TARGET[-1] == UNIT * gain // SIZES[-1]
    assert derivatives(signed) == derivatives(TARGET)
    print("swaps, weighted matching change", len(removed), gain)
    print("swapped signed sums", *signed)
    prefix_certificate(signed, 384)


def check(compiler):
    ten.seeds()
    original = read_types("both1802.txt", 1802)
    spare = read_types("variants.txt", 969)
    base, inside = baseline(compiler, original + spare)
    order_three_congruences(base)
    index, attrs, active = check_pool(original, spare, inside)
    unchanged(index)
    row_103(index)
    totals = layer_totals(original, attrs)
    assert list(totals) == [12, 13, 14, 15, 16]
    target = [600, 1620, 3763, 8981, 4800]
    print("added edges, types, nine labelled incidences")
    for (m, row), units in zip(totals.items(), target):
        assert row[0] == UNIT * units
        print(m, sum(g.bit_count() == m for g in original), *row)
    distance = sum(row[0] for row in totals.values())
    assert distance == 4482475200
    values = combine(base, totals)
    assert values == TARGET
    assert derivatives(values) == (0, 0, 0, -11427998400)
    print("labelled additions", distance)
    print("B+ signed sums", *values)
    print("F and first three derivatives at -1", *derivatives(values))
    prefix_certificate(values, 1022880)
    coarse, aggregate = grouping(active | set(spare), attrs)
    congruences(coarse, active, values)
    swap_certificate(coarse, active, original, attrs, base)
    aggregate_counts(aggregate, active, attrs)
    print("BALANCE PASS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", help="C compiler executable, default gcc or clang")
    args = parser.parse_args()
    compiler = args.cc or which("gcc") or which("clang")
    if not compiler:
        parser.error("gcc or clang required for the B33 census")
    expected = (HERE / "balance-expected.txt").read_text(encoding="ascii").splitlines()
    buf = StringIO()
    with redirect_stdout(buf):
        check(compiler)
    observed = buf.getvalue().splitlines()
    if observed != expected:
        from difflib import unified_diff
        print("\n".join(unified_diff(expected, observed, "expected", "computed", lineterm="")))
        raise SystemExit("Transcript mismatch.")
    print(buf.getvalue(), end="")


if __name__ == "__main__":
    main()



