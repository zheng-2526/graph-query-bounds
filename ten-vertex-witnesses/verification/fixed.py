"""Sample values, internal-coordinate tests and small fixed-complex ranks."""

from collections import Counter
from functools import lru_cache
from itertools import combinations

from ten import (B16, B33, BITS, CUT_COMPLEMENTS, DATA, EULER, FULL, G12, G14,
                 G15, W, bits, clique, connected, covered, edge, embeds,
                 neighbors, orbits, perm, rename, representatives, signature, unions)


def local160():
    def across(x, y):
        return sum(edge(i, j) for i in x for j in y)

    big = range(4)
    pairs = [range(i, i + 2) for i in (4, 6, 8)]
    result = []
    # The four-block paths U and V. Six choices on the four-vertex block.
    whole = clique(big)
    shapes = [0, edge(0, 1), edge(0, 1) | edge(2, 3),
              whole ^ edge(0, 3) ^ edge(1, 2), whole ^ edge(0, 1), whole]
    for order in ((big, *pairs), (pairs[0], big, *pairs[1:])):
        path = sum(across(x, y) for x, y in zip(order, order[1:]))
        for shape in shapes:
            result.extend(unions([clique(t) for t in pairs], path | shape))
    # Five pairs with quotient P5 or the bull.
    five = [range(i, i + 2) for i in (0, 2, 4, 6, 8)]
    path = sum(across(x, y) for x, y in zip(five, five[1:]))
    for q in (path, path | across(five[1], five[3])):
        result.extend(unions([clique(t) for t in five], q))
    assert len(result) == 160
    return result


def old_actions():
    """The four specified Wu--Peng actions with their own mark on edge 01."""
    expected = [(76, "link", 2, 12, 1152), (77, "link", 2, 10, 288),
                (333, "root", 2, 8, 96), (58, "del", 7, 8, 144)]
    assert len(DATA["actions"]) == len(expected)
    for (number, state, p, gen), exp in zip(DATA["actions"], expected):
        coords = orbits([tuple(map(int, g)) for g in gen])
        mark = edge(0, 1)
        if state != "root":
            coords.remove(mark)
        assert (number, state, p, len(coords)) == exp[:4]
        yield number, state, p, coords, unions(coords, mark if state == "link" else 0), exp[4]


def free66():
    atlas = representatives(g for _, _, _, _, cube, _ in old_actions() for g in cube)
    lower = [G12, W] + CUT_COMPLEMENTS[:4]
    upper = [G14, G15] + [FULL ^ c for c in CUT_COMPLEMENTS[:4]]
    assert not any(covered(g, lower) for g in upper)
    result = [g for g in atlas if not covered(g, lower) and
              not any(embeds(h, g) for h in upper)]
    assert len(result) == 66
    return result


def raw():
    local, free = local160(), free66()
    for graphs in (local, free, EULER):
        # Test actual values by direct embedding, including the smaller sample.
        counts = [sum(covered(g, hosts) for g in graphs) for hosts in (B16, B33)]
        assert counts == [0, 0]
        print("raw inputs", len(graphs), "accepted by B16 and B33", *counts)
    numbers = [len(representatives(q)) for q in
               (local, free, EULER, free + EULER, local + free + EULER)]
    assert numbers == [136, 66, 404, 404, 460]
    print("types: local, free, Euler, free+Euler, all", *numbers)
    # Additional endpoint checks, including the graph with an eight-edge
    # star and one extra leaf, and the specified 26-edge graph.
    star = sum(edge(0, j) for j in range(1, 9)) | edge(8, 9)
    veto = 0x1FFFB0C26463
    assert veto.bit_count() == 26
    assert not covered(star, B33) and not covered(veto, B33)


@lru_cache(32768)
def yes(g):
    # ten.seeds() checks the cut endpoints justifying both shortcuts.
    if not connected(g):
        return True
    if not connected(FULL ^ g):
        return False
    return covered(g, B33)


def block(k, expected):
    """Fill the moving block to a clique, keeping only common outside neighbors."""
    count = live = 0
    for h in B33:
        adj = neighbors(h)
        for vertices in combinations(range(10), k):
            count += 1
            common = 1023
            for i in vertices:
                common &= adj[i]
            if not common:
                continue  # The completed graph is disconnected.
            outside = sum(b for (i, j), b in BITS.items()
                          if i not in vertices and j not in vertices and h & b)
            stars = sum(edge(i, j) for i in vertices for j in bits(common))
            completed = clique(vertices) | outside | stars
            live += int(connected(completed))
            assert yes(completed)
    assert (count, live) == expected
    print("fill block", k, "choices", count, "connected completions", live)


def free_coordinates(name, generators, inside, relabelings, expected):
    """Compare both endpoints in the internal coordinates for every exterior."""
    coords = orbits(generators)
    inner = [g for g in coords if g & inside]
    outer = [g for g in coords if not g & inside]
    assert inner and sum(inner) == inside
    moves = []
    for p in relabelings:
        assert rename(inside, p) == inside
        columns = [1 << outer.index(rename(g, p)) for g in outer]
        assert sorted(columns) == [1 << i for i in range(len(outer))]
        moves.append(unions(columns))
    outside = unions(outer)
    seen = bytearray(len(outside))
    n = active = 0
    for i, g in enumerate(outside):
        if seen[i]:
            continue
        n += 1
        seen[i] = 1
        orbit = [i]
        for j in orbit:
            for move in moves:
                q = move[j]
                if not seen[q]:
                    seen[q] = 1
                    orbit.append(q)
        if yes(g):
            if connected(g) and connected(FULL ^ g):
                active += len(orbit)
            assert yes(g | inside)
    summary = (len(inner), len(outer), n, active)
    assert all(seen) and summary == expected
    print(name, "internal, external, representatives, active exteriors", *summary)


def cones():
    swaps = [perm(f"{i}{i+1}") for i in (0, 2, 4, 6, 8)]
    transpositions = [perm(f"{i}{i+2}", f"{i+1}{i+3}") for i in (0, 2, 4, 6)]
    pairs = [edge(i, i + 1) for i in (0, 2, 4, 6, 8)]
    free_coordinates("Q4", swaps[:4], sum(pairs[:4]), transpositions[:3] + [perm("89")],
                     (4, 15, 1144, 336))
    free_coordinates("Q5", swaps, sum(pairs), transpositions, (5, 10, 34, 0))
    generators = [perm("01", "23"), perm("02", "13")] + swaps[2:]
    free_coordinates("four-block", generators, clique(range(4)) | sum(pairs[2:]),
                     transpositions[2:], (6, 6, 20, 0))
    relabel = [perm("67"), perm("78"), perm("89"), perm("03", "14", "25"),
               perm("345"), perm("12", "45")]
    free_coordinates("two triples", [perm("012", "345")],
                     clique(range(3)) | clique(range(3, 6)), relabel, (2, 17, 2288, 7776))
    block(3, (3960, 745))
    block(5, (8316, 47))


def betti(faces, prime):
    """Ranks of the augmented simplex boundaries in all degrees."""
    pivots = {}
    answer = Counter()
    for x in sorted(faces):
        degree = x.bit_count() - 1
        answer[degree] += 1
        col = {x ^ (1 << v): (-1) ** i % prime for i, v in enumerate(bits(x))}
        assert all(y in faces for y in col)
        while col:
            row = max(col)
            if row not in pivots:
                inv = pow(col[row], -1, prime)
                pivots[row] = {k: c * inv % prime for k, c in col.items()}
                answer[degree] -= 1
                answer[degree - 1] -= 1
                break
            scale = col[row]
            for k, c in pivots[row].items():
                v = (col.get(k, 0) - scale * c) % prime
                if v:
                    col[k] = v
                else:
                    col.pop(k, None)
    assert all(v >= 0 for v in answer.values())
    return dict(sorted((k, v) for k, v in answer.items() if v))


def faces(cube):
    accepted = set()
    classes = {}
    for i, g in enumerate(cube):
        items = classes.setdefault(signature(g), [])
        for h, value in items:
            if embeds(g, h):
                break
        else:
            value = yes(g)
            items.append((g, value))
        if value:
            accepted.add(i)
    return accepted


def restrict(family, known, present):
    return {x ^ present for x in family if x & known == present}


def small():
    for number, state, p, coords, cube, count in old_actions():
        accepted = faces(cube)
        assert len(accepted) == count and not betti(accepted, p)
        assert accepted == {i for i, g in enumerate(cube) if covered(g, B16)}
        print("action", number, state, "prime", p, "orbits", len(coords), "faces", count)

    for p, generator, expected in [(5, perm("01234", "56789"), (9, 136, 0)),
                                   (7, perm("0123456"), (9, 208, 3)),
                                   (3, perm("012", "345", "678"), (15, 6562, 0))]:
        coords = orbits([generator])
        accepted = faces(unions(coords))
        fixed = [1 << j for j, g in enumerate(coords) if g.bit_count() == 1]
        assert (len(coords), len(accepted), len(fixed)) == expected
        assert not betti(accepted, p)
        print("prime", p, "orbits", len(coords), "faces", len(accepted), "root acyclic")
        for k in range(1, len(fixed) + 1):
            count = 0
            for mark in combinations(fixed, k):
                for present in unions(mark):
                    count += 1
                    assert not betti(restrict(accepted, sum(mark), present), p)
            assert count == [0, 6, 12, 8][k]
            print("fixed edges", k, "acyclic states", count)
        if p == 3:
            for name, g, rank in [("triangle", clique(range(3)), 36),
                                  ("star", sum(edge(i, 9) for i in range(3)), 0),
                                  ("matching", sum(edge(i, i + 3) for i in range(3)), 3)]:
                m = 1 << coords.index(g)
                result = [betti(restrict(accepted, m, u), 3) for u in (0, m)]
                assert result == ([{3: rank}] * 2 if rank else [{}, {}])
                print("triple C3", name, "absent, present", *result)


def verify():
    raw()
    cones()
    small()

