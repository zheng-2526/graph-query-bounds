"""Integer chains for (012)(345). Order signs by the 19 orbit coordinates."""

from collections import Counter
from itertools import combinations, permutations, product

from ten import (B16, B33, CUT_COMPLEMENTS, W, bits, clique, connected, covered, edge, embeds,
                 orbits, perm, representatives)

# A simplex is a 19-bit subset. The corresponding ten-vertex graph has 45 bits.
ORBITS = (
    [clique(range(3)), clique(range(3, 6))]
    + [edge(i, j) for i, j in combinations(range(6, 10), 2)]
    + [sum(edge(v, i) for v in block)
       for block in (range(3), range(3, 6)) for i in range(6, 10)]
    + [sum(edge(s, 3 + (s + t) % 3) for s in range(3)) for t in range(3)]
)
(a, b, e67, e68, e69, e78, e79, e89, A6, A7, A8, A9, B6, B7, B8, B9,
 M0, M1, M2) = [1 << i for i in range(19)]
A = {6: A6, 7: A7, 8: A8, 9: A9}
B = {6: B6, 7: B7, 8: B8, 9: B9}
M = [M0, M1, M2]
H = b | e69 | e79 | e89 | A6 | B8 | M0
J = e69 | e78 | A7 | B6 | M0 | M1
H_ADD = [a, e68, e78, A7, A8, A9, B6, B7, B9, M1]
J_ADD = [a, e68, A6, A8, A9, M2]
ALL = (1 << 19) - 1


def graph(face):
    assert 0 <= face <= ALL
    return sum(ORBITS[i] for i in bits(face))


def sign(t):
    return (-1) ** sum(i > j for i, j in combinations(t, 2))


def facets(face):
    for j, k in enumerate(bits(face)):
        yield face ^ (1 << k), (-1) ** j


def boundary(chain):
    out = Counter()
    for f, w in chain.items():
        for sf, s in facets(f):
            out[sf] += s * w
    return {f: w for f, w in out.items() if w}


def leaf_edge(i, w):
    return 1 << ORBITS.index(edge(i, w))


def pendant(w, t):
    """Y(w,t) = boundary of a chain in the ambient simplex."""
    leaves = sorted({6, 7, 8, 9} - {w})
    star = tuple(leaf_edge(i, w) for i in leaves)
    top = Counter()
    for i, j, k in permutations(leaves):
        for m, s in ((M0, 1), (M[t], -1)):
            simplex = (a, b, *star, A[i], B[j], m)
            top[sum(simplex)] += s * sign((i, j, k)) * sign(simplex)
    y = boundary(top)
    assert len(y) == 60 and not boundary(y)
    assert all(not f & e67 and embeds(graph(f), W) for f in y)
    return y


def check_side(f, side):
    """Crossing edges for this five-five partition must be a matching."""
    side = set(map(int, side))
    crossings = [(u, v) for u in side for v in set(range(10)) - side
                 if graph(f) & edge(u, v)]
    assert len(side) == 5
    assert len({v for pair in crossings for v in pair}) == 2 * len(crossings)


def extension_list(f, additions, banned):
    """Check both coverage and irredundancy up to isomorphism."""
    out = [graph(f | z) for z in additions]
    all_faces = [graph(f | (1 << j)) for j in bits(ALL ^ (f | banned))]
    assert set(out) <= set(all_faces)
    assert len(representatives(out)) == len(out)
    assert all(any(g.bit_count() == h.bit_count() and embeds(g, h) for h in out)
               for g in all_faces)
    assert not any(covered(g, B16) for g in out)
    return out


def cycle_at(top, allowed_cuts, banned):
    z = boundary({top: 1})
    assert top.bit_count() == len(z) == 7 and not boundary(z)
    hosts = [W] + CUT_COMPLEMENTS[:allowed_cuts]
    assert all(not f & banned and covered(graph(f), hosts) for f in z)
    return z


def hand_checks():
    assert sorted(ORBITS) == sorted(orbits([perm("012", "345")]))
    assert graph(H) == 0x1A2253182824 and graph(J) == 0x0608842A584C
    check_side(H | e67, "12679")
    for z, side in [(b, "01256"), (e69, "01267"), (e79, "01267"), (e89, "01269")]:
        check_side((H ^ z) | a, side)
    ten = extension_list(H, H_ADD, e67)
    pairs = list(product((8, 9), (1, 2)))
    cycles = [pendant(*pair) for pair in pairs]
    # The base cycle avoids all three leaf edges, even if two are banned.
    assert all(not f & (e67 | e68 | e78) for f in cycles[2])
    assert cycles[2][H] % 3
    targets = []
    for w, t in pairs:
        star = sum(leaf_edge(i, w) for i in range(6, 10) if i != w)
        f = b | star | A6 | B[17 - w] | M[t]
        targets.append(f)
        for j in bits(ALL ^ (f | e67)):
            g = graph(f | (1 << j))
            assert any(g.bit_count() == h.bit_count() and embeds(g, h) for h in ten)
    matrix = [[y.get(f, 0) for f in targets] for y in cycles]
    assert all(bool(matrix[i][j] % 3) == (i == j) for i in range(4) for j in range(4))
    check_side(J | e89, "03469")
    check_side((J ^ M0) | a, "01237")
    check_side((J ^ M1) | a, "01257")
    six = extension_list(J, J_ADD, e67 | e89)
    z = cycle_at(J | a, 2, e67 | e89)
    assert z[J] % 3
    print("H and J extension types", len(ten), len(six))
    print("Y terms", len(cycles[2]), "four pairings", matrix)
    return cycles[2], z, six


def support(name, cochain, banned, cycle, expected, explicit=None):
    """Enumerate every candidate, including those with cancelling contributions."""
    degree = next(iter(cochain)).bit_count()
    assert all(f.bit_count() == degree and not f & banned for f in cochain)
    assert all(f.bit_count() == degree for f in cycle)
    pairing = sum(w * cycle.get(f, 0) for f, w in cochain.items())
    counts = Counter()
    supp = []
    for subset in combinations(bits(ALL ^ banned), degree + 1):
        face = sum(1 << k for k in subset)
        v = sum(s * cochain.get(h, 0) for h, s in facets(face))
        counts[v] += 1
        if v % 3:
            supp.append(face)
    if explicit is not None:
        assert set(supp) == explicit
    assert set(counts) <= {-1, 0, 1}
    if name == "T":
        assert counts[-1] == counts[1] == 56
    types = representatives(map(graph, supp))
    summary = (len(cochain), pairing, len(supp), len(types))
    assert summary == expected
    assert not any(covered(g, B16) for g in types)
    print(name, "terms, pairing, support, types", *summary)
    return types


def small_subgraphs(ten, six):
    rows = [
        (ten, 0x1A2050408080, [5, 6, 7, 9]),
        (ten, 0x1A0000386864, [4, 5, 7, 8]),
        (ten, 0x1A0043002A26, [1, 10]),
        (ten, 0x1B2243080804, [2, 3]),
        (six, 0x0600002A6868, [3, 5, 6]),
        (six, 0x0608040A4A4A, [1, 4]),
        (six, 0x0600801A6060, [2, 3]),
    ]
    sizes = []
    for hosts, g, positions in rows:
        assert connected(g) and not covered(g, B16)
        assert [j for j, h in enumerate(hosts, 1) if embeds(g, h)] == positions
        sizes.append(g.bit_count())
    for hosts in (ten, six):
        assert all(any(embeds(g, h) for family, g, _ in rows if family == hosts) for h in hosts)
    assert sizes == [9, 12, 12, 12, 11, 12, 10]
    print("small subgraphs in H and J lists, edge counts", *sizes)


def link_check():
    """Link graph for a SINGLE moving triple. Use 45-bit masks throughout."""
    triangle = clique(range(3))
    stars = {j: sum(edge(i, j) for i in range(3)) for j in range(3, 10)}
    links = {"a": triangle, **{f"A{j}": g for j, g in stars.items()}}
    links.update({f"{i}{j}": edge(i, j) for i, j in combinations(range(3, 10), 2)})
    assert sorted(links.values()) == sorted(orbits([perm("012")]))
    R = sum(links[t] for t in "A3 37 47 48 49 56 57 89".split())
    top = R | triangle | links["46"]
    assert not covered(top, B16)
    for f in links.values():
        if f & top:
            assert covered(top ^ f, [W, CUT_COMPLEMENTS[3]])
    vertices = {s: g for s, g in links.items() if not g & R and covered(R | g, B16)}
    adj = {s: {t for t in vertices if s != t and covered(R | g | vertices[t], B16)}
           for s, g in vertices.items()}

    def component(start, banned=None):
        found = {start}
        todo = [start]
        for s in todo:
            for t in adj[s]:
                if t != banned and t not in found:
                    found.add(t)
                    todo.append(t)
        return found

    assert len(vertices) == len(component("46")) == 15 and {"46", "a"} <= adj["45"]
    left = component("46", "45")
    right = component("a", "45")
    assert left == set("35 38 39 46 67 68 69".split())
    assert right == set("a A6 36 58 59 78 79".split())
    assert all(right - {s} <= adj[s] for s in right)
    print("single C3 link vertices", len(vertices), "components after deleting 45", len(left), len(right))


def verify():
    y, z, six = hand_checks()

    C = a | b | e89 | A7 | B6 | M0
    U = [e69, e78, A8, B9]
    V = [e68, e79, A6, A9, B7, B8, M1, M2]
    phi = {C | u: (-1) ** (C & (u - 1)).bit_count() for u in U}
    four = support("F", phi, e67, y, (4, 1, 32, 12),
                   {C | u | v for u in U for v in V})

    R = e89 | A7 | B6 | M1
    L = R | e68 | M0 | a
    check_side(L ^ a, "01479")
    check_side(L ^ M0, "01237")
    check_side(L ^ M1, "01237")
    P = [a, b, A6, B7]
    Q = [e68, e69, e78, e79, A8, A9, B8, B9]
    psi = {R | u | m: (1 if u in (a, b) else -1) * (1 if m == M0 else -1)
           for u in P for m in (M0, M2)}
    eight = support("G", psi, e67, cycle_at(L, 3, e67), (8, -1, 64, 8),
                    {R | u | m | v for u in P for m in (M0, M2) for v in Q})

    R1 = A7 | B6 | M1
    pairs = [(e69, e78, 1), (e68, e79, -1), (e68, e69, -1), (e78, e79, -1),
             (e69, A8, -1), (e68, A9, 1), (e79, B8, 1), (e78, B9, -1)]
    eta = {R1 | u | v | m: c * (1 if m == M0 else -1)
           for u, v, c in pairs for m in (M0, M2)}
    sixteen = support("T", eta, e67 | e89, z, (16, 1, 112, 15))
    assert Counter(g.bit_count() for g in sixteen) == {17: 9, 19: 6}
    ten = [graph(H | u) for u in H_ADD]
    assert len(representatives(ten + six + four + eight + sixteen)) == 46
    kept = [sum(covered(g, B33) for g in seq) for seq in (ten, six, four, eight, sixteen)]
    assert kept == [3, 1, 5, 2, 1]
    print("B33 accepted types H J F G T", *kept)
    small_subgraphs(ten, six)
    link_check()
    return {"F": four, "G": eight, "T": sixteen, "S": six}

