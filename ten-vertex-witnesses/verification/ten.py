"""Ten-vertex graphs. All embeddings are spanning and allow extra host edges."""

from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "graphs.json").read_text(encoding="ascii"))
E = tuple(combinations(range(10), 2))
BITS = {e: 1 << i for i, e in enumerate(E)}
FULL = (1 << len(E)) - 1
VERTICES = (1 << 10) - 1


def masks(name, size):
    result = [int(s, 16) for s in DATA[name]]
    assert len(result) == len(set(result)) == size
    assert all(0 < g < FULL for g in result)
    return result


B16 = masks("B16", 16)
B33 = masks("B33", 33)
EULER = masks("euler404", 404)


def edge(i, j):
    return BITS[min(i, j), max(i, j)]


def clique(vertices):
    return sum(edge(i, j) for i, j in combinations(vertices, 2))


def circ(*distances):
    return sum(bit for (i, j), bit in BITS.items()
               if min(j - i, 10 + i - j) in distances)


G12, G13, G14, G15, W = [circ(*s) for s in ((1, 2), (1, 3), (1, 4), (1, 5), (2, 4, 5))]
CUT_COMPLEMENTS = [clique(range(k)) | clique(range(k, 10)) for k in range(1, 6)]


def bits(s):
    while s:
        bit = s & -s
        yield bit.bit_length() - 1
        s ^= bit


def unions(coords, base=0):
    """The index is the mask of chosen coordinates, least significant first."""
    out = [base]
    for c in coords:
        out.extend([x | c for x in out])
    return out


def perm(*cycles):
    out = list(range(10))
    for cycle in cycles:
        seq = list(map(int, cycle))
        for i, j in zip(seq, seq[1:] + seq[:1]):
            out[i] = j
    assert sorted(out) == list(range(10))
    return tuple(out)


def rename(g, p):
    return sum(edge(p[i], p[j]) for i, j in E if g & BITS[i, j])


def orbits(generators):
    maps = []
    for p in generators:
        assert sorted(p) == list(range(10))
        maps.append(tuple(edge(p[i], p[j]) for i, j in E))
    out = []
    free = FULL
    while free:
        s = free & -free
        previous = 0
        while s != previous:
            previous = s
            for m in maps:
                s |= sum(m[k] for k in bits(s))
        assert not s & ~free
        out.append(s)
        free ^= s
    return out


@lru_cache(32768)
def neighbors(g):
    out = [0] * 10
    for k in bits(g):
        i, j = E[k]
        out[i] |= 1 << j
        out[j] |= 1 << i
    return tuple(out)


@lru_cache(32768)
def connected(g):
    adj = neighbors(g)
    seen = 1
    todo = 1
    while todo:
        v = (todo & -todo).bit_length() - 1
        todo ^= 1 << v
        todo |= adj[v] & ~seen
        seen |= adj[v]
    return seen == VERTICES


@lru_cache(16384)
def profile(g):
    adj = neighbors(g)
    degrees = tuple(map(int.bit_count, adj))
    local = tuple(tuple(sorted((degrees[k] for k in bits(row)), reverse=True))
                  for row in adj)
    return degrees, local


def signature(g):
    return tuple(sorted(zip(*profile(g))))


@lru_cache(65536)
def embeds(g, h):
    """Match distinct vertices. Degree tests can only remove impossible images."""
    if not g & ~h:
        return True
    if g.bit_count() > h.bit_count():
        return False
    d, a = profile(g)
    e, b = profile(h)
    if any(x > y for x, y in zip(sorted(d), sorted(e))):
        return False
    source, host = neighbors(g), neighbors(h)
    # Distinct twins can be exchanged while fixing every other vertex.
    twins = [sum(1 << j for j in range(10)
                 if (host[i] ^ host[j]) & ~((1 << i) | (1 << j)) == 0)
             for i in range(10)]
    allowed = [sum(1 << j for j in range(10)
                   if d[i] <= e[j] and all(u <= v for u, v in zip(a[i], b[j])))
               for i in range(10)]

    def visit(todo, choices):
        if not todo:
            return True
        i = min(bits(todo), key=lambda v: (choices[v].bit_count(), -d[v]))
        rest = todo ^ (1 << i)
        targets = choices[i]
        while targets:
            j = (targets & -targets).bit_length() - 1
            targets &= ~twins[j]
            new = choices.copy()
            for k in bits(rest):
                # A host has no loop, so both cases also remove j.
                new[k] &= host[j] if source[i] >> k & 1 else ~(1 << j)
                if not new[k]:
                    break
            else:
                if visit(rest, new):
                    return True
        return False

    return all(allowed) and visit(VERTICES, allowed)


def covered(g, hosts):
    return any(embeds(g, h) for h in hosts)


def representatives(graphs):
    """One graph per type. Inside a signature bucket edge counts are equal."""
    buckets = {}
    for g in graphs:
        group = buckets.setdefault(signature(g), [])
        if not covered(g, group):
            group.append(g)
    return sorted(g for group in buckets.values() for g in group)


def seeds():
    assert W == FULL ^ G13
    assert G12 in B16 and W in B16
    assert all(covered(g, B33) for g in B16)
    for name, sample in (("B16", B16), ("B33", B33)):
        assert all(not embeds(g, h) for g in sample for h in sample if g != h)
        # Includes every disconnected graph and rejects every graph with
        # disconnected complement. This justifies the shortcuts in fixed.py.
        assert all(covered(c, sample) for c in CUT_COMPLEMENTS)
        assert not any(covered(FULL ^ c, sample) for c in CUT_COMPLEMENTS)
        assert not any(covered(g, sample) for g in (G13, G14, G15))
        print(name, "maximal types", len(sample), "cut pairs checked", 5)
    print("B16 contained in B33")

