"""Verify the five-query supplement with Python 3.10+ and a C11 compiler."""
import argparse
import io
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from contextlib import redirect_stdout
from itertools import combinations, product
from math import comb, factorial, gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
EDGES = tuple(f"{i}{j}" for i, j in combinations(range(10), 2))
BIT = {e: 1 << i for i, e in enumerate(EDGES)}
GROUP = factorial(10)
MARKS = {
    "o": "", "e": "01", "v": "01 02", "d": "01 23",
    "T": "01 02 12", "S": "01 02 03", "p": "01 12 23",
    "u": "01 02 34", "r": "01 23 45",
    "A": "01 23 45 06", "B": "01 23 45 02", "C": "01 23 45 67",
    "L": "01 23 45 67 08", "R": "01 23 45 67 02", "D": "01 23 45 67 89",
}
LABELS = {key: tuple(s.split()) for key, s in MARKS.items()}
MATCHING = LABELS["r"]
SPARE = tuple(e for e in EDGES if e not in MATCHING)

# For t absent matching edges: fourth query, fifth queries on 0 and 1,
# and the corresponding pairs of (absent, present) values of U = -E.
PLAN = [
    ("06", ("24", "12"), ((30, 6), (54, 6))),
    ("02", ("04", "04"), ((-6, -42), (-42, -6))),
    ("67", ("02", "08"), ((80, 16), (-6, 6))),
    ("02", ("14", "14"), ((-78, 0), (0, -18))),
]

def mask(seq):
    assert len(seq) == len(set(seq))
    return sum(BIT[e] for e in seq)


def subsets(seq):
    for i in range(len(seq) + 1):
        yield from combinations(seq, i)


def graph(g):
    rows = [set() for _ in range(10)]
    for e, bit in BIT.items():
        if g & bit:
            i, j = map(int, e)
            rows[i].add(j)
            rows[j].add(i)
    seen = {0}
    for _ in range(9):
        seen.update({j for i in seen for j in rows[i]})
    labels = tuple(sorted((len(row), tuple(sorted(len(rows[j]) for j in row)))
                          for row in rows))
    return len(seen) == 10, max(map(len, rows)), labels


def isolated_acceptance(added):
    """One asymmetric accepted input with all single-edge changes rejected."""
    g = 0x028ec34c4a38
    assert added[15] == g
    signatures = {graph(h)[2] for h in added}
    for bit in BIT.values():
        h = g ^ bit
        connected, degree, signature = graph(h)
        assert connected and degree >= 7 and h.bit_count() >= 17
        assert signature not in signatures
    print(f"Isolated accepted input {g:012x}, 45 rejected neighbors")


def read_inputs():
    def parse(s):
        assert re.fullmatch("[0-9a-f]{12}", s) and int(s, 16) < 1 << 45
        return int(s, 16)

    def lines(name):
        return (HERE / name).read_text(encoding="ascii").splitlines()

    hosts = list(map(parse, lines("b33.txt")))
    additions = list(map(parse, lines("both1802.txt")))
    assert (len(hosts), len(additions)) == (33, 1802)
    # The two cliques on either side of every cut are accepted.
    for k in range(1, 6):
        def inside(side):
            return mask([e for e in EDGES if (e[0] in side) == (e[1] in side)])
        assert any(inside(s) & ~g == 0 for s in combinations("0123456789", k)
                   for g in hosts)

    # These two bounds exclude every added swap partner from B+.
    assert max(deg for yes, deg, _ in map(graph, hosts) if yes) == 6
    assert max(g.bit_count() for g in additions) == 16

    swaps = []
    layers = Counter()
    for row in lines("swaps143.tsv"):
        old, new = map(parse, row.split("\t"))
        assert old.bit_count() == new.bit_count() >= 17
        layers[old.bit_count()] += 1
        swaps.extend((old, new))
    assert len(swaps) == 286
    assert [layers[j] for j in range(17, 26)] == [8, 40, 14, 24, 16, 20, 17, 3, 1]
    print("Swaps by edge count", *sorted(layers.items()))
    isolated_acceptance(swaps[1::2])
    return hosts + additions + swaps


def census(compiler):
    # Request the shape of every subset needed below, including all
    # choices of two more queries after the fixed matching.
    marks = list(LABELS.values())
    marks.extend((*MATCHING, e, f) for e, f in combinations(SPARE, 2))
    requested = sorted({mask(s) for mark in marks for s in subsets(mark)})
    data = "".join(f"{g:012x}\n" for g in read_inputs() + requested)
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work) / "census.exe"
        subprocess.run([compiler, "-std=c11", "-O3", str(HERE / "census.c"),
                        "-o", str(binary)], check=True)
        result = subprocess.run([str(binary)], input=data, text=True,
                                check=True, stdout=subprocess.PIPE)

    lines = iter(result.stdout.splitlines())
    for expected in ("connected 133429 1802", "rigid pairs 143"):
        line = next(lines)
        assert line == expected
        print(line)
    print("shape id mask placements step disconnected B+ change X")
    plus, example, step = {}, {}, {}
    count, weighted_change = Counter(), Counter()
    for i in range(1, 47):
        line = next(lines)
        tag, index, rep, *fields = line.split()
        assert (tag, int(index)) == ("shape", i)
        n, q, dc, b, delta, x = map(int, fields)
        assert n * q == GROUP and delta % q == 0 and b + delta == x
        k = int(rep, 16).bit_count()
        count[k] += 1
        weighted_change[k] += n * delta
        plus[i], example[i], step[i] = b, x, q
        print(line)
    assert [count[j] for j in range(6)] == [1, 1, 2, 5, 11, 26]
    assert not any(weighted_change.values())
    ids = {}
    for g in requested:
        tag, index = next(lines).split()
        assert tag == "id" and int(index) in plus
        ids[g] = int(index)
    assert next(lines, None) is None
    return ids, step, plus, example


def coefficients(ids, present, absent):
    """Linear form for E in the m values, or equivalently U in their negatives."""
    result = Counter()
    for s in subsets(absent):
        result[ids[mask((*present, *s))]] += (-1) ** len(s)
    return result


def evaluate(c, values):
    return sum(a * values[i] for i, a in c.items())


def touch(e, old, absent):
    met = {f for f in old if set(e) & set(f)}
    return len(met), len(met.intersection(absent))


# Coefficients of the fourth-query formulas. Within each row, the key
# counts all old edges touched and the absent ones among them.
FOURTH = [
    {(1, 0): {"A": 1}, (2, 0): {"B": 1}},
    {(1, 1): {"A": 1, "r": -1}, (1, 0): {"A": 1, "u": -1},
     (2, 1): {"B": 1, "u": -1}, (2, 0): {"B": 1, "p": -1}},
    {(1, 1): {"A": 1, "r": -1, "u": -1}, (1, 0): {"A": 1, "u": -2, "v": 1},
     (2, 2): {"B": 1, "u": -2}, (2, 1): {"B": 1, "u": -1, "p": -1, "v": 1}},
    {(1, 1): {"A": 1, "r": -1, "u": -2, "v": 1},
     (2, 2): {"B": 1, "u": -2, "p": -1, "v": 2}},
]
FIFTH = {
    (0, 0): {"D": 1, "C": -2, "r": 1},
    (1, 1): {"L": 1, "C": -1, "A": -1, "r": 1},
    (1, 0): {"L": 1, "A": -2, "u": 1},
    (2, 2): {"R": 1, "A": -2, "r": 1},
    (2, 1): {"R": 1, "A": -1, "B": -1, "u": 1},
    (2, 0): {"R": 1, "B": -2, "p": 1},
}


def check_formulas(ids, step, plus):
    code = {k: ids[mask(seq)] for k, seq in LABELS.items()}
    name = {i: k for k, i in code.items()}
    assert len(name) == len(code)
    q = {k: step[i] for k, i in code.items()}
    s = {k: -plus[i] for k, i in code.items()}
    assert all(s[k] == 0 for k in "oevd")
    assert [q[k] for k in "oevd"] == [3628800, 80640, 10080, 5760]
    assert [(q[k], s[k] % q[k]) for k in "rupABCLRD"] == [
        (1152, 96), (480, 180), (1440, 810), (96, 60), (96, 36),
        (768, 192), (96, 66), (32, 4), (3840, 3360)]

    # For each of the five uncolored triples take the gcd over all subshapes.
    for key in "TSpur":
        edges = LABELS[key]
        d = gcd(*(step[ids[mask(a)]] for a in subsets(edges)))
        distance = min(s[key] % d, -s[key] % d)
        assert distance >= (96 if key == "r" else 180)
        for neg in subsets(edges):
            pos = tuple(e for e in edges if e not in neg)
            m = evaluate(coefficients(ids, pos, neg), plus)
            assert m == (-1) ** len(neg) * plus[code[key]]
            assert min(m % d, -m % d) == distance
        print("Triple", key, d, distance)

    def reduced(pos, neg, factor=1):
        c = coefficients(ids, pos, neg)
        return {name[i]: factor * a for i, a in c.items()
                if a and name[i] not in ("o", "e", "d")}

    seen = [set() for _ in range(4)]
    for neg in subsets(MATCHING):
        t = len(neg)
        pos = tuple(e for e in MATCHING if e not in neg)
        for e in SPARE:
            k, h = touch(e, MATCHING, neg)
            actual = reduced((*pos, e), neg, (-1) ** t)
            expected = FOURTH[t][k, h] if k else {"C": 1, "r": -t}
            assert actual == {i: a for i, a in expected.items() if a}
            seen[t].add((k, h))
    for t in range(4):
        assert seen[t] == set(FOURTH[t]) | {(0, 0)}
    print("Fourth query", 8 * 42, "positions", sum(map(len, seen)), "forms")

    # All four-matchings extending our first matching, every assignment
    # with two absences, and all remaining edges as the fifth query.
    seen = Counter()
    s.update(C=192, r=96)
    for f in SPARE:
        if touch(f, MATCHING, ())[0]:
            continue
        four = (*MATCHING, f)
        for neg in combinations(four, 2):
            pos = tuple(e for e in four if e not in neg)
            for e in SPARE:
                if e == f:
                    continue
                key = touch(e, four, neg)
                assert reduced((*pos, e), neg) == FIFTH[key]
                seen[key] += 1
    assert sum(seen.values()) == 6 * 6 * 41 and set(seen) == set(FIFTH)
    print("Fifth query", sum(seen.values()), "positions")
    for key, c in FIFTH.items():
        d = gcd(*(a * q[i] for i, a in c.items() if i not in ("r", "C")))
        residue = evaluate(c, s) % d
        distance = min(residue, d - residue)
        assert distance >= 6
        print("Fifth", *key, d, residue, distance)


def check_lower_bound():
    def penalty(y):
        z = y % 1440
        return min(1440 - z, max(0, z - 96))

    # The nearest alternatives to C=192 are -576 and 960. Further
    # translates can only increase the distance to the relevant interval.
    fresh = []
    for t in range(4):
        cost = min(max(0, -y, y - 96) + (6 if c == 192 and t in (1, 2) else 0)
                   for c in (-576, 192, 960) for y in [c - 96 * t])
        fresh.append(cost)
    assert fresh == [96, 6, 6, 96]

    # Keep the same residue tuple for all four rows and all answer strings.
    best = []
    for u in range(180, 1440, 480):
        rows = []
        for a, b in product(range(60, 1440, 96), range(36, 1440, 96)):
            s = dict(u=u, A=a, B=b, r=96, p=810, v=0)
            terms = []
            for t, forms in enumerate(FOURTH):
                alternatives = [penalty(evaluate(c, s)) for c in forms.values()]
                terms.append(min(fresh[t], *alternatives))
            rows.append(sum(comb(3, t) * value for t, value in enumerate(terms)))
        best.append(min(rows))
        print("Modulo 1440", u, len(rows), min(rows))
    assert best == [30, 18, 30]
    print("Uniform lower bound", 8 * 96 + 2 * min(best))


def check_equality(ids, example):
    def u(pos, neg):
        return -evaluate(coefficients(ids, pos, neg), example)

    assert [u(LABELS[k], ()) for k in "oevd"] == [0] * 4
    assert [u(LABELS[k], ()) for k in "uprABC"] == [-13740, 13770, 96, 60, -13692, 192]
    totals = [0] * 6
    for t, (e, choices, expected) in enumerate(PLAN):
        weight = comb(3, t)
        pos, neg = MATCHING[t:], MATCHING[:t]
        assert u(pos, neg) == 96 * (-1) ** t
        totals[3] += 96 * weight
        for bit, f in enumerate(choices):
            p = (*pos, e) if bit else pos
            n = neg if bit else (*neg, e)
            parent = u(p, n)
            children = u(p, (*n, f)), u((*p, f), n)
            assert children == expected[bit] and sum(children) == parent
            totals[4] += weight * abs(parent)
            totals[5] += weight * sum(map(abs, children))
            print("Prefix", t, e, bit, parent, f, *children)
    assert totals[3:] == [768, 768, 804]
    print("Equality prefix", *totals[3:])


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", choices=("gcc", "clang"))
    choice = parser.parse_args().cc
    cc = shutil.which(choice) if choice else (shutil.which("gcc") or shutil.which("clang"))
    if not cc:
        parser.error("GCC or Clang required")
    output = io.StringIO()
    with redirect_stdout(output):
        ids, step, plus, example = census(cc)
        check_formulas(ids, step, plus)
        check_lower_bound()
        check_equality(ids, example)
        print("FIVE QUERY PASS")
    if output.getvalue() != (HERE / "expected.txt").read_text(encoding="ascii"):
        raise RuntimeError("Verification transcript differs from expected.txt")
    print(output.getvalue(), end="")


if __name__ == "__main__":
    main()
