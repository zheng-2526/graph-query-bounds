"""Run the offline ten-vertex checks. No network or third-party Python packages."""

import argparse
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path
from shutil import which
from subprocess import run
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit("Assertions must be enabled. Run python -I -B verify.py without -O.")
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import cycles
import fixed
import marked
import ten
from ten import B16, B33, BITS, FULL, G15, circ, connected, embeds, neighbors, rename


def branch_comparisons():
    """Finite parts of the two comparisons outside the distinguished branch."""
    hosts = [g for g in B16 if connected(g)]
    degree = max(row.bit_count() for g in hosts for row in neighbors(g))
    size = max(g.bit_count() for g in hosts)
    assert (len(hosts), degree, size) == (12, 5, 25)
    print("B16 connected hosts, maximum degree, maximum size", len(hosts), degree, size)

    # One degree-eight center, its unique non-neighbor, and the middle vertex
    # on the two-edge tail. The other seven vertices have arbitrary edges.
    scorpions = 10 * 9 * 8 * (1 << comb(7, 2))
    assert scorpions == 1509949440

    # Use the stabilizer of 0. Translations preserve G15 and are transitive.
    host = FULL ^ G15
    assert host.bit_count() == 30
    assert rename(host, [3 * i % 10 for i in range(10)]) == circ(1, 2, 4)
    edges = [(i, j) for (i, j), b in BITS.items() if b & G15]
    lookup = [[int(i != j and bool(BITS[min(i, j), max(i, j)] & G15))
               for j in range(10)] for i in range(10)]
    hist = Counter()
    for tail in permutations(range(1, 10)):
        p = (0,) + tail
        hist[len(edges) - sum(lookup[p[i]][p[j]] for i, j in edges)] += 1
    first = [hist[i] for i in range(5)]
    assert sum(hist.values()) == factorial(9) and first == [2, 0, 30, 100, 380]
    # Two permutations for each host, then divide by two for unordered pairs.
    overlap = sum(hist[i] * comb(30 - i, 26) for i in range(1, 5))
    assert overlap == 4 * 3605
    even = factorial(9) // hist[0] * (comb(30, 26) - overlap // 4)
    assert even == 4318272000
    print("G15 losses 0 through 4", *first)
    print("26-edge lower bound", even, "scorpion count", scorpions)
    return even, scorpions


def c_output(exe, hosts, tagged=False):
    data = " ".join(f"{g:012x}" for g in hosts)
    command = [str(exe)] + (["tags"] if tagged else [])
    return run(command, check=True, text=True, input=data, stdout=-1).stdout.splitlines()


def ordinary(exe, name, hosts, expected):
    rows = [tuple(map(int, line.split())) for line in c_output(exe, hosts)]
    largest = max(g.bit_count() for g in hosts if connected(g))
    assert [r[0] for r in rows] == list(range(largest, 8, -1))
    assert all(0 < count <= weight <= factorial(10) * count for _, count, weight in rows)
    n = sum(count for _, count, _ in rows)
    # Disconnected inputs are all accepted and have signed sum 9!.
    e = factorial(9) + sum((-1) ** m * weight for m, _, weight in rows)
    assert (n, e) == expected
    print(name, "edges, connected types, connected labelled graphs")
    for row in rows:
        print(*row)
    print(name, "connected types", n, "ordinary signed sum", e)
    return e


def minimum_unions(exe, groups, e):
    """All tuples of choices, weighted once per type hit, even on overlaps."""
    labels, hosts = {}, []
    for name, seq in groups.items():
        labels[name] = [1 << (len(hosts) + j) for j in range(len(seq))]
        hosts.extend(seq)
    assert len(hosts) == 41
    freq = Counter()
    for row in c_output(exe, B16 + hosts, tagged=True):
        tag, weight = row.split()
        mask = int(tag, 16)
        assert 0 < mask < (1 << len(hosts)) and factorial(10) % int(weight) == 0
        freq[mask] += int(weight)

    def cost(mask):
        return sum(weight for tag, weight in freq.items() if tag & mask)

    expected = [
        ("F", 12, 160624800, 575442000),
        ("FS", 72, 186480000, 627152400),
        ("FTS", 1080, 328154400, 910501200),
        ("FG", 96, 339494400, 933181200),
        ("FGT", 1440, 502714800, 1259622000),
        ("FGTS", 8640, 507024000, 1268240400),
    ]
    print("lists, tuples, minimum odd additions, distance, one minimizing tuple")
    for name, count, target, d in expected:
        candidates = product(*(labels[letter] for letter in name))
        costs = [(cost(sum(choice)), choice) for choice in candidates]
        best, chosen = min(costs)
        distance = -e + 2 * best
        assert (len(costs), best, distance) == (count, target, d)
        witnesses = [hosts[bit.bit_length() - 1] for bit in chosen]
        if name == "FGTS":
            assert embeds(witnesses[2], witnesses[3]) and embeds(witnesses[3], witnesses[2])
        print(name, count, best, distance, *(f"{g:012x}" for g in witnesses))


def counts(compiler, groups, even, scorpions):
    with TemporaryDirectory() as work:
        exe = Path(work) / ("ten.exe" if sys.platform == "win32" else "ten")
        run([compiler, "-O3", "-std=c11", str(HERE / "ordinary.c"), "-o", str(exe)],
            check=True)
        e = ordinary(exe, "B16", B16, (55588, -254192400))
        ordinary(exe, "B33", B33, (133429, 326138400))
        minimum_unions(exe, groups, e)
    assert (2 * even + e, scorpions - e) == (8382351600, 1764141840)
    print("distance with zero ordinary signed sum, dual and scorpion cases",
          2 * even + e, scorpions - e)


def check(compiler):
    ten.seeds()
    groups = cycles.verify()
    even, scorpions = branch_comparisons()
    fixed.verify()
    marked.verify()
    print("CORE PASS")
    if compiler is not None:
        counts(compiler, groups, even, scorpions)
        print("FULL PASS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--core-only", action="store_true", help="skip C enumeration")
    options.add_argument("--cc", help="C compiler executable, default gcc or clang")
    args = parser.parse_args()
    compiler = None
    if not args.core_only:
        compiler = args.cc or which("gcc") or which("clang")
        if not compiler:
            parser.error("gcc or clang required for full verification")
    expected = (HERE / "expected.txt").read_text(encoding="ascii").splitlines()
    if args.core_only:
        expected = expected[:expected.index("CORE PASS") + 1]
    buffer = StringIO()
    with redirect_stdout(buffer):
        check(compiler)
    observed = buffer.getvalue().splitlines()
    if expected != observed:
        from difflib import unified_diff
        print("\n".join(unified_diff(expected, observed, "expected", "computed", lineterm="")))
        raise SystemExit("Transcript mismatch.")
    print(buffer.getvalue(), end="")


if __name__ == "__main__":
    main()

