# Verifying the five-query bounds

[Mathematical argument](../README.md) · [Expected transcript](expected.txt) · [143 exchanges](swaps143.tsv)

Copy this directory as a unit. In it, run

~~~sh
python -I -B verify.py
~~~

Use Python 3.10 or later with assertions enabled and a C11 compiler on the executable search path. The program tries GCC, then Clang. To select one explicitly, append `--cc gcc` or `--cc clang`. It builds [census.c](census.c) in a temporary directory with `-O3 -std=c11`, so the temporary directory must permit execution. The run is serial and needs only the Python standard library, the compiler and the files here. No network access or search for candidate exchanges is needed.

[verify.py](verify.py) computes the results before comparing them with [expected.txt](expected.txt). Any failed assertion, compiler or program error, or transcript mismatch causes a nonzero exit. A successful run ends with `FIVE QUERY PASS`.

## Graph data

An edge set is encoded as a hexadecimal integer with 45 usable bits. From low to high the edges are `01 02 ... 09 12 ... 89` in lexicographic order. Every graph has ten vertices.

* [b33.txt](b33.txt) supplies the 33 generators of $B_{33}$. Take all spanning subgraphs of their relabelings.
* [both1802.txt](both1802.txt) supplies all 1,802 further types of $B_+$. Take each whole isomorphism class.
* [swaps143.tsv](swaps143.tsv) gives one pair per line, without a header. Starting from $B_+$, remove the entire left class and include the entire right class in each pair. This defines $X_0$.

## Rebuilding the signed sums

**Marked shapes.** The C program generates all shapes of up to five edges by adjoining an edge to each representative from the preceding size. Every shape arises this way by deleting one edge and relabeling. For each shape it traverses its orbit under the nine adjacent transpositions of vertices. Their action generates the whole symmetric group. For edge indices $i_1<\cdots<i_j$ starting at zero, the array index within size $j$ is

$$
\sum_{a=1}^{j}\binom{i_a}{a}.
$$

This is the rank in colexicographic order, obtained by grouping subsets by largest element and recursing. The orbit sizes sum to $\binom{45}{j}$ at every size. The numbers of shapes for sizes zero through five are 1, 1, 2, 5, 11 and 26.

**Connected inputs.** Starting from the generators, the program deletes edges one at a time and retains connected graphs up to isomorphism. Every connected target is reachable through connected intermediate graphs. The hash in [graphs.h](graphs.h) selects a bucket. Inside the bucket a bijection test preserves both edges and nonedges. Counting all self-bijections gives the automorphism order. The result for $B_{33}$ is 133,429 connected types.

After generating the children of a layer, the program inserts the listed additions of that size and requires a new connected entry each time. This checks that all 1,802 additions are connected, distinct and outside $B_{33}$. The program never propagates deletions from these additions.

For every connected accepted type $[g]$ in $B_+$, enumerate all subsets of at most five of its edges by shape. Weight them by $(-1)^{|g|}10!/|\operatorname{Aut}(g)|$. Divide the total in each shape by its number of placements $n_H$ to obtain the signed count containing one prescribed copy. The program checks divisibility. Even $250000\cdot10!\binom{45}{5}$ fits in a signed 64-bit integer.

**Disconnected inputs.** Python verifies that the generators cover the unions of two cliques for every split of the ten vertices. Consequently $B_+$ accepts all disconnected graphs. If a component of the prescribed mark $H$ lacks an internal edge, toggling it cancels the disconnected contribution. Otherwise contract the $c$ clique components, including singletons. A nonempty choice of edges between two distinct components has signed sum $-1$. On the contracted vertices, the signed sum of connected graphs is the linear coefficient of the chromatic polynomial $z(z-1)\cdots(z-c+1)$ by inclusion-exclusion. Since $c>1$, all graphs together have signed sum zero. Restoring the sign of $H$ gives the disconnected contribution $(-1)^{c+|H|}(c-1)!$.

## Checking the exchanges

All 286 types are tested for trivial automorphisms and pairwise nonisomorphism. The left graphs have vertex 9 isolated. The right graphs are connected, have at least 17 edges and have maximum degree at least seven. Python checks the exclusion bounds of 16 edges for the original additions and maximum degree six for the connected generators.

The program checks the common edge count of each pair. Counts in order from 17 through 25 edges are 8, 40, 14, 24, 16, 20, 17, 3, 1. Each class has $10!$ labelings, so each layer retains its original size.

Two calculations of every change in $m_X(H)$ must agree. One uses the subset counts above with signs for removal and addition. The other counts injective edge-preserving maps of the nonisolated vertices of $H$ into each exchanged graph $g$, restoring the factorial for the remaining isolated vertices. Since $g$ is asymmetric, each resulting bijection gives a distinct labeling containing the prescribed $H$.

The program also checks that all 45 one-edge neighbors of the right graph on line 16 satisfy the same exclusion bounds and have vertex-label multisets different from those of all 143 right graphs. The label consists of the degree and the sorted list of neighbor degrees. Inequality suffices to rule out isomorphism.

## Reading the transcript

* `shape` gives the type number, representative mask, $n_H$, $q_H$, the disconnected term for $B_+$, $m_{B_+}(H)$, the change and $m_{X_0}(H)$. These use the original sign. The proof uses $s_H=-m_X(H)$.
* `Triple` checks every assignment on each of the five shapes. The final two numbers are the common divisor and the lower bound on the absolute sum.
* `Fourth query` checks all eight assignments on `01 23 45` and all 42 remaining edges. It reconstructs the linear forms by inclusion-exclusion and checks the 16 entries, counting each alternative separately.
* `Fifth query` checks the six ways to extend this matching to four disjoint edges, all six choices of two absent edges and all 41 fifth edges. Each `Fifth` row gives the numbers of touched edges and touched absent edges, the modulus, the residue and the distance bound.
* `Modulo 1440` reports the residue of $u$, the number of shared pairs of residues of $A,B$ and the minimum weighted half-increase. The three rows cover 675 tuples.
* `Prefix` gives the number of absences in the first three answers, the fourth edge and its answer, $U$ at the resulting node, the fifth edge, then $U$ at its absent and present children. The final totals use the multiplicities 1, 3, 3, 1.

## Sources and permission

The 33 generators are the `B33` list of the companion paper's verification data. Some also occur in [Wu and Peng's original generator list](https://github.com/zxcipo753/akr-evasiveness-n10-homological-barriers/blob/41e234febf2b59da2c8ba248b01697156b927543/data/facets_model400_BI.txt). The [MIT notice](LICENSE-Wu-Peng.txt) applies to the reused Wu–Peng data. Its scope excludes the supplement and the accompanying original code. The file `both1802.txt` is the list from Section 10 of the companion paper. The graph routines in `graphs.h` are taken from its `ordinary.c`, omitting that program's command-line entry point.
