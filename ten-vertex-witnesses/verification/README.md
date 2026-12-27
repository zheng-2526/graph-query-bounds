# Offline checks for the ten-vertex constructions

The finite checks concern relabeling-invariant, downward-closed families of simple graphs on ten vertices. They do not settle the general ten-vertex conjecture. The paper supplies the topological and decision-tree arguments that turn these checks into necessary conditions.

## Running the checks

Copy this directory as a unit. For full verification run **both** commands inside it.

~~~console
python -I -B verify.py
python -I -B balance.py
~~~

The first command verifies the two original samples, the local lists, the marked inclusion ranks, the ordinary signed sums and the distance calculations. It compares its output with [expected.txt](expected.txt) and ends with `FULL PASS`. The second command verifies the [balanced extensions](#balanced-extensions), checks [balance-expected.txt](balance-expected.txt) and ends with `BALANCE PASS`. An output mismatch or a failed assertion gives a nonzero exit status. Output is printed after comparison.

Use Python 3.10 or newer with its standard library and a C11 compiler. Each command looks for `gcc`, then `clang`, on the executable search path. Append `--cc clang` to select Clang explicitly. The scripts compile [ordinary.c](ordinary.c) and [balance.c](balance.c) respectively with `-O3 -std=c11` in a temporary directory, run serially and remove the temporary build. Choose a temporary directory where executables are allowed. Assertions must be enabled. Both scripts refuse `-O` and `-OO`. No external Python packages, network access or files from another directory are required.

Without a C compiler, `python -I -B verify.py --core-only` runs only the first command's Python checks. It stops at `CORE PASS` before the connected graph enumeration and the distance calculations that depend on it. This option does not run the extension tests.

On 64-bit Windows with CPython 3.14.7 and GCC 16.2.0, the two commands took about 37 seconds and 7 seconds respectively. The measured peak Python working sets rounded up were 124 MiB and 162 MiB. Each C enumerator uses less than 20 MiB of static tables on this build. Allow extra memory for the compiler. The Python-only first-stage check took about 35 seconds.

## Reading the checks

### Graphs and data

Bit 0 of a hexadecimal graph mask denotes edge 01. Continue in lexicographic order on the pairs of distinct vertices from 0 to 9, ending with bit 44 for 89. [graphs.json](graphs.json) contains the 16 and 33 maximal graphs, four actions and 404 raw graph inputs. Each family consists of spanning subgraphs of relabelings of its maximal graphs. [ten.py](ten.py) searches for injective edge-preserving maps. When the graphs have the same number of edges, any such map is an isomorphism. Vertex degrees and sorted degrees of neighbors only prune impossible candidates. Interchangeable unused vertices in a host can represent one another.

The sample checks include maximality, containment of B16 in B33, acceptance of the five two-clique unions, and rejection of their complements. These endpoint checks allow shortcuts for disconnected graphs and graphs with disconnected complements.

### Two synchronized triples

[cycles.py](cycles.py) uses the following order of the 19 orbits of (012)(345).

~~~text
a b 67 68 69 78 79 89 A6 A7 A8 A9 B6 B7 B8 B9 M0 M1 M2
~~~

Here a and b are the two internal triangles, A and B indicate stars to the first and second triple, and Mt joins s to 3+((s+t) mod 3) for s from 0 to 2. The order fixes all orientation signs. The script checks the four 60-term cycles from the graph W = G245 (two five-cliques with a perfect matching), the diagonal pairing matrix, the ten H extensions, and the six J extensions denoted by S. It verifies the corresponding subgraph certificates for seven smaller graphs and checks the single-triple link before and after deleting edge 45.

For the three cochains, the script evaluates the integral coboundary on **every** face of the indicated size avoiding the marked edges. It tests the coefficients modulo three, deduplicates the support up to graph isomorphism, and checks the sample values.

| List | Terms | Pairing | Support | Types | Known absent edges |
|---|---:|---:|---:|---:|---|
| F | 4 | 1 | 32 | 12 | 67 |
| G | 8 | −1 | 64 | 8 | 67 |
| T | 16 | 1 | 112 | 15 | 67 and 89 |

F uses the cycle Y(9,1). G uses the boundary of L and T uses the boundary of J+a. The five lists H, S, F, G, T together contain 46 graph types. B16 rejects all of them. B33 accepts respectively 3, 1, 5, 2, 1.

### One triple and up to three queries

[marked.py](marked.py) places the queried endpoints among the seven fixed vertices of a single three-cycle. A 21-bit integer is a graph on these vertices. A bit set with 2^21 positions encodes a whole family of such graphs. Each star count refers to one **specified** set of targets. The code works relative to the closed star of the internal triangle. It verifies that no two-star face of the upper family has a one-star boundary term in this quotient. This permits using just the one-star summands for the inclusion image.

The one-star calculation uses sparse columns over the field of three elements. First insert the upper boundary columns, record their rank, then insert the columns of the chain map stacked under the lower boundary. Subtract the recorded rank and the separately computed lower boundary rank. Pivot columns are copied before reduction. Forced-present edges shift the free degree. There are 33 types of colored marks and 104 types with a distinguished target, including the root.

In the transcript D means all disconnected inputs. The lower family is generated by W and D, with or without G12. The upper family is always B16. A row at depth k reports the adaptive lower bound when the total number of queries used in the recurrence is at most k. Its lists start at the root, one edge, two adjacent edges and two disjoint edges, omitting marks larger than k. The two-edge order is 00, 10, 01, 11. At a mark of size k the number is the direct inclusion rank. The next edge can depend on the answers so far.

| Lower family | Root rank | One query | Two queries | Three queries |
|---|---:|---:|---:|---:|
| W and D | 0 | 400 | 640 | 796 |
| W, D and G12 | 0 | 420 | 702 | 911 |

These are lower bounds for **each output separately** on the stated interval, for the number of labelled inputs requiring all 45 queries. The ranks are for this particular group action.

### B33 and group actions

[fixed.py](fixed.py) rebuilds two collections of input graphs. For the first, use paths on blocks of sizes 4,2,2,2 with the four-block at an end or in the second position. On that block take the empty graph, one edge, a perfect matching, a four-cycle, a five-edge graph or a clique. Fill the three pairs independently. Add the two five-pair families with quotient the five-vertex path or the bull and arbitrary internal pairs. These give 160 positions and 136 types.

The second collection uses the four specified Wu–Peng actions. Each row of `actions` gives the group catalogue line, the marked state, the prime and the generator strings. A string lists the images of 0 through 9. The states `link` and `del` set edge 01 present and absent, respectively. Among the orbit unions remove all graphs contained in G12, W or one of the first four two-clique unions. Also remove those containing G14, G15 or one of the first four complete bipartite cuts. The remaining 66 types are all represented in the 404 inputs of the earlier Euler experiment. The three collections together contain 460 types. Both samples return zero on every graph in these collections. The checks concern **individual graph values**. They do not rerun the full earlier Euler experiment.

For Q4, Q5, the four-block group and the synchronized pair of triples, compare the empty and full internal coordinates for every exterior, up to explicitly checked permutations. An active exterior is accepted, connected and has connected complement. Q4 and Q5 flip four and five independent pairs. The four-block group uses regular Klein four translations on four vertices and independent flips on three pairs. At least one internal coordinate remains free after at most two marked edges for the specified actions. The mark must preserve each answer color as a set. This includes same-answer edges exchanged by an involution.

For a single cycle of length three or five, the verifier completes a moving block to a clique in every maximal host, retaining just its common external neighbors. For two five-cycles, three three-cycles and a seven-cycle it computes the augmented boundary ranks directly. A seven-cycle has three fixed edges. The script tests every coloring of every subset of those edges. The other two actions have no fixed edges. For an odd prime power group with at most two marks, each marked edge is individually fixed. The paper reduces an arbitrary nontrivial such group to a central subgroup of prime order by Smith theory. The code checks the six required prime-order cycle types. It makes no claim about all 2-groups or groups of composite odd order involving several primes.

As a separate test on three same-answer marks for three synchronized triples, the only nonzero reduced Betti number is in degree 3, of rank 36 for the triangular orbit and 3 for the matching orbit, on either answer. The star orbit gives zero on both answers. This test alone does not require a decision tree to reach any of these states.

### Ordinary signed sums and distances

The C program enumerates connected subgraphs of each host by single-edge deletions, descending one edge layer at a time. A disconnected graph cannot have a connected spanning subgraph. Every connected target is reachable through connected intermediates. An invariant hash selects buckets. The equality test inside each bucket uses complete bijections preserving both adjacency and nonadjacency. The number of labelled inputs per type is 10! divided by the number of automorphisms. The program aborts if a layer reaches 85,000 types or the total reaches 250,000. Its integer sums fit in 64 bits since even 250,000 times 10! is below 10^12. Reinsert the signed contribution 9! of all disconnected graphs once. With sign (−1) to the number of edges, the results are as follows.

| Sample | Connected types | Ordinary signed sum |
|---|---:|---:|
| B16 | 55,588 | −254,192,400 |
| B33 | 133,429 | 326,138,400 |

For the distance check a second mode assigns a source bit to each host in F, G, T, S and a common bit to the original sample. It propagates unions of source labels through the deletion layers, so an odd-edge type outside B16 contributes its labelled weight once if at least one selected host contains it. The program tests all tuples, including tuples with two isomorphic choices. The minimizing tuple in the last row of [expected.txt](expected.txt) uses the same graph type for T and S.

Assume a relabeling-invariant downward family accepts W and admits a tree of worst-case depth at most 44. Write Cj for acceptance of the disjoint union of cliques of orders j and 10−j. Here `Q_dis` means that some such tree uses a second distinct query disjoint from its first one after at least one reachable first answer. Repeated queries are removed and redundant fresh queries retained.

| Additional hypotheses | Lists | Minimum odd additions | Distance from B16 at least |
|---|---|---:|---:|
| None | F | 160,624,800 | 575,442,000 |
| C1, C2, `Q_dis` | F, T, S | 328,154,400 | 910,501,200 |
| C1, C2, C3 | F, G | 339,494,400 | 933,181,200 |
| C1, C2, C3, `Q_dis` | F, G, T, S | 507,024,000 | 1,268,240,400 |

If the ordinary signed sum vanishes, the distance is at least 254,192,400 plus twice the number of newly accepted odd-edge inputs. Only the union minima over the local lists are exact. The program does not prove attainability by a tree of depth at most 44.

[verify.py](verify.py) also checks two branch comparisons. The B16 connected hosts have at most 25 edges and maximum degree at most 5. For the complement of G15, the code enumerates the 9! permutations fixing vertex 0 and counts the losses of zero to four edges. The first two inclusion-exclusion terms give at least 4,318,272,000 new even-edge inputs if this complement is accepted. The scorpion count uses an ordered triple of special vertices and arbitrary edges on the other seven. These comparisons rely on the hypotheses and arguments in the paper. The verifier does not prove the earlier branch classification.

## Balanced extensions

[balance.py](balance.py) reads three additional certificates. Each graph mask uses the edge convention above. [both1802.txt](both1802.txt) lists **all new isomorphism types** of B+ relative to B33. [variants.txt](variants.txt) lists 969 further candidates for substitutions. [swaps48.tsv](swaps48.tsv) specifies 20 simultaneous replacements. The verifier reconstructs the claims directly from these files without a search for examples.

### Graph types and symmetry

[balance.c](balance.c) uses the same graph layers and exact bijection code as [ordinary.c](ordinary.c). It rebuilds the 133,429 connected types of B33. While each layer is available it tests membership of every candidate graph and every single-edge deletion. The code handles disconnected graphs by the checked cut conditions.

There are 1,802 original additions, comprising 117, 197, 334, 744 and 410 types in sizes 12 through 16. These account for 4,482,475,200 labelled inputs. Each immediate deletion belongs to B33 or the original additions. The script marks every new type obtained by such a deletion from another new type and checks that none of the 33 old maximal types occurs. B+ therefore has 33 + 1,075 = 1,108 maximal types. This argument uses downward closure. If an old maximal type were contained strictly in an addition, the graph just one edge larger along that inclusion would already be an addition.

The script computes every candidate's automorphism order by enumerating compatible bijections and counts the vertex transpositions preserving it. The orders are powers of two at most 16, so the new graphs cannot be fixed by any nontrivial p-group for an odd prime p or by the order-32 groups Q5 and the four-block group. Fewer than four twin pairs exclude Q4. This preserves the entire fixed graph families for these actions, also after invariant markings. For the four earlier actions the verifier separately checks unchanged values on their original marked cubes. It also checks the 460 graph types, the 22-type catalogue of circulants and the Petersen graph and its complement up to isomorphism, the cut endpoints, the subdivided star and the specified 26-edge graph. These are the listed BI checks. No general classification is inferred from this computation.

**An additional action rules out every one of these examples.** The three generators on [line 103 of the Wu–Peng group catalogue](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/groups10.tsv#L103) are `1032456789`, `0123547698` and `2301458967` in image notation. They generate an elementary abelian group of order eight. At the root there are 12 edge orbits, with 1,140 of 4,096 orbit unions accepted by B33. None of the 2,771 possible additions occurs on that cube. The signed sum is +4 when signs use the number of **selected orbits**. The verifier also checks that the only nonzero reduced Betti number over the two-element field is 4 in degree 3.

### Signed sums and polynomial coefficients

The nine columns are the empty mark, one edge, two adjacent edges, two disjoint edges, a triangle, a three-edge star, a three-edge path, an adjacent pair plus a separate edge, and three disjoint edges. For a marked edge set H the sum counts accepted inputs containing H with sign (−1) raised to the **whole** input edge count. Per-layer incidence totals must be divided by the column multiplicities printed on the `K10 multiplicities` line. The program derives disconnected corrections by contraction of clique components. A missing edge in a marked component cancels that contribution by toggling the edge. For a marked triangle the correction is −7! = −5,040.

The C census uses degree and common-neighbor formulas for B33. Python counts the five kinds of triples in each addition by direct enumeration. The resulting nine sums for B+ are

~~~text
0 0 0 0 2907450 638280 976950 -127860 -151008
~~~

The univariate edge enumerator has a triple root at −1 and third derivative −11,427,998,400 there. The **real multilinear representation** has degree 42 with all 14,190 coefficients of that degree nonzero. The verifier computes inclusion-exclusion on every marked set through three edges, including all 113,520 colored states at three edges. The complementary monomial of a mark of size j has coefficient (−1) raised to 45−j times the signed sum for all marked edges absent.

The separate congruence check applies to any invariant family agreeing with B33 on every graph fixed by a permutation of order three. Every changed graph then has automorphism order prime to three. Its labelled multiplicity is divisible by 81, the full power of three in 10!. For a shape with N placements the signed sum is fixed modulo 81/gcd(81,N). The triangle and matching complement coefficients have residues −9 modulo 27 and −3 modulo 9 respectively. This guarantees 120 + 3,150 = 3,270 nonzero coefficients in degree 42 without the lower-order cancellations of B+.

### Two families of replacements

The pool contains the 603 maximal original additions of sizes 13 and 16 and all 969 further candidates. Every deletion of a further candidate lands in B33 or in an original type of size 12 or 15. All such deletions remain available, and no retained original type needs a deleted maximal type below it. Each choice therefore preserves downward closure. Distinct sets of types yield distinct families.

Write m for the edge count, b for the number of adjacent edge pairs, k for the automorphism order and w = 16/k. Each type contributes 226,800w labelled inputs. Both constructions keep the selected count in each group of equal (m,b,k). This preserves the edge enumerator and the first four signed sums.

* **Congruences.** Refine by the five triple counts multiplied by w and reduced in order modulo 4, 8, 2, 4, 2. Keep each refined group's selected count. There are 75 groups, 63 active with 1,559 positions. Their binomial product exceeds 2^1052. The five absolute signed sums are bounded below by 3,150, 1,080, 90, 60 and 48. The three-query argument gives at least 384 full-depth inputs per output. In the swap file, the group number starts at 1 after lexicographic sorting of (m,b,k) followed by the five residues. The 20 swaps give matching sum +48, attaining the **numerical certificate** 384. No matching upper bound on the actual number of full-depth inputs is claimed.
* **Exact sums.** Within each of the 65 unrefined groups also fix the totals of triangles, three-edge stars and three-edge paths. These determine the remaining two totals because (m−2)b = 3T + 3S + 2P + X for counts of triangles, stars, paths and mixed triples, and there are binom(m,3) triples in all. Forty groups have more than one admissible choice. The product exceeds 2^637. All nine signed sums are unchanged, giving at least 1,022,880 full-depth inputs per output.

The exact-sum calculation counts subsets of a fixed size and three prescribed sums. If convenient it counts their complements. It translates each coordinate by its group minimum and combines equal triples using binomial coefficients. The dictionary indexes selected size, triangle sum and star sum. Each integer in it packs the generating polynomial for path counts. For target size r at most half the group size n, a digit with the bit length of binom(n,r) suffices. Every intermediate coefficient counts some subsets of a size at most r, so carries between digits are impossible. The algorithm discards path sums above target and partial sums that cannot reach the required triangle or star total even using the smallest or largest remaining entries. All 65 coefficients are printed. These two counts give separate lower bounds. No nesting of the two families is required.

## Sources and permission

The following machine-readable data are due to Peiwei Wu and Qian Peng. The two repositories distinguish their manuscript licenses from the MIT terms for verification data. See the [first license](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/LICENSE), the [second license](https://github.com/zxcipo753/akr-evasiveness-n10-homological-barriers/blob/41e234febf2b59da2c8ba248b01697156b927543/LICENSE) and the [included MIT notice](LICENSE-Wu-Peng.txt).

* `B16` is the ordered list in [facets_model400_BI.txt](https://github.com/zxcipo753/akr-evasiveness-n10-homological-barriers/blob/41e234febf2b59da2c8ba248b01697156b927543/data/facets_model400_BI.txt).
* `actions` retains the fields `ambient_line`, `state`, `prime`, `generators` from the four rows of [core_actions.json](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/core_actions.json).
* `euler404` is the `coordinates` array in [euler_ablation.json](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/euler_ablation.json).
* `B33` is the extension studied here. It retains some original hosts. The verification uses the displayed list directly, without a search for generators.

