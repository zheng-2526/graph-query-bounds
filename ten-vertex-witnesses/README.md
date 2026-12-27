# Forced graphs and Hamming distance in ten-vertex evasiveness

[Read the preprint](forced-graphs.pdf) · [LaTeX source](forced-graphs.tex) · [Verification notes](verification/README.md) · [Expected output](verification/expected.txt) · [Additional checks](verification/balance-expected.txt)

A deterministic decision tree asks whether individual edges are present in a simple graph on ten labeled vertices. A property here is invariant under relabeling and closed under edge deletion. A tree saves a query if it always asks at most 44 of the 45 edges. The ten-vertex case of the Aanderaa–Karp–Rosenberg conjecture remains open.

## How far away could a nonevasive property be?

Let $B_{16}$ be the family of all spanning subgraphs of relabelings of [sixteen maximal graphs published by Wu and Peng](https://github.com/zxcipo753/akr-evasiveness-n10-homological-barriers/blob/41e234febf2b59da2c8ba248b01697156b927543/data/facets_model400_BI.txt). The Hamming distance counts **labeled inputs** on which the two properties disagree. Changes in either direction count.

Theorem 1 assumes that a tree saves a query and that the property accepts $W=G_{245}$, two five-cliques joined by a perfect matching. Write $C_j$ for acceptance of the disjoint union of cliques of orders $j$ and $10-j$. The condition $Q_{\mathrm{dis}}$ means that some tree saving a query uses a second distinct edge disjoint from the first after at least one reachable first answer.

| Additional assumptions | New odd-edge inputs accepted, at least | Distance from $B_{16}$, at least |
|---|---:|---:|
| None | 160,624,800 | 575,442,000 |
| $C_1,C_2,Q_{\mathrm{dis}}$ | 328,154,400 | 910,501,200 |
| $C_1,C_2,C_3$ | 339,494,400 | 933,181,200 |
| $C_1,C_2,C_3,Q_{\mathrm{dis}}$ | 507,024,000 | 1,268,240,400 |

[Theorems 4 and 5 of Wu and Peng](https://doi.org/10.5281/zenodo.25068270) imply the premises of the third row for **any** hypothetical nonconstant nonevasive decreasing graph property on ten vertices. These earlier results are external inputs to Corollary 2. The last row additionally needs the actual second-query condition. Neither bound requires acceptance of $G_{12}$. Section 6 explains the stronger comparisons outside branch BI. The bounds leave that branch unresolved.

Section 3 proves two short lists of forced choices by hand, using a cyclic group rotating two triples simultaneously. Sections 4 and 5 use cochains with four, eight and sixteen terms. A newly accepted host forces all its subgraphs. The calculation counts the union of their new odd-edge inputs once, then uses the ordinary signed sum of $B_{16}$ to obtain the distance. Only the minima over the finite lists are asserted to be exact.

## What changes below and above the example?

**Subfamilies.** Suppose $X\subseteq B_{16}$ accepts $W$ and every disconnected graph. Section 8 uses a single three-cycle to prove that every tree for $X$ has at least the following number of inputs requiring all 45 queries, **for each output separately**. The first column gives the exact rank of the root inclusion on reduced homology over the field of three elements.

| Further requirement | Root | Through one query | Through two | Through three |
|---|---:|---:|---:|---:|
| None | 0 | 400 | 640 | 796 |
| Accept $G_{12}$ | 0 | 420 | 702 | 911 |

Here $G_{12}$ joins points at cyclic distances one and two modulo ten. Each answer can lead to a different choice of the next query.

**An enlargement.** Section 9 constructs $B_{33}\supsetneq B_{16}$. Both properties reject the same three specified collections of 160, 66 and 404 graph inputs, together representing 460 isomorphism types. The 404 positions are individual graph values from an earlier Euler experiment. For every odd prime $p$, every nontrivial $p$-group of vertex permutations preserving a state with at most two queried edges gives an acyclic fixed complex over $\mathbb F_p$ for $B_{33}$. Three specified 2-groups also pass the corresponding tests. A failure at a three-edge orbit does not force a tree to visit that state. Another 2-group already detects this example at the root.

Including the empty graph, the ordinary signed sums are $-254\,192\,400$ for $B_{16}$ and $+326\,138\,400$ for $B_{33}$. Both particular examples are evasive.

## Can both pair types pass the ordinary test?

Write $B_+$ for $B_{33}$ with [1,802 more graph types](verification/both1802.txt), including all labelings of each. These additions account for 4,482,475,200 inputs. Of the new types, 1,075 are maximal, giving **1,108 maximal types** in all.

[Wu and Peng's earlier examples](https://doi.org/10.5281/zenodo.25068270) include one with ordinary cancellation at the root, after either first answer and on all colored adjacent pairs. [Their paper on homological barriers](https://github.com/zxcipo753/akr-evasiveness-n10-homological-barriers/blob/41e234febf2b59da2c8ba248b01697156b927543/paper/main.tex) explains how asymmetric graphs can affect the ordinary sum while avoiding nonidentity fixed-point tests.

Section 10 exhibits simultaneous cancellation at **all states through two queries**, including disjoint pairs, together with the odd-prime and specified 2-group tests of Section 9. The 460 graph rejections are unchanged. Each added graph has an automorphism group of order a power of two. Thus the fixed complexes remain unchanged at every invariant state for any group whose order has an odd prime factor. Acyclicity is asserted only in the stated cases.

At **every three-edge state**, the ordinary signed sum for $B_+$ has absolute value at least 127,860. The eight actual branches therefore force at least **1,022,880 full-depth inputs of each output** in every tree. The real multilinear polynomial has degree 42 and contains every squarefree monomial of that degree. Lemma 11 proves that every relabeling-invariant Boolean function agreeing with $B_{33}$ on all graphs with an automorphism of order three has at least 3,270 nonzero coefficients of degree 42. The premise asks for the individual graph values. Thus 42 is the minimum degree under that agreement.

Section 11 uses [969 further types](verification/variants.txt) to construct two overlapping families. Each retains the same ordinary cancellation through two queries, fixed-complex conclusions and 460 rejections.

| Construction | Distinct properties | Absolute sum at every three-edge state, at least | Full-depth inputs per output, at least |
|---|---:|---:|---:|
| Residues | $>2^{1052}$ | 48 | 384 |
| Exact totals | $>2^{637}$ | 127,860 | 1,022,880 |

Both families include $B_+$. Their sizes cannot be added. **Every member is evasive.** Besides the three-edge argument, a single group at the root detects $B_{33}$ and both families. For [row 103 of Wu and Peng’s group catalogue](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/groups10.tsv#L103), an elementary abelian group of order eight, each property accepts the same 1,140 unions of the 12 edge orbits. The signed sum using the number of selected **orbits** is $+4$. This forces nonzero reduced homology over $\mathbb F_2$ at the root.

For comparison, [Petr Bílek’s six-vertex catalogue](https://github.com/elsketak-web/chi1-graphs-n6/tree/0165e577b04f6de29454609843008719dadaf94e/data) already contains an example with ordinary cancellation through two queries. Appendix A gives a direct calculation on that entry, including a failed odd-prime test. The constructions here combine the ordinary and stated fixed-complex conditions at ten vertices.

### What if all nontrivial fixed complexes stay the same?

For any relabeling-invariant Boolean function that agrees with $B_+$ on every graph with a nontrivial automorphism, Appendix A gives at least 768 full-depth inputs per output in every tree. Every one of the 14,190 squarefree monomials of degree 42 has a nonzero coefficient. This result needs no assumption on the edge-count generating polynomial.

When that polynomial is fixed to agree with $B_+$ too, the possible real multilinear degrees are exactly 42 and 43. To see how the degree can change, Appendix A replaces the 16-edge type `09563aa42084` in $B_+$ by `09573a242084`. These representatives differ by deleting edge 29 and adding edge 47. Both graphs have trivial automorphism groups. The edge-count generating polynomial and all fixed complexes for nontrivial groups of vertex permutations at invariant states remain identical. The ordinary sums for two prescribed present edges become +10,080 for adjacent edges and −5,760 for disjoint edges. The real multilinear degree rises from 42 to 43.

## Reproduce the finite checks

From this directory run both [the main verifier](verification/verify.py) and [the checks for Sections 10 and 11](verification/balance.py) with Python 3.10 or later, its standard library and a C11 compiler, either GCC or Clang.

~~~sh
python -I -B verification/verify.py
python -I -B verification/balance.py
~~~

Both checks run offline and end with `FULL PASS` and `BALANCE PASS`, respectively. The first command’s option `--core-only` omits the C enumeration, ordinary signed sums and resulting distances from that run. The [verification notes](verification/README.md) document the exact inputs, algorithms and command options. The [Wu–Peng notice](verification/LICENSE-Wu-Peng.txt) accompanies their machine-readable data.

## Build the paper

Copy [forced-graphs.tex](forced-graphs.tex) alone to an empty directory and run the following command **three times** there.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error forced-graphs.tex
~~~

The source includes the bibliography and the vector diagram. It uses Latin Modern, AMS packages, booktabs, enumitem, TikZ, geometry, microtype, fancyhdr, xcolor and hyperref. Builds with the same MiKTeX pdfTeX 1.40.28 installation and fonts gave byte-identical PDFs in separate clean directories.

The [companion paper](../ten-vertices/README.md) develops the four-block tests. Its symbol $W$ denotes the Petersen graph. In this paper $W$ always denotes $G_{245}$.
