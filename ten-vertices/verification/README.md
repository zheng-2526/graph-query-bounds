# Finite checks for the four-block and five-pair restrictions

Version 1.0.0. This directory is self-contained. Run the following command here with Python 3.10 or later.

~~~sh
python -I -B verify.py
~~~

The verifier uses only the standard library. It reads the three certificate files beside the script, performs integer and binary linear algebra, and prints the counts below. No installation, network connection, or compiler is needed. Success ends with **All checks passed.** An inconsistent input or count raises an exception even with Python optimization enabled. The file SHA256SUMS lists the release files and their SHA-256 digests.

## What is counted

A graph property on ten vertices takes value 1 on accepted graphs. It is invariant under relabeling and closed under edge deletion. The seeds below impose the complete-cut condition and profile $B$ of Section 6. We count ordered pairs of tables from two positions of a four-point block on a path. Two different properties giving the same tables count just once.

For $k=1,2,3$, the local conditions require mod-two acyclicity of the orbit complexes of both groups $P,Q$ below after prescribing any $k$ internal edges of distinct two-point blocks, with every choice of answers. Releasing a prescribed edge gives the corresponding condition for fewer marks by the deletion–link sequence. The counts are exact for these finite conditions. They give necessary restrictions on a putative decision tree, without establishing that such a tree exists. The pivot check at the end of the program is a separate calculation.

|Marked edges $k$|One four-block table|Ordered pairs after four-block tests|Exact projection after both actions|
|---|---:|---:|---:|
|1|50|579|575|
|2|23|94|80|
|3|20|72|39|

## Graph order and seeds

Bits 0 through 44 of a graph mask index unordered pairs in lexicographic order, starting at 01 and ending at 89. Containment is spanning subgraph containment after relabeling. The search tries distinct images of vertices subject to degree bounds and the edges already mapped. A signature narrows the candidates for isomorphism. Every match still requires an embedding at equal edge count.

Write $G_S$ for the circulant on ten vertices with cyclic distances in $S$, $T_i=K_{i,10-i}$, and $U_i$ for the complement of $T_i$. The accepted seeds are $G_{12},G_{245}$ and $U_1,\ldots,U_4$. The rejected seeds are $G_{14},G_{15}$ and $T_1,\ldots,T_4$. The parity classes give $U_5\subseteq G_{245}$ and $G_{15}\subseteq T_5$. Hence all disconnected graphs are accepted and all graphs with disconnected complement are rejected. The program also checks the Petersen graph and its complement.

The rejected circulants follow the [full indicator table](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/graph-evasiveness.tex#L151-L164) and the [seed construction](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/src/pattern_b_checks.py#L32-L67) of Wu and Peng. The shorter [prose list](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/graph-evasiveness.tex#L310) names $G_{13}$ where this computation uses $G_{14}$. The verifier checks that $G_{15}$ embeds in $G_{13}$ and fails to embed in $G_{14}$. Replacing $G_{14}$ by $G_{13}$ would lose a prohibition.

## Upper bounds

### Four blocks

Let $A$ have four vertices and let $B_1,B_2,B_3$ each have two. The two path orders are $U=(A,B_1,B_2,B_3)$ and $V=(B_1,A,B_2,B_3)$. Consecutive blocks are joined completely and other pairs of blocks have no edges between them. Choose $i$ of the three perfect matchings in $A$. For a table with four layers, bit $8i+b$ records acceptance, where $b=b_1+2b_2+4b_3$ records the three pair edges.

The group $P$ acts by translations on the four points of $\mathbb F_2^2$ and flips the three pairs independently. Its three internal orbits on $A$ are the perfect matchings. The other internal orbits are the three single pair edges. For each table the verifier directly builds the allowed internal faces for each marked state. It checks their augmented homology and compares this test with the active-coordinate criterion. This uses the path decomposition in the paper.

Four nested downsets of the three-bit cube yield 3,490 tables. Within each position, containment is exactly the product order. There are 296 cross comparisons from $U$ to $V$ and none in reverse. Grouping the $V$ tables by the entries they force in $U$ gives 2,070,691 compatible pairs before the marked tests.

### Five pairs

The group $Q$ flips five disjoint pairs independently. Place them along a five-vertex path. For the bull graph add the chord joining the second and fourth positions. Denote the two five-bit acceptance functions by $p$ and $b$, and write $h=p-b$. Both are invariant under reversing the path. The 7,581 five-bit downsets include 309 reversal-invariant ones, giving 24,302 ordered choices with $b\le p$.

The exclusions here concern only the 72 pairs for which both four-block tables are independent of $i$. Combining these with the two five-bit tables and enforcing all sample containments gives the first line below. Each subsequent line starts from that same set of 10,251 quadruples.

|Condition|Quadruples|Projected pairs|
|---|---:|---:|
|Sample containment|10,251|72|
|One mark, aggregate Euler sums|551|70|
|One mark, aggregate and reflection sums|406|68|
|Two marks, aggregate Euler sums|152|58|
|Three marks, aggregate Euler sums|48|39|

With $j$ positive answers among $k$ marks, the aggregate Euler condition is

$$
\sum_{z\in\{0,1\}^5}(-1)^{r-j}
\binom{r}{j}\binom{5-r}{k-j}h(z)=0,\qquad r=|z|.
$$

An impossible choice contributes zero. The disconnected part is a cone and the other four surviving quotient types cancel in pairs by independence of $i$. The two binomial factors choose the marked positions. Labelings of the marked and unmarked positions contribute the same positive factor to each term.

For one mark, reflect the path while fixing the marked central pair. This double transposition of blocks normalizes $Q$. Among the six undecided types only paths and bulls are invariant under it. The four path edges form two orbits and the bull adds a fixed chord. For each central answer $w$ the resulting condition is

$$
\sum_{u,v\in\{0,1\}}(-1)^{u+v}h(u,v,w,v,u)=0.
$$

Removing the excluded pairs from the four-block sets leaves upper bounds 575, 80 and 39. These intermediate Euler counts refer to the displayed sums. Stronger homology tests may distinguish quadruples with the same projected pair.

## Certificates and lower bounds

The three files active_k1.txt, active_k2.txt and active_k3.txt each contain one row for every distinct surviving pair. Each row has four space-separated hexadecimal integers, with the least significant bit numbered zero. A 1 means acceptance.

|Field|Hex digits|Meaning|
|---|---:|---|
|1|12|Six-layer table for $U$|
|2|12|Six-layer table for $V$|
|3|8|Five-pair path table $p$|
|4|8|Five-pair bull table $b$|

In either six-layer table, bit $8\ell+b$ uses layers $\ell=0,1,2,3,4,5$ in the order empty graph, single edge, two disjoint edges, four-cycle, complete graph minus an edge, complete graph. Retaining layers 0, 2, 3 and 5 gives the original four-layer projection. The intermediate layers allow a pair of two-point blocks with the same outside neighbors to merge into $A$. In the last two fields the bit index is the binary number formed by the five internal edge indicators in path order, starting with the low bit.

We generated the three files by lifting each four-block table to six layers and combining compatible lifts with the five-pair tables. For each number of marks we filtered candidates by signed orbit sums for the identity and for involutions of the five blocks preserving the marks and their answers. We tested the survivors by binary boundary reduction, keeping one successful row per projected pair. The three files contain 575, 80 and 39 rows, respectively. The proof uses only the resulting certificates and does not depend on the search.

The verifier checks that the specified values on all 160 sample entries and the seeds form a downset in the induced containment order. The downward closure of its accepted graphs under relabeling and edge deletion therefore realizes the row on all ten-vertex graphs. Different rows may use different properties.

For each group, every orbit union is either pinned by the seeds or matched to a sample by isomorphism. The program finds 12 unpinned external rows for $P$ and 360 for $Q$, with 768 and 11,520 internal fillings in total, respectively. It checks one representative of each answer weight because permuting the two-point blocks preserves the action up to conjugacy. The marked edges are removed from the chain basis.

To compute homology, choose a free internal orbit as apex and quotient by its star, a nonempty cone. A basis face omits the apex, is accepted, and becomes rejected when the apex is added. Rows constant over the apex make no contribution. The boundary deletes each selected free orbit in turn and drops terms in the star. Binary elimination works in all degrees at once. For a finite chain complex with $N$ basis elements and total boundary rank $r$, the total Betti number is $N-2r$. The augmented convention gives zero for the void family and one for the family consisting of the empty face only. The program checks equality of the sets of certified and allowed projections, including uniqueness of the projected pairs.

## Separate pivot calculation and source data

The pivot graph, auxiliary graph, group and first two cube counts are from Peiwei Wu and Qian Peng, [*Fixed-point restrictions and homology obstructions for graph evasiveness on ten vertices and composite orders*](https://doi.org/10.5281/zenodo.25068270), version 2. The [pivot certificate](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/pivot_implications.json) and [group catalogue, row 252](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/groups10.tsv#L252) are pinned to commit d22958328ec56c3da42f41dd6bb31a024d822a59. The SHA-256 of the source JSON is 5a67380a0a654f52cfc102a589bf8566164345a0dd9bccb5119624f1cf112e63.

The graph masks are G = 1fffb0c26463 and H = 7f20987300f. Relabeling the generators in row 252 by the image list $(4,5,0,1,6,7,2,3,8,9)$ gives the group $R$ of Section 7. It has order 16 and ten edge orbits. Each pivot condition fixes one orbit. To compare the [standard marks in the source verifier](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/src/pattern_b_checks.py#L409-L427) with the data, use the labeling of each stabilizer record.

* [Stabilizer row 2015](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/stabilizers10.tsv#L2015) uses the labels of row 252. The same image list sends the absent edge 01 to 45.
* [Stabilizer row 4606](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/stabilizers10.tsv#L4606) already gives the generators of $R$. The involution $(0\,6)(1\,7)(2\,8)(3\,9)$ commutes with every generator of $R$ and sends the two standard marks 01 and 23 to 67 and 89. These two present edges are encoded by the hexadecimal mask 108000000000 in the JSON.

|Condition|Free graph types|Monotone fillings|Zero Euler sum|Acyclic|
|---|---:|---:|---:|---:|
|45 absent, G accepted, H rejected|8|17|2|0|
|67 and 89 present, G and H accepted|24|11,544|174|0|

The program merges isomorphic orbit unions, propagates pins by containment and enumerates the remaining order ideals. It computes the augmented boundary rank for every filling, including those with a nonzero Euler sum. The minimum total Betti number in the second row is 2, attained by 91 fillings. These counts concern the individual local cubes.

The [original license](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/LICENSE) credits Peiwei Wu and Qian Peng, copyright 2026. It places their software and machine-readable verification data under the MIT license and their manuscript, LaTeX text and figure under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [unmodified MIT notice](LICENSE-Wu-Peng.txt) accompanies the data used here.
