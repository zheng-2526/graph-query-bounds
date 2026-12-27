# Eight vertices suffice for a rigid exchange that changes real degree

This directory verifies a pair of downward-closed, relabeling-invariant Boolean graph properties on eight vertices. They have the same counts at every edge size and agree on every graph fixed by a nonidentity vertex permutation. Their real multilinear degrees are 25 and 26. They differ on 80,640 labeled graphs, the minimum possible under these conditions. The checks also establish minimality of the vertex count.

The extended construction gives more than $2^{263}$ such unordered pairs. Within each pair the two properties agree on all nonrigid graphs. Across the construction there are more than $2^{260}$ different restrictions to those graphs.

## Run

Use Python 3.10 or newer with its standard library. From this directory run

~~~console
python -I -B verify.py
~~~

[verify.py](verify.py) reads [masks15.txt](masks15.txt), checks the certificate, and independently regenerates its set of 153 graph types. It prints the transcript in [expected.txt](expected.txt) and ends with `PASS`. The expected transcript is for comparison only. A failed assertion gives a nonzero exit status. The script refuses optimized mode. It needs no network access, compiler, external graph census, or other data files.

## What controls the degree

Let $N=\binom n2$ and let $E$ be the edges of the complete graph. A property $f$ has edge enumerator $F(z)=\sum_G f(G)z^{|G|}$ over labeled graphs. For a fixed set of edges $H$ put

$$
L_H=\sum_{G\supseteq H}(-1)^{|G|}f(G).
$$

The coefficient of the monomial on $E\setminus H$ in the unique real multilinear polynomial is

$$
(-1)^{N-|H|}\sum_{J\subseteq H}(-1)^{|J|} L_J.
$$

Indeed, the Boolean coefficient formula sums over graphs avoiding $H$. Inclusion-exclusion on $H$ gives the displayed expression. Thus vanishing of the coefficients with fewer than $r$ edges missing is equivalent to vanishing of all $L_H$ with $|H|<r$.

Write $m=|G|$ and $b(G)=\sum_v\binom{d_G(v)}2$, the number of unordered pairs of adjacent edges. The signed sums used here are

$$
M_j=\sum_G(-1)^m f(G)\binom mj=\sum_{|H|=j}L_H,
\qquad
B=\sum_G(-1)^m f(G)b(G).
$$

The common $F$ fixes every $M_j$. By symmetry the single-edge sum is $M_1/N$. The sums for one specified adjacent and disjoint pair are respectively $B/a$ and $(M_2-B)/d$, where $a=n\binom{n-1}2$ and $d=\binom N2-a$. Both pair types occur for the orders where we apply these formulas.

Consequently two properties with the same $F$ and different degrees must both have $M_0=M_1=0$. At least one must also have $M_2=B=0$, since otherwise both degrees would be $N-2$. A nonzero $M_3$ together with all four cancellations gives degree exactly $N-3$.

## Enumerating graph types

The vertices are $0,\ldots,n-1$. The least significant bit is edge 01. Continue in lexicographic order of pairs up to the last edge. A code is the minimum integer obtained after placing the vertices in increasing lexicographic order of their colors and permuting freely within each color class. A vertex color consists of its degree followed by the sorted degrees of its neighbors. The color ordering only restricts the relabelings that need to be tried. Equality of two minimum codes is equivalent to isomorphism. The number of relabelings attaining the minimum equals the automorphism order $k$, giving labeled weight $n!/k$.

Starting with one vertex, attach the next vertex to every subset of the old vertices and identify equal codes. Every graph occurs since deleting a vertex gives a graph from the previous order. At order eight only sizes 13, 14 and 15 are needed. The verifier checks the total labeled weight $\binom Nm$ in each generated layer.

## Excluding smaller orders

A graph is rigid if its automorphism group is trivial. Agreement on all graphs fixed by any nontrivial subgroup is equivalent to agreement on every nonrigid graph. A single nonidentity automorphism suffices by taking the cyclic group it generates. Orders zero and one have only one labeled graph each. At orders two through five the enumeration finds no rigid graph.

### Six vertices

Petr Bílek's [six-vertex catalogue](https://github.com/elsketak-web/chi1-graphs-n6/tree/0165e577b04f6de29454609843008719dadaf94e/data) provided the initial examples. The two families below occur in its file `solutions.txt.gz` at zero-based indices 82942 and 34629, respectively. The verifier rebuilds the relevant families and computes the degree tests without using the catalogue as input.

The verifier enumerates the nonconstant downward families satisfying $M_0=M_1=M_2=B=0$. The 156 types form a partial order under containment up to relabeling. Single-edge deletion generates the order. Start by accepting the empty graph and rejecting the complete graph. For a type with automorphism order $k$ the signed contribution is

$$
(-1)^m\frac{720}{k}\left(1,m,\binom m2,b(G)\right).
$$

At each step add all types with $k$ divisible by the next entry of $5,9,16,8,3,4,2,1$ to the covered set. Branch on undecided covered types. Acceptance forces all lower types and rejection forces all upper types, including types outside the covered set. Each branch is consistent since the accepted and rejected sets are already closed in their respective directions.

After each step, sum the contributions of accepted covered types. Each coordinate must be divisible by the greatest common divisor of that coordinate over all types still outside the covered set. A zero divisor requires a zero sum. Using the entire uncovered set for this test is valid even when some of its values have already been forced. At the last step the test is exact.

| Divisor | Covered | Extensions tested | Kept |
|---:|---:|---:|---:|
| 5 | 6 | 8 | 3 |
| 9 | 10 | 16 | 5 |
| 16 | 24 | 62 | 9 |
| 8 | 40 | 138 | 17 |
| 3 | 66 | 826 | 82 |
| 4 | 102 | 7,222 | 858 |
| 2 | 148 | 11,304 | 1,092 |
| 1 | 156 | 1,440 | 2 |

The two surviving properties are dual under $f(G)\mapsto 1-f(\overline G)$. The one with 6,352 accepted labeled graphs rejects all eight rigid types. The one with 26,416 accepts all eight. Neither allows a change on rigid graphs alone that preserves the accepted count. Their respective $M_3$ values are $-330$ and $330$. Thus the minimum real degree among nonconstant downward invariant properties on six vertices is 12, attained by exactly these two properties.

### Seven vertices

The counting argument appears in [Vipul Naik's orbital evasiveness notes, Section 7.14, line 802](https://github.com/vipulnaik/ark-conjecture/blob/59c22c947cd8b4759c127b8ed66a3d8c3a68b67b/notes/orbital-evasiveness-notes.md#L802). Here it applies directly to the coefficient of the full monomial.

Act by translations of the vertices modulo seven. Each graph outside the fixed set belongs to an orbit of size seven, so only the fixed graphs contribute to $M_0$ modulo seven. They are the unions of the three seven-edge distance classes. Multiplication by units modulo seven acts transitively on the classes and on pairs of classes. A nonconstant downward family therefore takes all unions of at most $j$ classes for $j=0,1$ or $2$. The three possible signed sums are $1,-2,1$. They are all nonzero modulo seven, so every such family has degree 21.

## The eight-vertex certificate

The set $A$ consists of the 15-edge types in [masks15.txt](masks15.txt). Write $S$ for all single-edge deletions of types in $A$, taken up to isomorphism. A bar denotes graph complementation applied to each type in a set.

| Edges | Accepted types |
|---:|---|
| 0 through 12 | All |
| 13 | All except $\overline A$ |
| 14 | As specified below |
| 15 | Exactly $A$ |
| 16 through 28 | None |

The 153 types in $A$ have weight 5,200,300. The shadow $S$ has 671 types and is disjoint from $\overline S$. A 14-edge type has a deletion in $\overline A$ exactly when its complement belongs to $S$. Therefore every 14-edge selection containing $S$ and avoiding $\overline S$ gives a downward family. The verifier also checks the required deletions directly.

### The 14-edge layer

There are 10 self-complementary types and 818 pairs of distinct complementary types. In each such pair the weights and the values of $b$ coincide, since $b(\overline G)=b(G)+168-12m$. Use the following rules.

1. Among the self-complementary types take exactly `78cf861 f96ac48 f96aa50 7f78841`.
2. In every pair meeting $S$, take the member in $S$.
3. In the pair containing `31eda70` take both types. In the two pairs containing `f8cf860` and `3eab861` take neither.
4. Of the four rigid types in the following table choose exactly two.
5. In each of the 142 remaining pairs take either member. The verifier uses the smaller code and checks both directions for closure and equal contributions.

| Code | Complement | $b$ | $x$ | $y$ |
|---|---|---:|---:|---:|
| `fa8f828` | `fb2aa18` | 40 | 1 | 0 |
| `fb2aa18` | `fa8f828` | 40 | 0 | 0 |
| `dfb0c88` | `f9e9242` | 41 | 1 | 1 |
| `f9e9242` | `dfb0c88` | 41 | 0 | 1 |

For a common labeling of the exchanged types, send vertices 0 through 7 of `f9e9242` to `01437256` in that order. The result is `ea9f828`. It is obtained from `fa8f828` by deleting edge 47 and adding edge 26.

None of the five special pairs in rules 3 and 4 meets $S$ or $\overline S$. In the coordinates (weight, weighted $b$), the selected self-complementary types contribute $(51{,}660,2{,}061{,}360)$. This exceeds half the total for all self-complementary types by $(2{,}520,105{,}840)$. Relative to taking one member of each pair, rule 3 cancels this excess exactly.

### Counts and degrees

For every selection the labeled counts in sizes 13, 14 and 15 are $32{,}241{,}860$, $20{,}058{,}300$ and $5{,}200{,}300$. The full counts elsewhere follow from the layer table. All selections give

$$
(M_0,M_1,M_2,M_3)=(0,0,0,-2{,}704{,}156).
$$

To sum $b$ over an entire layer count the $168$ possible adjacent pairs, each present in $\binom{26}{m-2}$ graphs for $m\ge 2$. In rule 4, if the chosen types have codes $u,v$, the verifier finds $B=40320(b(u)+b(v)-81)$. Four choices give $B=0$ and degree 25. The remaining two have $B=\pm40320$ and degree 26. In particular $y$ gives the adjacent and disjoint sums $240$ and $-192$.

For a fixed choice in rule 5 the six properties agree on every nonrigid graph. Each of the four degree-25 properties and each of the two degree-26 properties share exactly one of their two chosen rigid types. Every resulting unordered pair thus differs on precisely $2\cdot 8!$ labeled graphs. This distance is minimal. Any change on rigid graphs adds or removes complete orbits of weight $8!$, and equality of $F$ requires a gain and a loss in a changed layer.

Different decisions in rule 5 change the common value of both properties on a pair of types disjoint from all four rigid types. The resulting unordered pairs are distinct. Taking one member per free complementary pair gives $2^{142}\cdot4\cdot2=2^{145}$ pairs.

### More than $2^{260}$ distinct restrictions to nonrigid graphs

We can relax rule 5 while keeping the labeled count and weighted $b$ fixed. All 284 types in that rule are nonrigid. Each can be included or excluded independently as far as downward closure is concerned. Neither a type nor its complement occurs in the shadow $S$.

Exactly one of the 142 pairs has automorphism order 14. Keep either member of that pair. In each of the other 141 pairs call the smaller code the left member and the other the right member. Write $w_i$ for their common labeled weight and $b_i$ for their common value of $b$. The verifier checks that the vectors

$$
v_i=\left(\frac{w_i}{840},(b_i-40)\frac{w_i}{840}\right)
$$

have integer coordinates with $\sum_i v_{i,1}=1666$ and $\sum_i |v_{i,2}|=3446$.

Start with all 141 right members. For subsets $P,Q$ of the 141 indices, include the left members indexed by $P$ and remove the right members indexed by $Q$. These choices preserve the labeled count and weighted $b$ whenever

$$
\sum_{i\in P}v_i=\sum_{i\in Q}v_i.
$$

The first coordinate preserves total weight. The second then preserves the weighted sum of $b$. The two subsets can be recovered from the resulting selection by reading which left members are present and which right members are absent.

The first coordinate of a subset sum lies between 0 and 1666. The second runs from at least the sum of all negative entries to at most the sum of all positive entries. The difference between these endpoints is 3446. Thus the subset sums occupy at most $1667\cdot3447=5{,}746{,}149<2^{23}$ integer points. If $c_s$ counts the subsets with sum $s$, Cauchy–Schwarz gives a lower bound on the number of ordered choices $(P,Q)$,

$$
\sum_s c_s^2\ \ge\ \frac{(2^{141})^2}{5{,}746{,}149}\ >\ 2^{259}.
$$

The order-14 pair gives a further factor of two. All these choices are visible on nonrigid types, so they yield more than $2^{260}$ distinct restrictions to nonrigid graphs. For each restriction the same six choices of rigid types give eight unordered pairs of different degrees at the minimum distance. This proves the lower bound of more than $2^{263}$ unordered pairs. The verifier checks the vector totals and integer inequalities used in the bound.

### Reproducing the input

The 15-edge list is generated from graph types enumerated here. For the following six rows in order, scan types of the given automorphism order in decreasing canonical code. Accept a candidate if its deletion set is disjoint from the ten types in rules 3 and 4, from its own complementary deletion set, and from the complements of all deletions already selected. Stop the scan for each row once the indicated count has been taken.

| Automorphism order | Number taken |
|---:|---:|
| 32 | 1 |
| 36 | 1 |
| 6 | 1 |
| 4 | 1 |
| 1 | 108 |
| 2 | 41 |

The verifier checks equality of the regenerated set and the input, independently of file order. It also checks the input directly. No optimality of this selection procedure is required.
