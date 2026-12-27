# Five queries after changing only asymmetric graphs

Supplement to [Forced graphs and Hamming distance in ten-vertex evasiveness](../ten-vertex-witnesses/forced-graphs.pdf) · [Paper overview](../ten-vertex-witnesses/README.md) · [Verification](verification/README.md)

Appendix A of the paper gives a uniform lower bound of 768 full-depth inputs per output when only asymmetric graphs may change. The fourth query alone leaves this bound sharp for the signed-sum calculation. **Five queries raise the bound to 804.** A single example attains both prefix bounds while preserving the number of accepted graphs with each edge count.

## Statement

Inputs are subsets of the 45 edges of the complete graph on vertices 0 through 9. A graph is **asymmetric** if its only automorphism is the identity. Let $B_{33}$ consist of all spanning subgraphs of relabelings of [33 graphs](verification/b33.txt). As in Section 10 of the paper, form $B_+$ by adjoining all labelings of each of [1,802 further graphs](verification/both1802.txt).

Let $\mathcal R$ be the class of relabeling-invariant Boolean functions $X$ agreeing with $B_+$ on **every graph with a nontrivial automorphism**. We impose no monotonicity condition. This agreement fixes all individual values on graphs invariant under any nontrivial group of vertex permutations. Conversely, every graph with a nontrivial automorphism is fixed by the cyclic group it generates.

A query tests one edge. For disjoint sets $Y,N$ of edges already found present and absent, respectively, use the sign of the full graph

$$
E_X(Y,N)=\sum_{G\supseteq Y,\ G\cap N=\varnothing}(-1)^{|G|}X(G).
$$

For $0\le k\le44$, choose an adaptive prefix of $k$ queries, each on an edge still unqueried along that path. Sum $|E_X(Y,N)|$ over the $2^k$ answer strings. Write $b_k(X)$ for the minimum of this sum over prefixes. The next edge may depend on all previous answers. The prefix itself need not respect any symmetry.

**Theorem.** The exact uniform values are

$$
\min_{X\in\mathcal R} b_3(X)=\min_{X\in\mathcal R} b_4(X)=768,
\qquad
\min_{X\in\mathcal R} b_5(X)=804.
$$

All three minima stay the same if we also require $F_X=F_{B_+}$, where $F_X(z)=\sum_G X(G)z^{|G|}$. Every correct deterministic decision tree for any $X\in\mathcal R$ reads all 45 edges on **at least 804 accepting inputs and at least 804 rejecting inputs**.

**Scope.** The example attaining the three prefix minima is not monotone. For this very example every complete tree needs at least $10!$ full-depth inputs per output. The theorem leaves open the minimum five-query sum under downward closure and the minimum full-depth count over all functions in $\mathcal R$.

### Why a prefix gives a lower bound

Splitting a node preserves the sum with signs, so the triangle inequality gives $b_{k+1}(X)\ge b_k(X)$ for $k<44$. Remove repeated queries from a decision tree and extend any early leaf with fresh queries up to depth $k$. For $k\le44$ this leaves the set of inputs reading all 45 edges unchanged.

Below a node at depth $k$, every leaf with a free edge contributes zero to the signed sum of its output, by toggling that edge. The two output sums at the node are negatives of each other since its whole subcube has a free edge. Thus each output has at least $|E_X(Y,N)|$ full-depth inputs below the node. Summing over the actual nodes proves the bound.

For a fixed $X$, the minimum full-depth count per output equals $b_{44}(X)$. Indeed, after 44 queries, ask the last edge only if the two completions have different values. In that case the absolute sum is one and the last query gives one input of each output. In the other case the absolute sum is zero. This explains the distinction between an exact value of $b_5$ and the optimization over complete trees.

## Reduction to three disjoint edges

Put $m_X(H)=E_X(H,\varnothing)$. Write $t_H(g)$ for the number of edge subsets of $g$ isomorphic to $H$, let $n_H=t_H(K_{10})$ and put $q_H=10!/n_H$. All graphs include the isolated vertices needed to make ten vertices.

Each changed isomorphism type $[g]$ has $10!$ labelings. Counting pairs of a labeling and a copy of $H$ in it, the change in $m_X(H)$ from this type is $\pm q_H t_H(g)$. Hence

$$
m_X(H)\equiv m_{B_+}(H)\pmod{q_H}.
$$

For a convenient positive value on three disjoint edges, use $s_H=-m_X(H)$ and $U(Y,N)=-E_X(Y,N)$. Inclusion-exclusion gives

$$
U(Y,N)=\sum_{T\subseteq N}(-1)^{|T|}s_{Y\cup T}.
$$

**The same integer occurs wherever the same shape occurs**, across all answer strings and query orders. This is the constraint that will link the different branches.

The four values of $m_{B_+}$ for the empty set, a single edge, two adjacent edges and two disjoint edges are zero. Their steps $q_H$ are 3,628,800, 80,640, 10,080 and 5,760. Thus for a three-edge mark $H=Y\cup N$, only the top term survives for $B_+$. For $X$, the change is divisible by the gcd of $q_J$ over $J\subseteq H$. The last column gives the distance of $m_{B_+}(H)$ to the nearest multiple of this gcd. Here $P_j$ is a path on $j$ vertices.

| Three-edge shape | $m_{B_+}(H)$ | Gcd | Absolute sum for every answer, at least |
|---|---:|---:|---:|
| $K_3$ | 2,907,450 | 10,080 | 4,410 |
| $K_{1,3}$ | 638,280 | 1,440 | 360 |
| $P_4$ | 976,950 | 1,440 | 630 |
| $P_3\sqcup K_2$ | −127,860 | 480 | 180 |
| $3K_2$ | −151,008 | 1,152 | 96 |

This recovers the bound $8\cdot96=768$ in Appendix A. Suppose for a contradiction that a five-query prefix has sum less than 804. If any node at depth three uses a shape other than a matching, the sum is at least $180+7\cdot96=852$. Thus **all eight three-query nodes use matchings**, possibly on different edges.

Follow the all-present branch. At every node on it the absolute sum is below 804 by the triangle inequality. The steps above force $s_H=0$ for the empty set, a single edge and two disjoint edges. For three disjoint edges the residue is 96 modulo 1,152, so $s_{3K_2}=96$. This argument imposes no zero condition on the adjacent pair.

## The fourth query

The following table defines the variables used in the proof. The residue is for $s_H$, with the sign reversed from the column for $B_+$. The [offline calculation](verification/README.md) computes the displayed signed sums directly from the graph lists.

| Variable $s_H$ | Representative $H$ | $m_{B_+}(H)$ | $q_H$ | Residue |
|---|---|---:|---:|---:|
| $v$ | `01 02` | 0 | 10,080 | 0 |
| $u$ | `01 02 34` | −127,860 | 480 | 180 |
| $p$ | `01 12 23` | 976,950 | 1,440 | 810 |
| $r$ | `01 23 45` | −151,008 | 1,152 | 96 |
| $A$ | `01 23 45 06` | −154,908 | 96 | 60 |
| $B$ | `01 23 45 02` | 200,124 | 96 | 36 |
| $C$ | `01 23 45 67` | −67,776 | 768 | 192 |
| $L$ | `01 23 45 67 08` | −10,530 | 96 | 66 |
| $R$ | `01 23 45 67 02` | 41,724 | 32 | 4 |
| $D$ | `01 23 45 67 89` | −145,440 | 3,840 | 3,360 |

At a three-query node with $t$ absences, $U(Y,N)=(-1)^t r$ with $r=96$. Keep the factor $(-1)^t$ fixed for both children. If $e$ is the fourth edge, put $y=(-1)^t U(Y\cup\lbrace e\rbrace,N)$. The other normalized child has value $r-y$. With $I=[0,96]$ the increase in the sum of absolute values is

$$
|y|+|r-y|-r=2\operatorname{dist}(y,I).
$$

The new edge meets one, two or none of the matching edges. Within each cell, the alternatives are ordered by decreasing number of **absent** edges met. The table follows by inclusion-exclusion.

| $t$ | Meets one | Meets two | Meets none |
|---:|---|---|---|
| 0 | $A$ | $B$ | $C$ |
| 1 | $A-r,\quad A-u$ | $B-u,\quad B-p$ | $C-r$ |
| 2 | $A-r-u,\quad A-2u+v$ | $B-2u,\quad B-u-p+v$ | $C-2r$ |
| 3 | $A-r-2u+v$ | $B-2u-p+2v$ | $C-3r$ |

For example, let $t=2$ and let the new edge meet exactly one old edge, which is absent. Starting from all four edges, omitting one or the other absent edge gives a three-edge matching or $P_3\sqcup K_2$. Omitting both leaves two disjoint edges, with value zero. The entry is $A-r-u$.

## A zero sum that must split

Suppose the fourth edge meets none of the first three. Since $C\equiv192\pmod{768}$, the distance of $C-tr$ to $I$ is at least 96 for $t=0,3$. For $t=1,2$, the only value of $C$ giving distance less than six is 192.

For $C=192$ and $t=1$ the absent child has sum zero. For $t=2$ the present child has sum zero. In both cases the four queried edges form a matching with exactly two absences. We must account for the fifth query at this zero node.

Let the fifth edge meet $k$ matching edges, of which $h$ are absent. The table uses $U$ without the factor from the three-query node. To obtain the residue, substitute $r=96$ and $C=192$ and reduce the other terms using their steps.

| $(k,h)$ | Present child | Modulus | Residue | Distance to zero at least |
|---|---|---:|---:|---:|
| $(0,0)$ | $D-2C+r$ | 3,840 | 3,072 | 768 |
| $(1,1)$ | $L-C-A+r$ | 96 | 6 | 6 |
| $(1,0)$ | $L-2A+u$ | 96 | 30 | 30 |
| $(2,2)$ | $R-2A+r$ | 32 | 12 | 12 |
| $(2,1)$ | $R-A-B+u$ | 32 | 24 | 8 |
| $(2,0)$ | $R-2B+p$ | 32 | 6 | 6 |

For instance, in row $(2,1)$, omitting the absent edge touched by the fifth edge leaves shape $A$, omitting the other leaves $B$, and omitting both leaves the shape of $u$. The residue is $4-60-36+180\equiv24\pmod{32}$.

The two child sums are opposite, so their absolute values total at least 12. In the column meeting no old edge, **half the increase** from depth three to depth five is therefore at least

$$
(c_0,c_1,c_2,c_3)=(96,6,6,96).
$$

## How the shared values force an increase

Our hypothetical prefix has total increase less than $804-768=36$. Among the $\binom{3}{t}$ three-query nodes with $t$ absences, take one minimizing the increase through depth five. Denote its normalized present child by $y_t$.

For $t=1,2$ the selected increase is less than 12, since each group has three nodes. For $t=0,3$ it is less than 36. Hence the column meeting no old edge is excluded at all four selected nodes. Also $\sum_t\operatorname{dist}(y_t,I)<18$, since each term is at most half the corresponding increase. In particular

$$
-17\le y_t\le113,\qquad |y_i-y_j|<96+18=114.
$$

At $t=0$ the residues of $A$ and $B$ modulo 96 give just two possibilities in that interval.

**Case 1. The first row uses $A=60$.** In the next row $A-r=-36$ is outside the interval. Subtracting $A-u$, $A-r-u$ and $A-2u+v$ from $A$ gives $u,r+u,2u-v$. Their distances to the nearest multiple of 480 are 180, 204 and 120. Thus both middle rows must use the $B$ column.

The four possible differences $y_1-y_2$ are $u,p-v,2u-p,u-v$. Their residues modulo 480 are $180,-150,30,180$. Only $2u-p=30$ is possible, so $y_2=B-2u$. As $p\equiv810\pmod{1440}$, we get $2u\equiv840\pmod{1440}$.

* If the last row uses $A$, then $y_0-y_3=r+2u-v\equiv936\pmod{1440}$.
* If the last row uses $B$, then $y_2-y_3=p-2v\equiv810\pmod{1440}$.

The least absolute representatives are $-504$ and $-630$. Both violate the difference bound.

**Case 2. The first row uses $B=36$.** If row $t=1$ uses $B$, the difference $y_0-y_1$ is $u$ or $p$. If row $t=3$ uses $B$, the difference $y_0-y_3$ is $2u+p-2v$. Their residues modulo 480 are $180,-150,210$, so neither row can use $B$. Both must use $A$. Now $y_1-y_3$ is $2u-v$ or $r+u-v$, at distance 120 or 204 from the nearest multiple of 480. This too is impossible.

This proves $b_5(X)\ge804$. The integers are shared, but the fourth edge was free to depend on the three answers.

### A finite cross-check

One can also keep just the shared residues modulo 1,440. Set $p=810$, $v=0$ **modulo 1,440**, and take

$$
u\in\lbrace 180,660,1140\rbrace,\quad A=60+96i,\quad B=36+96j,\quad 0\le i,j<15.
$$

For each tuple and each row $t$, evaluate every expression $y$ in the first two columns of the fourth-query table. Replace its distance by $\min(1440-z,\max(0,z-96))$ for the least nonnegative residue $z$ of $y$. This takes the smallest distance among all integer lifts and can only lower the cost. Let $f_t$ be the minimum of those distances and $c_t$. Each tuple is used for all four rows before taking the weighted minimum.

| $u$ | Tuples | Minimum of $f_0+3f_1+3f_2+f_3$ |
|---:|---:|---:|
| 180 | 225 | 30 |
| 660 | 225 | 18 |
| 1,140 | 225 | 30 |

The 675 tuples give the same lower bound $768+2\cdot18=804$.

## One function attaining all three prefix minima

Start with $B_+$. In each row of the [143 pairs](verification/swaps143.tsv), remove all labelings of the left graph and add all labelings of the right graph. Call the result $X_0$. All 286 graphs are asymmetric and pairwise nonisomorphic.

* Each left graph has vertex 9 isolated. The 33 generators cover the five unions of two cliques on complementary vertex sets, so $B_+$ accepts every disconnected graph.
* Each right graph is connected, has at least 17 edges and has maximum degree at least seven. The connected generators of $B_{33}$ have maximum degree at most six. The 1,802 additions have at most 16 edges. Thus each right graph was rejected.
* Each pair has the same edge count and each side has $10!$ labelings. Therefore $F_{X_0}=F_{B_+}$. All changed graphs are asymmetric, giving $X_0\in\mathcal R$.

**The example is not downward closed.** Every removed graph is a spanning subgraph of a nine-clique and an isolated vertex. That supergraph has a nontrivial automorphism and remains accepted. The empty graph remains accepted and the complete graph remains rejected, so upward closure fails too.

The four sums through two queries vanish for $X_0$. For the other variables needed at the fourth query we obtain

$$
(u,p,r,A,B,C)=(-13740,13770,96,60,-13692,192).
$$

Ask `01`, `23`, `45` first. After these answers relabel the three pairs so that the $t$ absent edges come first. Use the table in those labels. All sums here are $U=-E_{X_0}$, without the normalization factor.

| $t$ | Fourth edge | Answer | $U$ | Fifth edge | Absent child | Present child |
|---:|---|---:|---:|---|---:|---:|
| 0 | `06` | 0 | 36 | `24` | 30 | 6 |
| 0 | `06` | 1 | 60 | `12` | 54 | 6 |
| 1 | `02` | 0 | −48 | `04` | −6 | −42 |
| 1 | `02` | 1 | −48 | `04` | −42 | −6 |
| 2 | `67` | 0 | 96 | `02` | 80 | 16 |
| 2 | `67` | 1 | 0 | `08` | −6 | 6 |
| 3 | `02` | 0 | −78 | `14` | −78 | 0 |
| 3 | `02` | 1 | −18 | `14` | 0 | −18 |

Each row has weight $\binom{3}{t}$. The absolute sums at depths three and four both total 768. Only the zero in the sixth row increases the total at depth five. It occurs three times and costs 12 each time. This realizes 804 and proves all the claimed prefix minima, including those with fixed $F_X$.

### The full-depth count of the example

Consider the accepted graph `028ec34c4a38` in the right column of row 16. Toggling any one edge gives a connected graph with at least 17 edges and maximum degree at least seven, hence outside $B_+$. None of the 45 neighbors is isomorphic to any right-column graph. For this check label each vertex by its degree and the sorted list of its neighbors' degrees. The multiset of the ten labels differs for every such comparison. Thus $X_0$ rejects all 45 neighbors.

The graph has $10!$ distinct labelings. Each forces all 45 queries, since leaving even one edge unqueried would give the same answers on a rejected neighbor. After repeated queries are removed, the last query pairs each such labeling with a rejecting sibling. The rejecting path determines the last edge, so flipping that edge recovers the accepting labeling uniquely. This proves the bound of $10!$ per output for this example.

## Reproduction and sources

Run the [verifier](verification/verify.py) from this directory with Python 3.10 or later and a C11 compiler, either GCC or Clang.

~~~sh
python -I -B verification/verify.py
~~~

The [verification notes](verification/README.md) explain the counts and [expected transcript](verification/expected.txt). All tests run offline.

For the signed-sum bound see [Best, van Emde Boas and Lenstra, Theorem 4](https://ir.cwi.nl/pub/6921/6921D.pdf). For a related count of full-depth inputs at a query-tree node using group orbits for increasing properties, see [Ganz, Theorem 4.1](https://hexagonmath.org/pdf/2612.05903v1#page=9). [Wu and Peng's ten-vertex computations](https://doi.org/10.5281/zenodo.25068270) provide background on fixed points and ordinary enumeration. [Their discussion of Barrier D3](https://github.com/zxcipo753/akr-evasiveness-n10-homological-barriers/blob/41e234febf2b59da2c8ba248b01697156b927543/paper/main.tex) explains why changes on asymmetric inputs can affect the ordinary sum while escaping nonidentity fixed-point tests. Sections 5 and 10 and Appendix A of the [companion paper](../ten-vertex-witnesses/forced-graphs.pdf) give the counting method, the construction of $B_+$ and the three-query bound used here. The [Wu–Peng notice](verification/LICENSE-Wu-Peng.txt) accompanies the reused data.
