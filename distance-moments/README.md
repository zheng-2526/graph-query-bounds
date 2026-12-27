# A first-moment refinement of the ten-vertex distance bound

This supplement raises the general lower bound in [Corollary 2 of the ten-vertex paper](https://github.com/zheng-2526/graph-query-bounds/blob/fcac5f9cf119ccb1b41575ade4844a986e53d1ef/ten-vertex-witnesses/forced-graphs.pdf) from 933,181,200 to **933,231,600 labeled inputs**. The increase is 50,400. The argument rules out a short interval above the unique minimum in one finite calculation. It does not settle branch BI or the ten-vertex conjecture.

## Statement and inputs

Let $X$ be a relabeling-invariant property of simple graphs on $\{0,\ldots,9\}$, closed under edge deletion. We identify a property with its indicator and its family of accepted graphs. Let $B_{16}$ consist of all spanning subgraphs of relabelings of [Wu and Peng's sixteen generators](https://github.com/zxcipo753/akr-evasiveness-n10-homological-barriers/blob/41e234febf2b59da2c8ba248b01697156b927543/data/facets_model400_BI.txt). Distance counts labeled graphs on which the indicators disagree. A *type* is an isomorphism class, and its *weight* is the number of labelings, $10!/|\mathrm{Aut}(G)|$.

**Claim.** Suppose a deterministic edge-query tree for $X$ has depth at most 44. Assume $X$ accepts $W$, two five-cliques joined by a perfect matching, and $K_j\sqcup K_{10-j}$ for $1\le j\le4$. Then

$$
d(X,B_{16})\ge933\,231\,600.
$$

Compared with row three of Theorem 1 in the [original paper](../ten-vertex-witnesses/README.md), this proof also assumes the case $j=4$. We use it only to prevent omissions of disconnected graphs. Each such graph has a component of size $j\le5$, and $W$ covers the case $j=5$. [Wu and Peng, Theorems 4 and 5](https://doi.org/10.5281/zenodo.25068270) give the required acceptances for any hypothetical nonconstant nonevasive decreasing graph property on ten vertices. There is no condition on the second query.

We use the forced lists $\mathcal F,\mathcal G$ from equations (2) and (3) in Section 4 of the original paper. Under the hypotheses above, $X$ accepts at least one type from each list. The [verifier](verification/verify.cpp) reconstructs the lists from those formulas and checks the additional finite claims below. The proofs that the choices are forced and that the general case satisfies the hypotheses are external inputs.

## The only pair to consider

Sum over all labeled graphs $G$, including the empty graph. With $m=|E(G)|$, put

$$
 M_0(X)=\sum_G(-1)^m X(G),\qquad M_1(X)=\sum_G m(-1)^m X(G).
$$

Both sums vanish. At each leaf an unqueried edge pairs the two signs. For a nonconstant property the same cancellation holds on the present branch of the first query. By relabeling it holds for each prescribed present edge, and summing gives $M_1(X)=0$. The constant case is immediate. See also [Best, van Emde Boas and Lenstra, Section 4](https://ir.cwi.nl/pub/6921/6921D.pdf#page=15).

Let $a_o$ count odd-edge inputs added to $B_{16}$ and $r_e$ even-edge inputs removed. Since $M_0(B_{16})=-254\,192\,400$, separating changes by parity gives

$$
 d(X,B_{16})=254\,192\,400+2(a_o+r_e).
$$

For a type $H$ let $\downarrow H$ contain all spanning subgraphs of all its labelings. For each of the $12\cdot8=96$ pairs $P,Q$ from the lists, count the odd-edge inputs of $(\downarrow P\cup\downarrow Q)\setminus B_{16}$ once each. The smallest two counts are **339,494,400** and **361,267,200**. The unique minimizing pair has masks `1508c7284a47` and `1108842a5a4f`, in list order.

Suppose the claim fails. Then $a_o+r_e<339\,494\,400+25\,200$, so $X$ must accept the minimizing pair. For this pair put $Y=B_{16}\cup\downarrow P\cup\downarrow Q$. The extra even and odd counts in $Y$ are 339,292,800 and 339,494,400. We obtain

$$
 M_0(Y)=-254\,394\,000,\qquad M_1(Y)=-3\,085\,462\,800.
$$

Every connected even type in $Y$ outside the three forced families $\downarrow W,\downarrow P,\downarrow Q$ has at least 50,400 labelings. Thus $r_e=0$. An omitted connected odd type cannot have a proper supergraph in $Y$, since adding one edge toward that supergraph would give an omitted even type. The only possible omissions are therefore the two connected odd generators of $B_{16}$ other than $W$. They have 15 and 19 edges and weights 604,800 and 453,600, respectively.

## The obstruction

The number $s$ of odd-edge labeled graphs in $X\setminus Y$ is now **less than 25,200**. For a type $H$ outside $Y$, call the number of odd-edge labeled graphs in $\downarrow H\setminus Y$ its cost. Every type in $X\setminus Y$ costs at most $s$. The complete list below the strict cutoff has the following counts.

| Edges | Cost zero | Gcd of weights at cost zero | Positive cost below 25,200 |
|---:|---:|---:|---:|
| 9 | 0 | — | 7 |
| 10 | 4 | 25,200 | 12 |
| 11 | 0 | — | 3 |
| 12 | 362 | 25,200 | 1 |
| 14 | 34 | 75,600 | 0 |

Among these 423 types only the star $K_{1,9}$ has weight not divisible by 15. Its weight is 10. Both possible omissions have weights divisible by 15, and so does the deficit in $M_0$. Hence the star cannot be added. This excludes the sole positive-cost 12-edge type, which contains the star.

Now the required increase of $M_1-10M_0$ from $Y$ to $X$ is

$$
 3\,085\,462\,800-10\cdot254\,394\,000
 =541\,522\,800\equiv25\,200\pmod{50\,400}.
$$

A type of weight $w$ contributes, up to sign, $(m-10)w$. Both possible omissions and all 400 zero-cost additions contribute multiples of 50,400. Every 10-edge addition contributes zero. Only 9- and 11-edge additions remain. Their total contribution has absolute value at most $s$, since $|m-10|=1$ and each is counted once in $s$. No integer of absolute value less than 25,200 has the required residue. This proves the claim. The argument makes no assertion of attainability at the new endpoint.

## Finite verification

Masks use the vertex pairs $01,02,\ldots,09,12,\ldots,89$ in lexicographic order starting at the low bit. For exact isomorphism testing the program orders vertices by degree and the histogram of neighbor degrees. It branches on ties in the least color, then refines colors by adjacency to the vertex just chosen. The minimum resulting mask identifies the type. The orders attaining it differ by automorphisms, and all automorphisms preserve the branching rule. Interchangeable twins are counted with multiplicity.

Propagate host labels through connected single-edge deletions in descending size. Every connected spanning subgraph can be reached this way by keeping its edges throughout. The connected type counts are 55,588 for $B_{16}$ and 55,856 for $Y$. Both contain all disconnected graphs. Their disconnected contributions to $M_0,M_1$ are $9!$ and $45\cdot8!$. Indeed, the exponential generating function for all graphs with edge weight $-1$ is $1+z$, so the connected sum comes from $\log(1+z)$. For a prescribed present edge contract its endpoints and include the sign $-1$ of that edge. The sum over all nonempty subsets of any parallel class of size $r$ is $(1-1)^r-1=-1$. Thus the disconnected sum with that edge present is the negative of the disconnected sum on nine vertices, giving $8!$.

For the cutoff calculation start with all 106 tree types, generated by attaching leaves. At each edge count retain the connected types in $Y$ and the connected types outside $Y$ with cost below 25,200. Every connected graph with more than nine edges has a connected one-edge deletion, so adding one edge to the preceding retained layer finds every eligible type. Discard a candidate if any connected deletion was discarded, since cost cannot decrease as edges are added. Otherwise take the union of the sets of odd types outside $Y$ found below each deletion. Include the candidate itself if odd and outside $Y$. Disconnected deletions add nothing. Summing the weights of the distinct types gives the exact cost.

With a C++20 compiler, run from this directory

~~~sh
g++ -std=c++20 -O3 verification/verify.cpp -o verify
./verify
~~~

The check runs offline with no input files. Compare the output with [expected.txt](verification/expected.txt). It ends with `PASS`. The sixteen embedded masks are machine-readable data from [Wu and Peng's fixed revision](https://github.com/zxcipo753/akr-evasiveness-n10-homological-barriers/tree/41e234febf2b59da2c8ba248b01697156b927543). Their [MIT notice](https://github.com/zxcipo753/akr-evasiveness-n10-homological-barriers/blob/41e234febf2b59da2c8ba248b01697156b927543/LICENSE) is reproduced in the source and applies to those data.
