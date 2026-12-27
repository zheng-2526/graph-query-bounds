# Four-block paths and edge queries on ten vertices

[Read the preprint](four-blocks.pdf) · [LaTeX source](four-blocks.tex) · [Finite checks](verification/README.md)

A deterministic decision tree receives a labeled simple graph on ten vertices and asks whether individual edges are present. The paper gives conditions on two small tables of graph values that force long paths in every such tree. The ten-vertex case of the Aanderaa–Karp–Rosenberg conjecture remains open.

## What the two tables test

The property is invariant under relabeling and closed under edge deletion, with acceptance denoted by 1. The main theorem assumes the **complete-cut condition**. Every disconnected graph is accepted and every graph with disconnected complement is rejected.

Arrange a four-vertex block and three pairs along a path. Join consecutive blocks completely, with all other edges between blocks absent. The large block can be at an end or in the interior. In each position choose the union of 0, 1, 2 or 3 perfect matchings inside the large block, and independently choose the three internal pair edges. Each position gives a table of 32 values.

A coordinate is active when changing it alone can change the answer. Theorem 1 applies to either table in which the matching count is active. The count in the last column applies to **each output separately** in every tree whose worst-case depth equals the bound in that row.

| Additional active pair edges in that table | Lower bound on worst-case depth | Lower bound on inputs at that depth per output |
|---|---:|---:|
| At least two | 45 | 4 |
| At least one | 44 | 224 |
| No further requirement | 43 | 10,080 |

With an active matching count, a tree of depth at most 44 cannot start with three pairwise disjoint edges on any input. With an additional active pair edge in the same table, the second query must meet the first after either answer. Section 5 gives restrictions on the answers at the third query.

The proof of Theorem 1 and the restrictions in Section 5 require no graph enumeration. Corollary 2 separately uses the [complete-cut theorem of Wu and Peng](https://doi.org/10.5281/zenodo.25068270) to derive consequences for a hypothetical nonconstant property decidable in fewer than 45 queries. The input count at depth 45 retains the complete-cut hypothesis.

## What the computation establishes

Sections 7 and 8 assume the complete-cut condition and profile B in the reduction of Wu and Peng. Section 7 revisits their 26-edge graph. A separate calculation in Section 8 counts **distinct ordered pairs of tables** passing two specified fixed-point tests. Each test requires mod-two acyclicity after every assignment to the marked internal edges of distinct pairs.

| Number of marks | A tree of depth at most 44 forces the tests if it has | Exact number of table pairs passing both tests |
|---:|---|---:|
| 1 | Any first query | 575 |
| 2 | A second query disjoint from the first on some branch | 80 |
| 3 | Three pairwise disjoint initial queries on some branch | 39 |

The labels $B$ and $B^*$ come from [Engström's Theorem 14](https://arxiv.org/pdf/math/0512421#page=17). For profile $B^*$ apply the results to the dual property first, as in Section 6. Each certified pair has its own extension to a decreasing graph property meeting the indicated local conditions. The certificates provide no decision tree. No further group tests are imposed on these extensions.

From this directory, use Python 3.10 or later with its standard library.

~~~sh
python -I -B verification/verify.py
~~~

The [verifier](verification/verify.py) rebuilds the containment relations and upper bounds, verifies all three sets of certificates, and checks the two local calculations for the 26-edge graph. It operates offline. The [verification notes](verification/README.md) describe the data format and source versions. The [Wu–Peng MIT notice](verification/LICENSE-Wu-Peng.txt) accompanies the data used from their project.

## Building the paper

Copy only [four-blocks.tex](four-blocks.tex) to an empty directory and run the following command **three times** there to resolve all cross-references.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error four-blocks.tex
~~~

The bibliography and the vector diagram are in the source. The build uses pdfLaTeX with Latin Modern, AMS packages, booktabs, enumitem, TikZ, geometry, microtype, fancyhdr, xcolor and hyperref. It needs no external images, bibliography processor or shell commands from TeX. The supplied PDF was built using MiKTeX pdfTeX 1.40.28. Builds with the same toolchain and fonts were byte-identical in separate clean directories.
