# Fixed graphs and edge counts do not determine polynomial degree

[Preprint](rigid-pairs.pdf) · [LaTeX source](rigid-pairs.tex) · [Verification notes](verification/README.md) · [Expected output](verification/expected.txt)

A decreasing graph property accepts a family of simple graphs closed under relabeling and edge deletion. Consider two pieces of information about the property.

* For each edge count, how many **labeled** graphs does it accept? These numbers form the coefficients of $F_X(z)=\sum_G X(G)z^{|G|}$.
* What is its value on **each graph with a nonidentity automorphism**? This is equivalent to giving the accepted fixed graphs for every nontrivial subgroup of the vertex permutation group. Even after prescribing any present and absent edge sets preserved separately by the group, the fixed complexes agree face by face for two properties sharing these data.

**Eight is the least number of vertices where these data can leave the real multilinear degree undetermined.** At eight vertices we give properties of degrees 25 and 26 that differ on just $2\cdot8!=80{,}640$ labeled graphs. That is the smallest distance between distinct eight-vertex properties with the same data.

## The exchange

A rigid graph has trivial automorphism group. Each of its types contains $8!$ labeled graphs. Changing a property while preserving the specified fixed graphs can only change rigid types. Preserving $F$ requires both a gain and a loss in any changed layer.

The construction in Section 3 has a common choice of all layers outside size 14. It uses [153 types with 15 edges](verification/masks15.txt) to determine which 14-edge graphs must be accepted and which must be rejected. Complementary types in the remaining part of that layer give room for an exchange.

| Property in the drawing | Removed type | Added type | Sum for an adjacent pair | Sum for a disjoint pair | Degree |
|---|---|---|---:|---:|---:|
| Before | — | — | 0 | 0 | 25 |
| After | `fa8f828` | `f9e9242` | 240 | −192 | 26 |

Each sum runs over accepted graphs containing the two specified edges, with sign $(-1)^{|G|}$. In the common labeling on page one the second mask becomes `ea9f828`. Deleting edge 47 and adding edge 26 takes the left graph to the right graph, increasing the number of adjacent edge pairs from 40 to 41.

The basic construction gives $2^{145}$ unordered pairs. A further count using Cauchy–Schwarz gives **more than $2^{263}$ unordered pairs** in total. They all have the same $F$. The fixed graphs agree within each pair. Across the construction there are more than $2^{260}$ distinct restrictions to nonrigid graphs.

The separation concerns polynomial degree. Both properties require all 28 edge queries in the worst case by the [prime-power theorem of Kahn, Saks and Sturtevant](https://doi.org/10.1007/BF02579140). The question grew out of an exchange in [a ten-vertex example](../ten-vertex-witnesses/README.md). The proof here is independent of that example.

## Why eight is minimal

At orders two through five, [Erdős and Rényi](https://users.renyi.hu/~p_erdos/1963-04.pdf#page=2) showed that every graph has a nonidentity automorphism. At seven vertices the cyclic argument of [Rivest and Vuillemin](https://people.csail.mit.edu/rivest/pubs/RV75.pdf#page=4), in the [explicit form given by Naik](https://github.com/vipulnaik/ark-conjecture/blob/59c22c947cd8b4759c127b8ed66a3d8c3a68b67b/notes/orbital-evasiveness-notes.md#L799-L806), forces degree 21 for every nonconstant decreasing property.

At six vertices an exhaustive calculation on 156 graph types identifies precisely two nonconstant decreasing properties of minimum degree 12. They are dual. One accepts all eight rigid types and one accepts none. Neither permits a rigid exchange. The paper identifies both in [Bílek’s public catalogue](https://github.com/elsketak-web/chi1-graphs-n6/tree/0165e577b04f6de29454609843008719dadaf94e/data) for comparison. The check constructs its own graph types.

## Offline reproduction

From this directory, with Python 3.10 or later and its standard library, run

~~~sh
python -I -B verification/verify.py
~~~

The [verifier](verification/verify.py) checks the 153 masks, regenerates their set independently of file order, performs the smaller-order checks and verifies the counts used in both constructions. Compare the transcript to [expected.txt](verification/expected.txt). It ends with `PASS`.

For the paper copy [rigid-pairs.tex](rigid-pairs.tex) to an empty directory and run the following command **three times** there.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error rigid-pairs.tex
~~~

The source includes the diagram, all certificate masks and the bibliography. It uses Latin Modern, AMS packages, booktabs, TikZ, geometry, microtype, fancyhdr, xcolor and hyperref. Two builds with the same MiKTeX pdfTeX 1.40.28 installation and fonts in separate clean directories gave byte-identical PDFs.
