# Polynomial degree on eight vertices

[Read the paper](eight.pdf) · [LaTeX source](eight.tex) · [Offline verifier](verify.py) · [Expected output](expected.txt)

The minimum real multilinear degree of a nonconstant monotone graph property on eight vertices is **24**. In the paper, properties are invariant under vertex relabeling and closed under edge deletion. The variables are the 28 edge indicators of a labeled simple graph.

## Five sharp gaps

Compare two distinct nonconstant decreasing properties agreeing on every graph with a nonidentity automorphism. The table gives the largest absolute difference in real degree when the indicated counts also agree. The counts use accepted **labeled** graphs.

| Shared counts | Maximum gap | Degrees of witnesses |
|---|---:|---|
| Total accepted | 4 | 24 and 28 |
| Two totals, for even and odd edge counts | 3 | 24 and 27 |
| Numbers accepted at each edge count | 2 | 24 and 26 |
| Joint counts by sorted degree sequence and triangle count | 1 | 24 and 25 |
| Those joint counts and the signed total of three-edge paths | 0 | 25 and 25 |

The signed total weights each accepted graph by $(-1)^{|E(G)|}$ and counts every three-edge subset forming a four-vertex path once. Other edges are allowed. The upper bounds hold without the nonrigid agreement condition. The six witnesses from Section 4 each accept 102,744,608 graphs. Every pair differs on **80,640 inputs**, the minimum positive distance at fixed total and nonrigid values.

The lower bound is a short orbit argument modulo four. The matching examples and the count below use finite computations. Every monotone example still requires all 28 edge queries in the worst case by the prime-power theorem of Kahn, Saks and Sturtevant.

## Which path count matters?

Adding the number of **induced** four-vertex paths to the joint histogram still allows a gap of one. Section 6 exchanges two rigid types that each have 19 induced paths. Their ordinary three-edge path counts are 55 and 51. This changes the real degree from 24 to 25.

For a decreasing property of real degree 24, every invariant Boolean function with the same nonrigid values has degree 24 modulo 8. Also fixing all edge counts cannot extend this guarantee to modulus 16. Fixing the joint degree-sequence and triangle counts does extend it to modulus 16, and the degree-25 example shows why the guarantee ends before modulus 32. These modular degrees use the ordinary integer coefficients reduced modulo the indicated power of two.

## All invariant completions at fixed nonrigid values

Start from **any** decreasing property of real degree 24. Fix only its values on nonrigid graphs. Each of the 3,696 rigid types may be accepted or rejected independently. This gives $2^{3696}$ invariant Boolean functions. We impose no monotonicity or count conditions on them.

Section 6.3 counts these functions by their degrees modulo 16 and 32. Each entry is a multiple of $2^{3690}$, with the multiplier shown below.

| Degree modulo 16 | Degree 24 modulo 32 | Degree 25 modulo 32 | Degree 26 modulo 32 | Total |
|---|---:|---:|---:|---:|
| 24 | 1 | 15 | 16 | 32 |
| 25 | 0 | 16 | 16 | 32 |
| **Total** | **1** | **31** | **32** | **64** |

The two degrees modulo 16 occur equally often. Modulo 32, the three degrees occur in the ratio $1:31:32$. The proof fixes the values on all but six rigid types and accounts for all 64 assignments on those six.

## One decreasing class in full

Fix both the edge counts and the nonrigid values of the particular property $X_{24}$ in Section 4.

| Degree | Number of decreasing properties |
|---:|---:|
| 24 | 1,724,547 |
| 25 | 2,311,433,824 |
| 26 | 235,964,671,609 |

Among these 238,277,829,980 properties, pairs with degree gap two realize every positive distance in the class, precisely $80{,}640k$ for $1\le k\le21$. These distribution and distance claims refer to this class only.

Even if only its nonrigid values are fixed, all 20,475 ordinary monomials of degree 24 have nonzero coefficients in every invariant Boolean completion. The degrees modulo 4 and modulo 8 are both 24.

## Reproduce the finite checks

Place [verify.py](verify.py), [maxima.txt](maxima.txt) and [swaps.txt](swaps.txt) together. Run the following in their directory with Python 3.10 or later.

~~~sh
python -I -B verify.py
~~~

The verifier uses the standard library and integer arithmetic, with no network access or external graph catalog. It reconstructs all 12,346 graph types and the single-edge deletion order, tests the six witnesses and the two further exchanges, checks the modular formulas on every rigid type, counts the decreasing class, and verifies the 21 swaps. The last line is **PASS**. Compare the complete output with [expected.txt](expected.txt). The program reads only the two mask files. Expected output is never used as input.

Edges appear as bits from low to high in lexicographic order, starting with 01 and ending with 67. The first file lists the 171 maximal types defining $X_{24}$. The second gives the removed and inserted types at each step of the distance construction. Its starting property is the fixed accepted set from Section 7 together with the left column. Both lists also appear in Section 9 of the paper.

## Build the paper

The LaTeX source embeds the diagrams, data and bibliography. In a working directory containing the source, run the following command three times with a current TeX distribution.

~~~sh
pdflatex -no-shell-escape -halt-on-error eight.tex
~~~
