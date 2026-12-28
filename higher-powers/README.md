# Modular degree on eight vertices

[Read the five-page note](higher.pdf) · [LaTeX source](higher.tex) · [Offline verifier](verify.py) · [Expected output](expected.txt)

Fix any decreasing graph property $X$ of real multilinear degree 24 on eight vertices. Keep its values on all graphs with a nonidentity automorphism. Choose one fair bit independently for each of the 3,696 rigid isomorphism classes. This samples all $2^{3696}$ invariant Boolean completions $Z$ uniformly. The completions have no monotonicity or count constraints.

Write $d_q$ for the largest degree of a monomial whose ordinary multilinear coefficient is nonzero modulo $q$.

## Exact laws

Modulo 64, each count below is a multiple of $2^{3683}$.

| Degree | 24 | 25 | 26 | 27 |
|---|---:|---:|---:|---:|
| Count in units of $2^{3683}$ | 1 | 1,023 | 3,072 | 4,096 |

Modulo 128, the answer uses three counts among the rigid types accepted by $X$ with an odd number of edges.

- $N$ counts all such types.
- $J$ counts those with edge count congruent to 3 modulo 4.
- $B$ counts those with an odd number of unordered incident edge pairs.

Let $\sigma=\cos(\pi N/2)$. Set $\tau=\sigma$ if both $J$ and $B$ are even, and $\tau=0$ otherwise.

| Threshold $h$ | Probability that $d_{128}(Z)\le h$ |
|---:|---:|
| 24 | $2^{-21}(1+\tau 2^{-921})$ |
| 25 | $2^{-6}(1+\sigma 2^{-923})$ |
| 26 | $1/4$ |
| 27 | $1$ |

For the specific $X_{24}$ in [Polynomial degree on eight vertices, fixed revision](https://github.com/zheng-2526/graph-query-bounds/tree/94666e99ba19050402508ee5eb700c88ea9739e5/eight-vertices), the counts are $(654,344,404)$. The exact number with $d_{128}=24$ is $2^{3675}-2^{2754}$.

## Exactly five degree distributions at 128

All five possible pairs $(\sigma,\tau)$ occur, even among decreasing bases accepting the same number of labeled graphs at every edge count. Section 5 gives three exchanges I, II, III in the eleven-edge layer of $X_{24}$. Write $(i,j,k)$ for the indicators of these exchanges. The new base has $(N,J,B)=(654-i-j,344-i-j,404+k)$.

| Exchanges | $\sigma$ | $\tau$ |
|---|---:|---:|
| None | -1 | -1 |
| I | 0 | 0 |
| I and II | 1 | 1 |
| III | -1 | 0 |
| All three | 1 | 0 |

The **bases** share an edge histogram. They can have different values on nonrigid graphs. For each base separately, the **completions** keep its nonrigid values and have no histogram constraint.

## What changes at 128?

The vector of signed subgraph counts in Section 2 is uniform on its residue group through modulus 64. At 128 its largest **relative** deviation from uniformity is $2^{-921}$ and its total variation distance from uniformity is $2^{-925}$. These quantities refer to the vector. Individual degree thresholds can average out some or all of the discrepancy.

Thirteen explicit rigid types suffice for uniformity at 64. At 128, sixteen even-edge rigid types give uniformity within the cosets of a subgroup of order $2^{16}$. The remaining calculation uses the standard Fourier product for independent subset sums on a quotient of order 32. Equation (2) gives the full translated law. The five degree distributions concern the projected thresholds. We make no claim that every quotient translation is realized by a decreasing property.

## Reproduce the calculation

Run [verify.py](verify.py) by itself under Python 3.10 or later with assertions enabled.

~~~sh
python -I -B verify.py
~~~

The program uses the standard library and exact integers. It reads no data files and makes no network requests. It builds the graph atlas by adjoining a vertex in every possible way, checks the orbit totals in each edge layer, classifies edge triples, and checks the two lists by both rank and subset sums. It computes the 32 quotient counts by integer additions, checks the eight nontrivial character moments, and tests all 32 translations. The output should match [expected.txt](expected.txt) line for line and end in **PASS**.

Edge bits run from 01 at the low end to 67 at the high end in lexicographic order. The 171 masks used only for the example are embedded in the verifier from [the fixed list of maximal types](https://github.com/zheng-2526/graph-query-bounds/blob/94666e99ba19050402508ee5eb700c88ea9739e5/eight-vertices/maxima.txt). The program reconstructs their deletion closure, checks the twelve exchange types against all their one-edge neighbors and verifies all eight resulting bases. It checks the high coefficients both by signed subgraph counts and directly by counting copies in complements.

## Build the PDF

Run the following command three times in a directory containing [higher.tex](higher.tex), using a current TeX distribution with Latin Modern.

~~~sh
pdflatex -no-shell-escape -halt-on-error higher.tex
~~~

The source contains the tables and references. It suppresses PDF timestamps and random trailer identifiers. Matching bytes across builds also requires the same TeX engine, package versions and fonts.
