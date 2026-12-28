# Block cancellation and the degree of graph properties modulo four

[Read the paper](block-cancellation.pdf) · [LaTeX source](block-cancellation.tex) · [Verification program](verify.py) · [Expected output](expected.txt)

Let $n=4q$ with $q=2^d$ and $d\ge 0$. Fix any partition of the vertices into four equal blocks. For every nonconstant graph property invariant under vertex relabeling and closed under edge deletion, **some monomial contains all the cross edges and has coefficient nonzero modulo four**. The monomial may depend on the partition.

The minimum degree modulo four is $6q^2=3n^2/8$. The minimum modulo two is $4q^2=n^2/4$. Both are attained by accepting graphs with fewer than $4q^2$ edges. On eight vertices this gives degrees 24 and 16. The coefficient at each set of 24 edges for that threshold is 2 modulo four.

These are degrees of the unique multilinear polynomial in the original edge indicators, with the exact values 0 and 1 on Boolean inputs. Complementing the output preserves the support of positive-degree terms and the degree, so the support and degree conclusions of Theorem 1 also hold for increasing properties. The proof gives a real-degree lower bound. Sharpness for real degree in general is a separate question.

## The two theorems

**Theorem 1** is the support and degree result. Sections 7–9 prove it. If a property attains the degree minimum modulo four, the coefficient on the cross-edge set itself must be nonzero modulo four for every balanced four-partition. A decreasing minimizer modulo four accepts $4K_q$ and rejects $K_{q,q,q,q}$. An increasing minimizer rejects $4K_q$ and accepts $K_{q,q,q,q}$.

**Theorem 2** concerns a different extremum. Fix a prime $p$ and $m\ge 2$ labeled copies of a finite nonempty set $B$. A permutation group $P$ acts independently in each block, forming $U=P^m$. A transitive group $R$ permutes blocks and preserves the labels within them. Let $D$ consist of all edges between different blocks. Subtract from the sum of a weight over all subsets of $D$ its sum over the graphs fixed by every element of $U$. Call the difference $\Delta$.

For each fixed action, Sections 2–6 determine the minimum of $v_p(\Delta)$ over each of three classes. If all point orbits of $P$ are singletons, the minima are infinite. If any point orbit has size other than a power of $p$, the minima are zero. The remaining formulas in Theorem 2 depend on $p$, $m$ and the multiplicities of orbit sizes.

For example, take $p=2$ and three blocks of four vertices. In each block, allow two disjoint pairs to flip independently. The three minima are different.

| Class | Allowed weight | Minimum | An attaining difference |
| --- | --- | ---: | ---: |
| I | Any integer weight invariant under $U$ and $R$ | 1 | 6 |
| G | A nonconstant decreasing graph property times $(-1)^{\lvert G\rvert}$, with all internal edges absent | 2 | −62,891,500 |
| T | A weight in G whose property is an upper threshold on edge count | 3 | 1,080 |

For the second row, accept up to seven edges and also a star with eight leaves and three isolates. The third row accepts up to two edges. The first row uses one for each perfect matching between two copies of the designated first pair with all other edges absent, and zero elsewhere.

## Why the hypotheses matter

- The fixed graphs for an intransitive $P$ are unions of rectangles between point orbits in distinct blocks. In general there is more than one rectangle per pair of blocks.
- The improvement in G uses the freedom to exchange equal-sized point orbits. Section 7 gives identical invariant interiors that reduce the guaranteed exponent from 3 to 1, with $\Delta=-14$.
- Divisibility of $\Delta$ alone cannot show that a coefficient survives. Section 8 checks the four-vertex fixed sum separately. The calculation needs the full quotient symmetry furnished by identical interiors and vertex relabeling.
- The threshold calculation in Lemma 5 concerns symmetry under every variable permutation. A graph property need only be invariant under vertex permutations. No general classification of minimum degrees at odd primes is asserted.

## Sources and scope

Section 10 compares the four-block argument with earlier work. The four-vertex chain is in [Rivest and Vuillemin, Figures 10–11](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1974/Archive/ERL-m-472.pdf#page=25). The transitive counting argument is in [their 1975 Lemma 2](https://people.csail.mit.edu/rivest/pubs/RV75.pdf#page=3) and [1976 Lemma 4.1](https://people.csail.mit.edu/rivest/pubs/RV76b.pdf#page=6). [Kleitman and Kwiatkowski](https://doi.org/10.1016/0095-8956(80)90057-X) count in separate coordinate orbits and give an odd-coefficient argument for a substantial subcase. The orbit count in the proof of their Theorem 3 uses the full group preserving the chosen clique partition.

[Dodis and Khanna, Theorem 2](https://cs.nyu.edu/~dodis/ps/space-time-icalp.pdf#page=6) give an asymptotic quadratic lower bound modulo two. At power-of-two orders, the balanced-cut result follows directly from [Döring, Marx and Wellnitz, Theorem 4.1](https://arxiv.org/pdf/2407.06801v1#page=20) and [Curticapean and Neuen, Lemma 4.11](https://arxiv.org/pdf/2407.07051v3#page=19). For properties increasing under homomorphisms, [Ganz, Proposition 15.1](https://hexagonmath.org/pdf/2612.05897v1#page=44) gives an odd coefficient on the complete multipartite graph itself under a parity condition. The threshold lemma uses the carry form of Kummer's theorem in [Granville, Section 1, page 1](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/granville.pdf#page=1).

For class T both the exponent and the first threshold attaining it follow from [Anni, Ghitza and Medvedovsky, Theorem 9, Remark 10 and Propositions 12–13](https://math.colgate.edu/~integers/y46/y46.pdf#page=8). The same calculation supplies the subset count in the construction for class G. The proof for arbitrary weights and properties uses a separate bound on the number of active factors, a matching argument in the binary equality cases and explicit witnesses.

## Verify the finite examples

Use Python 3.10 or later with the standard library. From this directory run

```sh
python -I -B verify.py --check
```

A successful run prints the counts and ends with `PASS`. The `--check` option also compares every output line with [expected.txt](expected.txt). Without it, the program recomputes the same output without reading that file. Run with assertions enabled. No downloaded data, third-party packages or network access are needed.

The proof in the paper does not depend on computation. The checks have the following scope.

- For $(m,q)=(2,1),(2,2),(2,3),(2,4),(3,1),(3,2),(4,1)$, the script considers every subgroup of $S_q$, every transitive subgroup of $S_m$ and $p=2,3,5$. This gives 162 cases. It enumerates all cross-edge sets. It obtains I from nonfixed orbit sizes, G from ordinary graph isomorphism classes and T from alternating partial sums. With two blocks of four, 65,536 labeled graphs give 192 types under permutations preserving the block system and 191 ordinary graph types.
- For two pairs per block and $m=2,3,4$, it enumerates spaces of binary stabilizer equations of ranks smaller than the proposed exponent for G. It uses cyclic block permutations and independent exchanges of the two cells in each block. The orbit size of a space divides that of an inner graph orbit mapping to it. This test checks divisibility without enumerating every large graph. The column `exceptional_orbits` counts rank-one or rank-two space orbits with twice the rank in active cells.
- It compares Newton sums and coefficient valuations for 81,006 prefixes, then checks threshold sums and the relevant witness counts for all partitions of $1\le q\le8$, $2\le m\le4$ and $p=2,3,5,7$, plus seven additional cases.
- It tests all 22 nonempty proper decreasing families invariant under vertex permutations on four vertices, the alternating-group example, the fixed-interior example and the vanishing quotient. It checks the symmetric minimum for $1\le N\le80$, $p=2,3,5,7$ and $1\le k\le8$ by finite differences.
- It compares the two integer expressions for the restricted coefficient and the fixed sum modulo four for all 650 thresholds at orders 4, 8, 16 and 32. It also checks the attaining degrees through order 64 and the modulus-five example at order 20.

## Build the paper

Use a LaTeX installation with pdfLaTeX, Latin Modern, AMS packages, geometry, booktabs, microtype, xcolor, titlesec, fancyhdr and hyperref. The bibliography is in the source. From this directory, the following PowerShell commands keep intermediate files in a separate build directory.

```powershell
$env:SOURCE_DATE_EPOCH = '1767225600'
$env:FORCE_SOURCE_DATE = '1'
New-Item -ItemType Directory -Path 'build' -Force | Out-Null
foreach ($pass in 1..3) {
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=build block-cancellation.tex
    if ($LASTEXITCODE -ne 0) { throw "pdfLaTeX failed on pass $pass" }
}
```

The resulting file is `build/block-cancellation.pdf`. The source omits dates and the trailer identifier. Byte identity depends on the TeX installation and font versions.
