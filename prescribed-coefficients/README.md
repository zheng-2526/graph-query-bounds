# Prescribing high-degree coefficients of graph properties at prime order

[Paper](prescribed-coefficients.pdf) · [LaTeX source](prescribed-coefficients.tex) · [Verifier](verify.py) · [Expected output](expected.txt)

Let $p$ be the number of vertices and $N=\binom p2$. Consider Boolean graph properties invariant under all vertex relabelings and closed under edge deletion. Fix any three full multiplier orbits of two-distance circulants. The largest accepted graphs have $2p$ edges, and only the three chosen types occur there.

## Results

- **Theorem 1.** Put $D=(p-1)/2$. For fixed $0<\varepsilon<1/5$, sufficiently large primes $p$ and integers $1\le k\le(1/5-\varepsilon)D$, prescribe every ordinary multilinear coefficient omitting 1 through $D$ edges modulo $p^k$. Each omitted graph type gets an independent residue. The full coefficient may be any multiple of $p$ modulo $p^k$ and is nonzero over the integers.
- **Theorem 2.** For any fixed $0<\delta\le1/2$, take $q=\lfloor\delta p\rfloor$. The same conclusion through $q$ missing edges holds for $1\le k\le 2p-2-4q+(1/5-\varepsilon)q$. In particular, $k\le\gamma p$ works when $\gamma>0$ is fixed and $(19/5)\delta+\gamma<2$.
- **Corollary 3.** For every nondecreasing list of integers $N-q\le d_1\le\cdots\le d_k\le N$ with $d_1<N$, there is a single property whose exact degree over $\mathbb Z/p^j\mathbb Z$ is $d_j$ for all $1\le j\le k$. Its real degree is $N$.
- **Theorem 5.** An antichain allows ranks 1 through $q$ to be assigned after any permitted choice of $(2p-1)$-edge types. The resulting changes leave the entire integer full coefficient fixed. The theorem gives the precise geometric conditions on the antichain.
- **Propositions 7 and 8.** At $p=17$, the full coefficient can be prescribed to be any multiple of 17 modulo 4913, together with arbitrary residues modulo 289 for the coefficients missing one edge, two adjacent edges and two disjoint edges. This is a separate finite result through two missing edges.

The asymptotic results are existence theorems. They leave open the numerical starting point and the sharpness of the tradeoff. They do not settle the general graph evasiveness conjecture.

## Reproduce the finite checks

Use Python 3.10 or later with the standard library only. Keep both input files beside `verify.py`. The program reads them relative to its own location. It makes no network requests and writes no files.

```sh
python -I -B verify.py
```

Compare the output with [expected.txt](expected.txt). A failed check exits with an error. To obtain a concrete choice for any four integer representatives, run for example

```sh
python -I -B verify.py --target 0 1 2 3
```

In order, these are the full coefficient modulo 4913 and three coefficients modulo 289 omitting one edge, an adjacent pair and a disjoint pair. The first argument must be divisible by 17. The default target is the example shown. Its prefix lengths are 96, 116, 263 and 60.

### Reconstruct the property at 17 vertices

Each mask uses 34 hexadecimal digits. Bit zero is the least significant bit. The edge order is lexicographic on pairs $(i,j)$ with $0\le i<j<17$.

1. In [witness-p17.txt](witness-p17.txt), each of 578 `U` rows gives one 33-edge graph and each of 288 `L` rows gives a pair of graphs with 31 and 32 edges.
2. In [two-edge-bases.txt](two-edge-bases.txt), each of 576 rows consists of a kind and a 29-edge mask. Formula (B.1) expands it to four graphs. The 288 rows of kind 0 adjust adjacent pairs and the 288 of kind 1 adjust disjoint pairs. The verifier also regenerates these masks deterministically.
3. Use all the listed graphs in forming the initial family for Proposition 8. Accept graphs of at most 32 edges that contain no listed graph as an ordinary subgraph, together with the top graphs and all their subgraphs. The top graphs are all relabelings of the circulants with distance pairs $\{1,2\},\{1,3\},\{1,5\}$ modulo 17.
4. Take the indicated number of rows from the beginning of each of `U`, `L`, kind 0 and kind 1 in file order. Add every graph in each selected row, always with every vertex relabeling. The program prints the four resulting integer coefficients.

The smaller certificate of Proposition 7 uses only the first file. Its initial coefficients differ from those of Proposition 8. The verifier checks it separately.

### Coverage and limits of the checks

The program calculates canonical forms by refining ordered partitions, branching on all choices in the first unresolved cell and comparing complete adjacency encodings. For the larger certificate it verifies all 3,458 types, their automorphism orders, the 90,720 upper neighbors of the 31-edge types and all one-edge deletions from the 33-edge types. It checks the 83,521 initial residue pairs and two independent correction periods of length 289. The Cartesian product gives all 6,975,757,441 quadruples.

Further tests cover a separate two-column calculation with six singular direction choices out of sixteen, small group-ring products in dimension two and integer bounds on code counts for four large odd orders. The size tests alone require no primality hypothesis. They do not prove the general theorems.

## Typeset the paper

The bibliography is included in the source. Run the following command three times in a working copy of this directory to resolve all internal references.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode prescribed-coefficients.tex
```

The source uses standard pdfLaTeX packages, including Latin Modern, AMS-LaTeX, geometry, booktabs, microtype, xcolor, titlesec, fancyhdr and hyperref. Byte-for-byte PDF reproduction also depends on the engine and font versions.

