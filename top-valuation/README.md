# The top coefficient of a graph property with three prescribed circulant types

[Read the paper](top-valuation.pdf) · [LaTeX source and bibliography](top-valuation.tex) · [Verification code](verify.py) · [Inputs](cases.json) · [Expected output](expected.txt)

## Result

Let $p\ge53$ be prime, $N=\binom p2$, $B=\binom N{2p-1}$, and $E=E(K_p)$. Choose three distinct full multiplier orbits on unordered pairs of distinct distances in $\mathbb F_p^\times/\{\pm1\}$. A full orbit has length $(p-1)/2$. Consider properties of simple graphs on $p$ vertices invariant under vertex permutations and closed under edge deletion. The maximum accepted size is $2p$ edges, and exactly the three chosen circulant types are accepted at that size.

Let $a_S$ be the ordinary integer multilinear coefficient of the indicator in the original edge variables. Among properties with $a_E\ne0$, the maximum $p$-adic valuation satisfies

$$
\lfloor\log_p B\rfloor-34\le\max v_p(a_E)<\log_p B.
$$

This remains true after fixing any of the allowed nonempty prescriptions below. The precise maximum is open.

Theorem 1 gives a simultaneous construction. Choose any positive integers $k,K$ in the indicated ranges and set

$$
1\le k\le\left\lfloor\frac{2p-71}{26}\right\rfloor,\qquad
D=\left\lfloor\frac{2p-5-4k}{11}\right\rfloor,\qquad
1\le K\le\log_p B-34 .
$$

* For each nonempty graph type $H$ without isolated vertices and with at most $D$ edges, choose any residue for $a_{E\setminus E(H)}$ modulo $p^k$. It holds for every placement of $H$.
* Independently choose any multiple of $p$ modulo $p^K$ for $a_E$. The constructed integer $a_E$ is nonzero. Either order of $k$ and $K$ is allowed.
* Let $U=\binom{N-1}{2p-1}-3p!/(2p)$ be the exact maximum of $|a_E|$ in this class before prescribing residues. The same construction achieves $0\le U-|a_E|<B/10^{12}$ throughout the explicit range. The gap is at most $Bp^{-6+o(1)}$ as $p$ grows.

The explicit estimate uses two disjoint stars in each graph of the reserved antichain. Bounding the number of graphs containing both stars controls the loss from reserving these graphs. A long progression of sums of orbit sizes then lets us meet the prescribed top residue close to the maximum. The final antichain adjustment preserves the integer top coefficient.

For $p=53$, the explicit range gives $D=8$, $k=1$, and $K$ up to 58. The output label `K_max` refers to the largest integer covered by this bound.

Corollary 3 uses Theorem 5 (Antichain theorem) in the companion preprint *Prescribing high-degree coefficients of graph properties at prime order*, distributed as `prescribed-coefficients.pdf`. For fixed $0<\delta\le1/2$ and $0<\varepsilon<1/5$, the joint conclusion extends to sufficiently large primes with

$$
D=\lfloor\delta p\rfloor,\qquad
1\le k\le2p-2-4D+(1/5-\varepsilon)D
$$

and the same bound on $K$. In particular, $D=(p-1)/2$ allows $k\le(1/5-\varepsilon)D$. The explicit range is proved in full here.

Corollary 10 realizes all nondecreasing degree sequences $N-D\le d_1\le\cdots\le d_k\le N$ with $d_1<N$ over the rings $\mathbb Z/p^j\mathbb Z$, using one property per sequence. If $N$ first occurs at $j$, the top valuation is forced to be $j-1$. These results leave open optimal prescription ranges and the minimum modular degree of general decreasing properties.

## Reproduce the finite checks

Use Python 3.10 or later with assertions enabled. From this directory run

```sh
python -I -B verify.py --check
```

The script reads `cases.json`, compares its report with `expected.txt` and prints it. Omit `--check` to print the report without comparison. All arithmetic is exact. The script uses only the standard library, writes no files and needs no network access.

| Check | Scope |
| --- | --- |
| Parameter inequalities | All 154 primes from 53 through 1009 and 5,407 allowed pairs $(p,k)$. Exactly 489 have $11D+4+4k=2p-1$. |
| Absolute value | Count completions of two disjoint stars and compare with the probability formula for every listed prime from 53 through 1009. Check the small cases $p=53,59,61$, the starting value $h=20$ of the decreasing bound and both ranges of the remaining terms by integer arithmetic. |
| Rigid cores | Two samples per order at $p=53,59$, for 86 graphs. Check automorphism orders by grouping identical open neighborhoods and searching for isomorphisms on the quotients. |
| Circulants | Check full types at the six listed prime orders, fixing the image of zero by translation. |
| Antichain | At $p=53$, enumerate 9,632,088 edge subsets of 100 marked graphs through the relevant ranks up to three. Test 400 ordered embedding pairs for the ranks through two. Four additional examples include the $p=109$ equality case. |
| Auxiliary components | Check additive orders and exact subset sums modulo the relevant prime powers by cyclic bit shifts. Two cases cover all $11^5$ residues. A further check combines the two primes 67 and 149 at the same position. |
| Progression | Compare the block construction of Lemma 8 and the largest eligible term with direct enumeration of subset sums on small abstract inputs. |

The auxiliary examples supply their own odd starting orders $s$ to test Section 6 locally. The first prime beyond the count $C_{23}$ is checked separately. The script does not enumerate the entire space of graph properties or establish an explicit starting prime for Corollary 3.

## Build the PDF

The bibliography is embedded in the source. Run the following commands in a writable directory containing a copy of `top-valuation.tex`. A standard PDFLaTeX installation with Latin Modern, AMS packages, `booktabs`, `microtype`, `titlesec`, `fancyhdr`, `geometry`, `xcolor` and `hyperref` suffices.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error top-valuation.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error top-valuation.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error top-valuation.tex
```

The source suppresses PDF creation dates and trailer identifiers in pdfTeX. Layout and binary output can vary across TeX distributions.

