# Ten graph values force four full-depth inputs of each output

[Paper](full-depth.pdf) · [LaTeX source](full-depth.tex) · [Expected output](expected.txt)

Consider an isomorphism-invariant graph property on ten vertices closed under edge deletion. Suppose it accepts graphs 1 and 4 and rejects graphs 10, 14, 15, 16, 18, 19, 20 and 21 of [the table](truth21.tsv). Theorem 1 shows that every deterministic edge-query tree computing the property reads all 45 edges on at least four accepted and at least four rejected labeled graphs. These inputs can depend on the tree. Theorem 1 prescribes no further entries. Invariance and closure under deletion still apply.

The proof compares two choices of first edge in the same action of a group of order eight. Among 39,200 joint assignments, 2,500 meet both vanishing-sum tests on the absent branches. Among those 2,500 assignments the absent orbit complexes have minimum fourth reduced Betti numbers of 2 at mark 01 and 4 at mark 89 over the field of two elements. Their total reduced Betti numbers agree, while their graded Betti numbers differ in exactly 1,250 cases.

Appendices A and B give a separate classification of all sublists of the 21 entries. At each of two levels a weaker and a stronger finite system exclude the same sublists. Level 0 excludes 608 and level 1 excludes 896. The unique shortest excluded sublist at level 1 adds entries 9 and 11 to the ten above. This minimum concerns the stated systems only. The paper leaves open the minimum number of observations for the tree conclusion, the sharpness of four, and the general evasiveness conjecture.

## Offline verification

Run from this directory. The C++ programs use only the C++20 standard library. The optional Python check requires Python 3.10 or later and no packages. Keep assertions enabled in both languages. None of the programs reads `expected.txt`.

For Theorem 1 alone, compile and run [verify.cpp](verify.cpp). It computes the ranks of the full augmented boundary matrices, including on assignments already excluded by their sums.

```sh
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic verify.cpp -o verify
./verify
```

The appendix uses [systems.cpp](systems.cpp). An independent implementation of the main calculation in [crosscheck.py](crosscheck.py) enumerates antichains and uses quotients by closed stars for the large binary ranks. To compare all three outputs in a POSIX shell after compiling `verify`, run

```sh
set -e
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic systems.cpp -o systems
{
  ./verify
  ./systems
  python3 -I -B -X utf8 crosscheck.py
} > actual.txt
diff -u expected.txt actual.txt
```

On Windows, use `.\verify.exe` and `.\systems.exe` and the corresponding Python command. Compare the lines after normalizing line endings. The first 51 lines come from `verify`, the next 36 from `systems` and the last 24 from `crosscheck.py`. Each block ends with `PASS` followed by a description of the check.

Both checks of Theorem 1 print ten rows beginning with `Grades`. For each mark the entries `[d,b]` give the nonzero reduced Betti numbers `b` in degree `d` of the absent orbit complex. The last number on the row counts completions with that pair of sequences. When the sequences differ, subtracting the sequence for 89 from that for 01 gives −2 in degree four, +2 in degree six and zero in every other degree.

## Input conventions and sources

- [truth21.tsv](truth21.tsv) gives the value, hexadecimal mask, edge count and a three-cycle automorphism. Number the data rows from 1. The least significant bit is edge 01, followed by 02 through 09, then 12 through 19 and so on through 89.
- [groups.txt](groups.txt) gives the catalogue number followed by permutations written as images of 0 through 9. The main programs use rows 36 and 425. The first three generators of row 425 generate the order-eight subgroup. The appendix code includes its additional permutations explicitly.
- [witnesses.txt](witnesses.txt) supplies the appendix witnesses. Each row after the header specifies an invariant downset by the masks of its maximal accepted types. The first 17 rows give their exact discrepancy sets in the first field. The final three rows illustrate omission of individual conditions.

The permutations are from Peiwei Wu and Qian Peng's [group catalogue](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/groups10.tsv) and [stabilizer catalogue](https://github.com/zxcipo753/akr-evasiveness-ten-vertices-and-twice-prime-powers/blob/d22958328ec56c3da42f41dd6bb31a024d822a59/data/stabilizers10.tsv). Keep their [MIT license](LICENSE-Wu-Peng.txt) with the data. The quantitative bounds are from [Ganz, version 1](https://hexagonmath.org/pdf/2612.05903v1). The appendix uses three lists from [Forced graphs and Hamming distance in ten-vertex evasiveness](https://github.com/zheng-2526/graph-query-bounds/blob/e0fdfdf604c855ba483744e50b593a53abd7f007/ten-vertex-witnesses/forced-graphs.pdf). The paper gives the detailed attributions and the boundaries of the comparisons.

## Typesetting

Run `pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error full-depth.tex` three times in a working directory containing a copy of the source. The bibliography is in the source.
