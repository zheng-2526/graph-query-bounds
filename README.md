# Graph query bounds

This repository studies deterministic decision trees that learn a graph property by asking whether individual edges are present.

## Ten vertices

[Four-block paths and edge queries on ten vertices](ten-vertices/four-blocks.pdf) gives conditional lower bounds from two tables of 32 graph values. The property is invariant under relabeling and closed under edge deletion. The complete-cut condition requires it to accept every disconnected graph and reject every graph with disconnected complement.

Under the complete-cut condition, if one table depends on the matching count in a four-vertex block and on two internal pair edges, every tree reads all 45 edges on at least four inputs of each output. Under weaker dependence assumptions the paper gives lower bounds on the number of inputs reaching worst-case depth 44 or 43 and restricts the first three queries.

The [finite checks](ten-vertices/verification/README.md) impose the complete-cut condition and profile B in the reduction of Wu and Peng. With one, two and three marked edges, respectively, exactly 575, 80 and 39 ordered table pairs pass both local tests. Passing the tests does not establish the existence of a tree that saves a query. The general ten-vertex problem remains open.

[Results and reproduction instructions](ten-vertices/README.md) · [LaTeX source](ten-vertices/four-blocks.tex) · [Verification program](ten-vertices/verification/verify.py)
