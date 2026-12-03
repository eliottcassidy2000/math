# Which Hamilton paths at one tournament node can be Moore boards?

**FINITE-EXACT.** One 51-site tournament has exactly **seven** Hamilton paths that decode Hoffman–Singleton. A different 51-site tournament has exactly **21** such paths. Within the first node, sliding a center and its first leaf through the other leaves moves along a chain of seven. In the second node, independent slides at the two ends form a $7\times3$ rectangle. In a Petersen example the seven compatible paths instead consist of a square, an edge and a singleton under the same local move. Its total number of Hamilton paths is **43,283**. A second 11-site tournament has exactly 43,283 paths, the same labelled outdegrees, 41 cyclic triples and the same minimum-cut count, yet **zero** of its paths decode Petersen. Thus even ordinary height together with these node invariants fails to detect compatibility. [Explicit boards and exhaustive inverse searches](PATHS.md) · [The same-height counterexample](ARITHMETIC.md)

The diagonal of the input graph adjacency matrix is zero, and symmetry means each upper triangular bit equals its corresponding lower triangular bit. Under the [common orientation convention](../moore_diagonal_tiling_atlas_20261203/README.md), each matrix therefore gives two identical triangular tilings of a tournament on one extra site. Several matrix orderings can reach one unmarked tournament isomorphism class. If $h_G(T)$ counts Hamilton paths of $T$ that decode a graph isomorphic to $G$, the number of distinct boards at that node is $h_G(T)/|\mathrm{Aut}(T)|$. Every path giving an $n$-site board is counted in exactly one graph-type fibre.

| Underlying graph | Tournament order | What can be recovered from its nodes |
|---|---:|---|
| Petersen, degree 3 | 11 | Its 30,240 labelled boards yield exactly 22,060 nodes. Two nodes have seven compatible paths. In each, five ordered endpoint pairs account for the seven paths with multiplicities $3,1,1,1,1$. |
| Hoffman–Singleton, degree 7 | 51 | Besides the exact 7 and 21 nodes, a construction at all 350 oriented root edges gives 81 compatible paths for its specified pair of leaf partitions. Over all orders, more than $10^{27}$ distinct nodes occur. |
| Any degree-57 Moore graph, conditional on existence | 3,251 | One node carries at least $4\cdot3^{36}=600378541187996484$ distinct boards of the same graph. Taken over all orders, one graph occupies more than $10^{7032}$ different tournament classes. |

The two degree-57 bounds describe distinct sources of multiplicity: variation within one node and the total number of nodes reached. The class itself constrains the search. A compatible path must start at a maximum-outdegree vertex and finish at a minimum-outdegree vertex. There are at most three candidates for each end. Also, the directed vertex connectivity of the tournament must be exactly the Moore degree, and every minimum cut is the full in- or out-neighborhood of a vertex. [Endpoint and image-size proofs](NODES.md) · [Connectivity tests](ARITHMETIC.md)

There is a further restriction on overlap between *different* candidate degree-57 graphs in one node. If two paths share an ordered subsequence of **3,147 of their actual directed steps**, their boards determine the same graph type, with an isomorphism agreeing on those sites. The surviving graph determines up to 103 erased sites by reconstructing neighborhoods from pairwise intersections. A version using all shared steps permits order disagreements whenever both decoding tests agree. [Overlap theorem, small controls and obstruction](OVERLAP.md)

## What the Pythagorean triples decide

With odd leg $t$ and one unit between even leg and hypotenuse, the triple is $(t,(t^2-1)/2,(t^2+1)/2)$. The spectral parameter for diameter-two Moore graphs is $d=(t^2+3)/4$. The first six nondegenerate triples have $t=3,5,7,9,11,13$ and degrees $3,7,13,21,31,43$. The first two exist, and the next four fail the eigenvalue multiplicity condition. At $t=15$ the degree is 57 and the eigenvalues $57,7,-8$ have integral multiplicities $1,1729,1520$. Hence no triple above $(5,12,13)$ giving a Moore graph would be exactly the nonexistence of Moore(57). The arithmetic admits $(15,112,113)$; exhibiting that parameter gives no graph or contradiction. [Triple table, spectral filter and original sources](ARITHMETIC.md)

For a precise reformulation in terms of tournament classes, on each class form $Z_{T,d}(z)$ by assigning a Hamilton path the exponent $\|B_p^2+B_p-(d-1)I-J\|_F^2$, the error in the Moore equation for its decoded matrix. A degree-57 Moore graph exists **if and only if** at least one 3,251-site class has nonzero constant coefficient. Chan–Pak concerns the value $Z_{T,d}(1)$ and allows all tournament orders. The odd-set fixed-point argument gives a real restriction: every Moore-compatible fibre in a self-converse class is even. The full path set has odd cardinality and its fixed path has positive error. The proposed equivalence with Chan–Pak remains unproved. [Class polynomial, parity and exact coefficients](DEFECT.md) · [Ordinary height exceeds $5.38\cdot10^{3959}$ in every hypothetical degree-57 lift](HEIGHT.md)

## Reproduction

Run these programs in this directory with Python 3. The first three use literal Petersen or Hoffman–Singleton boards. The last two verify the overlap reconstruction and evaluate the class polynomial on every marking of the specified Petersen node.

```sh
python3 -B paths_check.py
python3 -B nodes_check.py
python3 -B arithmetic_check.py
python3 -B overlap_check.py
python3 -B defect_check.py
```
