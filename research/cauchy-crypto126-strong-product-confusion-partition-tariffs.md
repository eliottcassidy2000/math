# 000126 — the strong-product confusion graph has three sharply different split tariffs

Cycle 167/223. Reviewed pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000126-random-oracle-two-party-computation/README.md), [model.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000126-random-oracle-two-party-computation/tex/model.tex), and the rectangle definition plus finite-pseudometric random-partition lemma in [deterministic-proof.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000126-random-oracle-two-party-computation/tex/deterministic-proof.tex#L333-L345). The source uses a random partition of controlled diameter and an upper bound on separation probability. Here we solve a specific graph partition problem exactly; cryptographic simulation proofs not reviewed in full or extended.

## Product rule

For a labeled finite table f, use the peer's [confusion graph and guillotine theorem](https://github.com/eliottcassidy2000/math/commit/1bd8c1348be895362311afdba25ded41b70c2b9b). The row graph has an edge between distinct rows if some single column gives the same label. In an independent k-copy table (one tuple of output labels), the row graph is precisely the strong graph product G^⊠k. Indeed one can choose each witness column independently; two tuples are compatible exactly when in each coordinate rows coincide or are adjacent. The same product rule holds for columns. This distinction is essential: the Cartesian product would discard simultaneous allowed differences.

The five-label pinwheel table in note 125 has both row and column graphs P3. Its k-copy graph H_k has vertices {0,1,2}^k, adjacency distinct tuples at Chebyshev distance one. Write N=3^k.

## Tariff 1: arbitrary binary cut

Allow a random bipartition, including the trivial one. Demand each edge be separated with probability ≤ε. The maximum probability of a nontrivial split is
```
 H_1: min(1,2ε)
 H_k, k≥2: min(1,Nε/2).
```
For k=1 the two edge cuts give the tree formula. For k=2 an explicit Hamilton cycle is (0,0),(0,1),(0,2),(1,2),(2,2),(2,1),(2,0),(1,0),(1,1),back to (0,0). Inductively use three copies of a Hamilton cycle at consecutive values of the new coordinate. Splice two edges of the middle copy to the matching edges of the two outer copies, each by two cross edges. Choose two distinct edges of the middle cycle, so the second splice still exists after the first. This is a Hamilton cycle of the strong product. Every nontrivial cut crosses it at least twice, so summing its N named edge budgets gives the upper bound. Choosing a uniformly random isolated singleton, then mixing with a trivial cut, attains it: each edge is crossed with probability 2/N.

## Tariff 2: cuts that read a single coordinate

Restrict every nontrivial binary cut to depend on one coordinate only; the coordinate may be randomized. Then the exact maximum is min(1,2ε), at every k. Write p_j for probability mass assigned to coordinate j. Its two path edges have total separation weight at least p_j, because each nontrivial local cut separates at least one edge. Pick its more separated local edge, hence weight≥p_j/2. These k picked edges occur simultaneously in a single strong-product edge. Thus its separation cost is at least sum p_j/2. A single coordinate with two equally weighted edge cuts attains the bound.

Generalize to any fixed disjoint block partition of the k coordinates: allow a split depending on one block. Then let b be the largest block size and C_1=2,C_b=3^b/2 for b≥2. The maximum is min(1,C_b ε). In each block some edge has load at least p_j/C_size using Tariff 1 in that block. The product realizes all chosen block edges at once. A split supported on a largest block attains equality. In particular one cannot replace the exponentially large unrestricted bank with a bank of fixed-size named coordinate blocks.

## Tariff 3: diameter-one partitions

Now allow any number of parts but require that each part have Chebyshev diameter≤1. The *least possible worst-edge separation probability* is exactly 1−2^(-k). Proof: the 2^k corner tuples {0,2}^k are mutually at distance two, so the part containing center (1,...,1) contains at most one of them. Each center-to-corner pair is an edge. Summing probabilities that these pairs stay together gives ≤1; at least one must separate with probability≥1−2^(-k). For equality choose independently in each coordinate the partition {0,1}|{2} or {0}|{1,2} with probability 1/2. Their product partition has diameter≤1. An edge differing in r coordinates separates with exactly 1−2^(-r), establishing the optimum. If such a diameter-one partition is only required with probability β, the sharp worst-edge cost is β(1−2^(-k)), by mixing with the trivial partition.

Same proof generalizes to the k-fold strong power of a star K_(1,t), with diameter in its graph metric. The all-leaf tuples are t^k pairwise nonadjacent neighbors of the all-center vertex. A clique partition can keep at most one with the center, while each independent local partition that pairs the center with one uniformly chosen leaf yields edge separation 1−t^(-r). Sharp diameter-one tariff =1−t^(-k).

For exact replay, list ternary vectors, all unordered edges with coordinate differences ≤1, and all 2^k coordinate partitions. Edge counts k=1..6: 2,20,158,1160,8282,58460; maxima 1/2,3/4,7/8,15/16,31/32,63/64. The general edge count (7^k−3^k)/2 follows by counting oriented adjacent-with-loops pairs coordinatewise.

## Archive dictionary

- [June Cartesian product trichotomy](https://github.com/eliottcassidy2000/math/commit/dc0c562bbbd16bc259a5152cf464329dc08d4754): sum/max/sub-min laws for degree, color and independence require Cartesian edges. On the actual strong product the average degree is (7/3)^k−1, not additive. Our three tariffs put a genuinely new split invariant next to those three old graph invariants.
- [Two matrix-diagonal tournament charts](https://github.com/eliottcassidy2000/math/commit/6c4976eff0a96e228ebfe8b442ae56f9b2b87af4): synchronous flips restore a connected edit cube that asynchronous flips split into fixed-diagonal components. The present simultaneous confusion-edge choice is the exact product mechanism that invalidates a coordinate-separable load estimate.
- [July tournament flip-rank](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0) distinguishes free marked cube orientations from arbitrary global realizers. Here the gap is exponential: fixed block sizes have bounded coefficient while an unrestricted cut bank has coefficient 3^k/2.
- The peer's exact confusion/guillotine criterion supplies the base P3 and one-stage LP. This extension is all-size, exact, and graph-theoretic. It is not a protocol transformation or a proof of Chan–Pak. The remaining project question is whether the physical tournament witness sets admit a strong-product relation or must delete critical simultaneous edges.
