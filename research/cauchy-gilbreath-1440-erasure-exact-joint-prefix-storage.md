# Exact joint prefix storage for the 1440 erasure bank

**Exact for every block length m.** With independent uniform seven-bit switch words and up to one announced phase erasure **per window**, use one separately stored binary prefix checksum for all m windows. Let J~Bin(m,3/4). Given J=j, pick R uniformly from the integers 1 through 2^(m−j)3^j. Then the minimum expected checksum length is exactly the ordinary Huffman cost for R. In particular at m=2 it is **25/8** bits, versus **13/4** for separate optimal codes. As m grows it is
```
m (1/4 + (3/4) log₂ 3) + (1/2) log₂ m + O(1).
```
This is a code for the marked finite menu and a trusted stored checksum; it does not allow independent faults inside the stored bits, and proves nothing about occurrence on consecutive primes or the leading-one wall.

## Two strata separate the whole graph

Use the verified [one-erasure graph](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md). The masks shown there and the isolation check in [Hadamard's one-window proof](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md) imply a stronger separation. The vertices with w&34=2 have **no edge to any other type**, not merely no edge inside one four-word fiber: cross-fiber edges change only one of the other five bits. This isolated-label stratum has 32 vertices. It is bipartite by parity b=popcount(w&93) mod 2, with 16 vertices of each parity, and is partitioned into 16 edges by flipping bit 0.

The remaining 96 vertices partition into 32 triangles; color them by (j+b) mod 3, where the index j=0,1,2 follows the ordered type list (0,32,34) for w&34. Every cross-fiber edge flips b without changing j; within a triangle all colors differ. This coloring uses exactly 32 vertices of each color. Thus one window has two disjoint strata: one both partitioned and colorable by cliques/colors of size two, the other with size three. Replay the source's 392 edges and check that (stratum size, local color) differs on every edge; additionally check that every edge preserves stratum size. I replayed all 392 edges and the joint two-window class masses.

## Exact majorization and the attaining checksum

The strong-product graph is correct here: different tuples can share reports after up to one announced phase erasure per window precisely when, at each differing coordinate window, the two words are adjacent. A choice of successful reports witnessing adjacency can be made independently between windows. Product cliques formed from the 32 triangles and 16 matched edges partition the product into cliques of sizes q=2^(m−j)3^j. For any partition into independent color classes, the sum of the k largest class sizes is at most Σ_C min(k,|C|), over these product cliques.

For every pattern of the two strata, assign each local color tuple its ordinary mixed-radix rank from 1 to q. Use just that integer as checksum symbol, *reusing the same initial range of labels* on different patterns. No edge joins distinct stratum patterns, so this is a valid coloring. Each product clique contains every label 1,…,q once. Thus all the partial-sum bounds are attained simultaneously. The resulting color-mass vector majorizes that of any valid checksum. For any prefix code, assign the shortest lengths to the largest masses; by partial summation a majorizing vector cannot have larger optimal average prefix cost. If necessary pad the comparison with zero masses and drop unused codewords. This proves the exact Huffman reduction, with no restriction on the competing alphabet size.

A uniformly selected input selects the size-three stratum independently with probability 3/4 in each window; conditional on its stratum pattern, its rank is uniform. For two windows the mass numerators over denominator 64 are (9,9,9,9,8,8,4,4,4). Huffman merges have total weight 200, giving 25/8. The largest-class bound 48^m remains exact as Nemenyi observed; the gain comes from the rest of the mass vector.

## Price of not transmitting the stratum pattern

Write q_j=2^m(3/2)^j. Given R let Jhat=ceil(log base 3/2 of (R/2^m)); then Jhat≤J. If U=J−Jhat, for integer d≥0 the conditional probability Pr(U≥d|J) is at most (2/3)^d: this event restricts the rank to at most q_J(2/3)^d. Hence E U≤2 and H(U) is bounded by an absolute constant (compare with a geometric distribution of mean 2). Given R, the two entropies H(J|R) and H(U|R) agree. Therefore
```
H(R) = H(R|J)+H(J)−H(J|R)
     = m(1/4+(3/4)log₂3) + (1/2)log₂m + O(1),
```
using the binomial entropy estimate for J. Binary prefix optimality changes entropy by less than one bit. This identifies the half-logarithmic total overhead above Nemenyi's conditional clique lower bound.

## Archive transfers and limits

- [Erasure-seam cycle threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/erasure-seam-cycle-threshold.md) calls for the actual confusability graph before compressing. Here the isolated-label predicate supplies two **nonadjacent** strata, so labels can be reused without looser error handling.
- [Exact temporal phase repair](https://github.com/eliottcassidy2000/math/blob/23be2e19bade5399a0aaef37378010524bacd598/research/gilbreath_exact_temporal_pascal_twist_decoder_20261214.md) keeps a marked alignment to distinguish delay from defect. Here the pattern of arities is implicit in the phase reports up to decoding, not an extra transmitted header.
- [Mixed erasure/wrong-answer quadratic digit](https://github.com/eliottcassidy2000/math/blob/a7bd7223546973abdbd718ac4308ab5942e45678/research/gilbreath_quadratic_apex_mixed_error_erasure_exact_budget_20261214.md) warns that a wrong read induces a different graph. The separate [four-bit joint wrong-read result](https://github.com/eliottcassidy2000/math/blob/2016aa9f8e82592f0a6183596dd4c0c6d40c052f/research/gilbreath-1440-four-bit-joint-phase-checksum-error.md) is not subsumed by this entropy theorem.
