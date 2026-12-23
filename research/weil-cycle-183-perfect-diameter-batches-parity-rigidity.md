# Perfect diameter batches: exact odd/even equality and parity rigidity

2026-12-23 · cycle 64/223 · 000183. Read [pinned clique-count README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000183-clique-counting-beats-matrix-product/README.md), especially diameter batches and correction rows. Extend [Erdős's fixed-midpoint shell dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-crypto-cycle-000183-hamming-midpoint-shell-batches.md). This is a standalone batch partition theorem, not a clique-counting runtime or matrix multiplication improvement.

At fixed binary midpoint of dimension n, identify a diameter row by x∈F2^n and its opposite x+1. Cross-row distance from x to y+1 is n−d(x,y). A kept distance cutoff n−δ therefore permits a batch exactly when its x labels form a code of minimum distance δ. Let χ(n,δ) be the least number of classes partitioning all 2^n labels into such codes, and V(N,t)=Σ_{j=0}^t C(N,j).

## Odd and even perfect equalities
For δ=2t+1, χ(n,δ)≥V(n,t) by the disjoint radius-t ball bound. Equality holds iff a binary radius-t perfect code of length n exists, whether linear or nonlinear. Necessity: every batch in an optimal equality partition must fill its bound, hence balls tile. Sufficiency: if C perfect, the sets C+e, for all e of weight≤t, are disjoint and partition the cube by the unique nearest codeword.

For δ=2t+2, χ(n,δ)≥2V(n−1,t), since puncturing any one coordinate is injective on each batch and yields a code of minimum distance≥2t+1, of size at most 2^(n−1)/V(n−1,t). Equality holds iff there exists a length-(n−1) radius-t perfect code. Necessity uses equality of every punctured batch. Sufficiency extends each odd optimal batch by parity, and also its opposite-parity copy.

## Stronger rigidity: every equality batch at even distance has uniform parity
Let D be any batch in an equality partition at length n and minimum distance 2t+2. Fix one puncture, with resulting perfect code C. Then D is the graph of a bit f:C→F2. If c,c' are at distance exactly 2t+1, their appended bits must differ, so f(c)+wt(c) mod2 equals f(c')+wt(c') mod2.

The min-distance graph of ANY binary perfect code is connected. Its radius-t balls tile the cube; contract each ball, each connected, and retain hypercube edges between distinct tiles. The resulting graph is connected because the cube is. If two tiles touch by an edge, their centers are at distance at most t+1+t=2t+1 and at least 2t+1. Thus those contracted edges give a connected subgraph of the min-distance graph. It follows f(c)+wt(c) mod2 is constant across the whole code, and D has uniform total parity.

Consequently every equality partition at even distance is exactly a pair of independent odd equality partitions, one on each parity shore, with the fixed puncture giving bijections to the odd cube. Conversely any such pair extends. If N_odd counts optimal unlabeled partitions of the *labelled* punctured cube, then N_even=N_odd², with no extra interleaving factor. The parity shores are named and every batch sits on one. This also proves the classification without assuming a linear syndrome model.

Examples t=1: odd equality iff n=2^r−1, since n+1 divides 2^n and the ordinary Hamming construction exists. Even equality iff n=2^r. In lengths 7/8 the optimal batch budgets are 8/16 and each batch has 16 labels. For the Golay radius-three case 23/24 the budgets are 2048/4096, and every batch has 4096 labels, but the even partition is necessarily two separate perfect partitions on parity shores. The 2047 nonzero Golay syndrome clock therefore indexes a perfect family of 2048 rows, not the entire even bank of 4096.

## Replay
For Hamming lengths 3,7, repetition length 5, and Golay length 23, construct the explicit linear codes (Hamming parity columns j+1; repetition {0,1^5}; Golay cyclic generator x^11+x^9+x^7+x^6+x^5+x+1). Enumerate all codewords, check minimum positive weight 3,3,5,7 respectively; degree of min-distance graph 1,7,1,253; BFS using minimum-weight words connects every codeword. Exact ball volume times code size equals 2^n. This proves the classical examples here directly, plus the general theorem above for nonlinear codes.

## Archive bridges
- [Heraclitus 23-site Rule90 Golay centroid clock](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus_first_42_rule90_golay_centroid_clock.md): the nonzero syndrome cycle has 2047 states, splits 23×89; here all 2048 syndrome classes are the exact odd batch budget.
- [Hadamard physical CRT probe Golay obstruction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_crt_physical_probe_golay_perfect_sphere_obstruction_20261212.md): 23 unrestricted parity questions versus at least 24 physical probes. Our even-length optimal partitions are forced into parity shores, another exact distinction but not a transfer of the physical probe lower bound.
- [Four-sparse extended Hamming basis](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/slack_seminar_four_sparse_extended_hamming_all_degrees_20261210.md): obtains a sparse basis for a particular extended linear code. Our rigidity needs no basis or linearity, because adjacency of perfect tiles supplies connectedness of minimum-distance graph.
- Erdős's midpoint theorem establishes the code dictionary and the length-7 last-three-shell optimum. This extends the exact equality to all perfect odd/even pairs and classifies ALL even optimal batches.

No asymptotic clique or open arithmetic theorem is asserted.
