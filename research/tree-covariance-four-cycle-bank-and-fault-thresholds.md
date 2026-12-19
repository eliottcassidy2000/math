# Binary tree reconstruction from covariance marks: the exact four-cycle law

[Euler's covariance/LCA reconstruction](https://github.com/eliottcassidy2000/math/blob/58dd513b16b4be4223ee94f01de539bd8c4c04e0/research/euler-marked-tree-broadcast-census-and-lca-crosswalk.md) uses the full named covariance matrix. It is natural, after the [broadcast/seam discussion](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/research/tree-broadcast-named-leaves-thinning-and-census-cut.md), to ask how much placement matters when only a bank of its entries is read.

Take an unknown complete rooted binary hierarchy on N=2^n named leaves, n≥2, with sibling order ignored and depth known. Each physical read of a pair gives its exact LCA depth (equivalently its exact calibrated stationary covariance λ^(2(n−h)) for 0<λ<1). Here one error means a wrong pair report, not a corrupted or erased broadcast leaf; actual estimation from finite samples is a separate task. For a fixed bank B of pairs, the minimum Hamming distance between any two hierarchy reports is exactly
```
            min over C4 in K_N of |E(C4) ∩ B|.
```
Thus without errors the bank works iff the graph of omitted pairs is C4-free. Placement, not the number of omissions alone, decides the issue.

## Why every difference contains a four-cycle, and every four-cycle is realized

If two hierarchies differ, go from the top down to a first common node block whose two child partitions differ. The partitions each split that block into two equal parts. Their 2×2 intersection matrix has equal margins and, since the two unordered splits differ, all four entries are positive. Pick one named representative per entry. The same-row pairs are inside children of one hierarchy and across children of the other, and the same-column pairs have the opposite status. These four pairs form a 4-cycle of differing reports; all lower splitting choices are irrelevant to those four differences.

Conversely, put the four vertices of any specified 4-cycle into a single grandparent block of size four, complete the rest of the tree identically, and use the two alternating matchings of the cycle as the sibling pairs in the two trees. Exactly the four cycle pairs differ. This gives the matching upper bound for every read bank, not just a particular optimizer. It is a literal four-site obstruction, in the spirit of the [rooted K4 comparison from the archive](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb). For noiseless calibration, a successful bank necessarily sees a root-cross pair: otherwise all pairs between its two top child blocks would be omitted, including a 4-cycle. Its minimum raw covariance is consequently λ^(2n), which recovers λ if needed.

## Exact fixed-bank budgets

An observation code tolerates s erasures and e wrong reports exactly when its minimum distance is at least 2e+s+1. Therefore:

- **No faults:** the minimum bank has binom(N,2)−ex(N,C4) reads. The [classical four-cycle extremal asymptotic summarized by Erdős](https://renyi.hu/~p_erdos/1976-35.pdf#page=3) makes the possible omissions (1/2+o(1))N^(3/2).
- **One erasure:** the omission graph may contain no four-vertex path as a subgraph: its three edges would lie on a 4-cycle with at most one observed edge. Such a graph has only star or triangle components. At N=2^n the maximum number of omitted edges is N−1 (use triangles plus the one- or two-vertex remainder), so exactly binom(N,2)−N+1 reads suffice.
- **One wrong report or two erasures:** at most one omitted pair is allowed, because any two different edges lie on one 4-cycle in K_N. Exactly binom(N,2)−1 reads suffice.
- **One wrong report plus one erasure, or three erasures:** every pair must be read. Two wrong reports are impossible even on the full bank.

In the one-erasure characterization, a connected component containing a triangle can contain no other vertex (the first new neighbor would give a four-vertex path). A triangle-free component with no four-vertex path is a star. This verifies the extremal count without a separate graph census.

## Adaptive noiseless upper, in a different model

Fix one pivot leaf and query its pairs to the other leaves. The complete binary sizes identify the blocks off its spine: each named leaf belongs to a spine branch of size 1,2,4,…,N/2 according to its LCA depth with the pivot. Only N−2 queries are needed at this stage: the last unqueried leaf is assigned by the known block sizes. Recurse in each branch. With T(2)=0, T(N)=N−2+Σ_{j=1}^{n−1}T(2^j), hence an upper bound T(N)=N(n−1)/2. This is not a claim of adaptive optimality. If λ is unknown, the observed minimum in the first stage calibrates λ: for N≥4, the root-cross group has N/2≥2 members so at least one must be queried.

The distinction from [the Gilbreath physical fault spectrum](https://github.com/eliottcassidy2000/math/blob/050f71b7d9746859b91a6afceba99d11aecdfd18/research/gilbreath-frontier-four-error-adaptive-fourteen.md) is concrete. Both have small exact support witnesses setting a hard fault ceiling, but here the family of all minimal witnesses is exactly every labeled square. In arity d, first differing child splits still give an alternating cycle of length at most 2d in the overlap graph: nonisolated intersection rows and columns have degree at least two by equal child sizes. The binary exact converse does not automatically generalize, since the remaining labels in a d-way split can create more changed pairs. This is a natural next check for the archive's [three-port Petersen and K4 gluing](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-parity-solids-tournament-cube-petersen-routing.md), not a claim that the ternary obstruction is already classified.
