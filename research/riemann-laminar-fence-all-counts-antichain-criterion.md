# Antichains give the exact support of laminar permutation-repair counts

Let a rooted binary hierarchy have n distinct leaf labels. In the full permutation chart S_n, color a transposition by the least common ancestor of the two exchanged labels. Write k_v for its color count in a spanning tree, and s_v for the size of the leaf block below v. The possible joint count vectors are precisely the nonnegative integer vectors of total n!−1 satisfying, for every antichain A of internal nodes,
```
Σ_{v on or below a node of A} k_v  ≤  n! − n! / ∏_{a∈A} (s_a!).
```

To prove this, use the [commuting laminar color Laplacians](https://github.com/eliottcassidy2000/math/blob/b2f88752ce758082cbd370c69f05760d3f732f41/research/gilbreath-laminar-permutation-repair-tree-law.md). As in the [one-forbidden-cell three-color proof](https://github.com/eliottcassidy2000/math/blob/0f239acc68893e9aad05377ab2ffe8ea0abba56e/research/riemann-forbidden-cell-fence-exact-joint-support.md), Hall's theorem matches the categorical factors to requested color slots exactly when the demand on every set S of colors is at most the rank of the sum of its Laplacians.

For a selected node a, its transpositions form a complete bipartite graph across its children, hence already generate every permutation within its leaf block. If A consists of the maximal selected nodes of S, all other selected transpositions lie inside their blocks. Thus the generated subgroup is exactly the product of the symmetric groups on the mutually disjoint blocks in A, and the components are its cosets. Adding every descendant color of A does not change the subgroup or the rank; it only makes the count constraint stronger. This gives exactly the displayed antichain tests and proves sufficiency.

For the balanced four-label chart, the two two-label internal counts i,j individually may be as large as 12, but jointly must obey i+j≤18. The full support is 0≤i,j≤12, i+j≤18, with the root count 23−i−j. In particular (i,j)=(12,12) is ruled out jointly despite both individual limits permitting 12. This strengthens the single-cut extremum and the [named four-mark law](https://github.com/eliottcassidy2000/math/blob/b84708e70fcd62c1b39a1c57863fd5414f277792/research/lagrange-gilbreath-four-mark-full-joint-tree-law.md) by describing the possible laminar counts at every size. It is a graph repair result, not a statement about prime runs.
