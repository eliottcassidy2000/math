# Laminar tree inventories for all full permutation charts

[Shannon's nested Young inventory](https://github.com/eliottcassidy2000/math/blob/b5a24992cb7701c148bca1ae6a65ac26ac161b4b/research/shannon-gilbreath-full-permutation-fence-tree-young-marks.md) uses a linear order of the labels. A binary hierarchy on the labels works too: charge each transposition to the lowest node containing both endpoints. This includes balanced cuts, for which there is no single larger-label charging order.

## The commuting operators

On the permutation space of S_n let L_S be the unweighted Laplacian for transpositions supported in S. At an internal node S with children A,B, use
`H_S=L_S−L_A−L_B`.
This is the sum of `I−(i j)` over i in A, j in B, so is positive semidefinite. All L_S from one hierarchy commute: disjoint sets act on disjoint supports; for nested sets the bigger class sum is central in its symmetric group and commutes with the smaller one. Thus the H_S have a common orthonormal basis. Each simultaneous eigenmode supplies one categorical draw, with probabilities proportional to its H_S eigenvalues; omit the constant mode. Indeed the weighted matrix-tree cofactor is the product of the nonzero eigenvalue linear forms divided by n!, and normalizing at weights one gives precisely those independent draws. It is the *counts*, not individual edge indicators, that have this representation.

One can compute the eigenvalues by restricting Specht representations down the hierarchy. If partitions λ, μ, ν label S, A, B, respectively, use
`h_S=|A||B|−c(λ)+c(μ)+c(ν)`,
where c is the sum of the cell contents. At a binary split the branching multiplicity is the Littlewood–Richardson coefficient and each top-level λ has its usual regular-representation multiplicity. The comb-shaped hierarchy gives the single-cell content increment and recovers Shannon's formula. This is a different operation from the [restricted rook double cover](https://github.com/eliottcassidy2000/math/blob/ba4b1834e1ae5b2f02f5c8b1f8394b09b65c4eba/research/gilbreath-restricted-fence-rook-spectrum-and-joint-tree-law.md), which retains a sign sheet after forbidding a cell.

## Balanced 24-fence chart

Split the four prime labels into two pairs. Let x,y weight their respective within-pair swaps and z weight the four cross-pair swaps. In the chart on S4 the joint PGF is

```
z^5 · ((x+z)/2)^3 · ((y+z)/2)^3
    · ((x+y+z)/3)^2
    · ((x+3z)/4)^3 · ((y+3z)/4)^3
    · ((x+y+2z)/4)^3 · ((x+y+4z)/6).
```

For a direct table, let a,b be the signs under the two within-pair transpositions. With class-sum eigenvalue k, a mode has form `(1−a)x+(1−b)y+(4−k+a+b)z`. The five representations have k=6,2,0,−2,−6. Their sign pairs (each once unless omitted) are `++`; `++,+−,−+`; `++,−−`; `+−,−+,−−`; `−−`. Weight these lists by their dimensions 1,3,2,3,1 in the regular representation, then remove the constant mode. These sign lists follow directly from the character projector for the two commuting involutions: each multiplicity is (f+a χ(12)+b χ(34)+ab χ((12)(34)))/4. The three nontrivial nonsign rows for (dimension, transposition, double transposition) are (3,1,−1), (2,0,2), (3,−1,−1).

## A sharp cut law at every order

If the root splits a and b labels, the minimum number of cross swaps in a spanning tree is **binomial(a+b,a)−1**, and the maximum is **n!−1**. Delete cross swaps: the remaining moves generate S_a×S_b and leave exactly that many cosets. Contract each coset, take a tree on the contracted graph, and join it to an internal tree in each coset to attain the minimum. Using cross swaps alone also connects: their complete bipartite graph on the labels is connected, and edge transpositions of a connected graph generate S_n. Exchanges between spanning trees change a cross count by at most one per exchange, so all intermediate counts occur.

In particular a balanced 2+2 split forces five crossing moves, versus three for the 3+1 cut singled out by a last label. The symmetry contrast is not a contradiction: different flags produce different named merging components in the same unweighted graph. As in the [structural atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), coherence of bracketings does not identify the measured costs across bracketings. None of these fence-tree laws implies prime adjacency.
