# Exact sparse Hall leakage with unequal weights or higher-valence exits

The [signed boundary rule](https://github.com/eliottcassidy2000/math/blob/6a74f48998a912e55d52afa048ec1991189adbec/research/erdos600_hall_sparse_exit_signed_boundary_frustration_20261214.md) assumes a shared exit receives equal weights from its two parents. The [weighted Cheeger rule](https://github.com/eliottcassidy2000/math/blob/1b0769499bd9ed54ba3da4d26083eb9a49a2e6ee/research/erdos600_hall_even_sublattice_leakage_weighted_cheeger_20261214.md) permits bias that can be removed by one geometric weight. Here neither restriction is needed. Exit weights can be inconsistent around an even cycle; a single signed indicator generally cannot price that case.

Let S be a finite set of allowed input addresses, no jump between them. Let E be the real exit-by-parent matrix; row e lists the weights reaching the same exit address. Allow any number of parents per exit. The remaining output on S is a times the input, a>0. Put
```
h = min_(x≠0) ||E x||_1/||x||_1.
```
The full-output inverse is exactly 1/(a+h). The following finite certificate characterizes h.

## General exits: restrict to a one-dimensional nullspace of active rows

There is an optimizer with some nonempty support I⊆S so that the exit rows vanishing on x, restricted to I, have rank exactly |I|−1. Consequently enumerate every I and every independent family of |I|−1 restricted rows. Take the signed maximal minors of that rectangular matrix as a kernel vector, extend by zero, and evaluate its actual leakage. The least of the nonzero candidates is h. Support-one cases require no exit row. This does not prescribe a polynomial-time enumeration.

To prove the certificate, split the unit ℓ¹ sphere into input-sign chambers, and subdivide by the signs of E x. Each cell is a compact polytope, and ||E x||_1 is linear on it; some global minimizer is a vertex. Restrict to the minimizer's nonzero support I. All nonzero input signs and nonzero exit signs are strict there. If the exit rows vanishing there had rank <|I|−1, there would be a nonzero perturbation on I preserving all their equations and also preserving the linear normalization for the fixed input signs. Both sufficiently small perturbations would remain in the same cell, contradicting that the minimizer is a vertex. Conversely the rank cannot exceed |I|−1 because x itself is nonzero in their kernel. This gives an integral cofactor witness for rational weights after clearing denominators.

## Two-parent exits: the exact certificate is a marked tree

Suppose each exit has at most two parents and its weights at any present parents are positive. Then the optimizer above can be chosen by selecting a connected nonempty set I and a spanning tree of its shared-exit multigraph. Root it, give the root mass one, and along a tree edge e from u to v impose
```
x_v = −(E_eu/E_ev) x_u .
```
Different roots change only a global scale. All exits not chosen for the tree, including exits with only one occupied parent, are charged by evaluating their actual absolute output. Minimize that normalized charge over these finitely many trees.

Indeed a vanishing row with any live parent must have two live parents and forces the displayed signed ratio. On any connected component of the active zero-row graph, all masses and signs are determined by those of one root, as witnessed by any spanning tree. The component has one nonzero solution dimension because the actual optimizer satisfies every cycle. Thus the kernel dimension is exactly the number of components, and the rank certificate forces a connected active graph. A spanning tree suffices.

For any non-tree comparison internal to I, its potential zero condition is exactly that the product of signed ratios on the resulting fundamental cycle be one. An odd cycle fails by sign alone. An even cycle can fail just by magnitude if its transport ratios do not multiply to one. Hence the tree keeps one marked lift, and the non-tree rows read the genuine excess rather than assuming that local cheapest transport glues. If ratios do admit one common positive gauge, pulling it out reduces the formula back to weighted signed boundary, now with vertex masses given by the gauge.

The result concerns finite sparse-window output, with an exact certificate even when shared exits have more than two parents. It is not an absolute shtuka construction or an Erdős #600 extremal theorem.
