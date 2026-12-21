# One tree count decodes the matching return around a degree-57 pentagon

[Euler's residual spectrum theorem](https://github.com/eliottcassidy2000/math/blob/3de12c7dfa96d061df0c4daa2c705155398fed06/research/euler-moore-pentagon-nonflat-spectrum-return-recovery.md) recovers the return-cycle multiset at any marked pentagon of a hypothetical degree-57 Moore graph. **A single integer suffices:** the spanning-tree count of the 2,970-vertex residual graph. In fact it orders the possible cycle partitions lexicographically, reversing the comparison at each even cycle length. This is conditional on the graph existing and uses no flatness assumption.

## Exact product

Let (c_j) be the number of cycles of length j in the return on 55 sheets, so (sum j c_j=55). Put (lambda=(53+sqrt{53^2-4})/2) and (arepsilon=lambda^{-5}). From the residual spectrum, the 52-regular Laplacian contributes 45 with multiplicity 1,454 and 60 with multiplicity 1,245, with the other nonzero factors given by (53+alpha) for the lifted 5-cycle adjacency on the block-sum-zero subspace. The omitted block-constant chart is one ordinary pentagon. A cycle of lift length (5j) contributes
```
F_j = product_{z^(5j)=1} (53+z+z^(-1))
    = lambda^(5j) (1−(−epsilon)^j)^2 .
```
The equality follows by factoring the summand as (lambda^{-1}(lambda+z)(lambda+z^{-1})) and multiplying. Consequently the residual tree count is
```
tau(c) = 45^1454 60^1245 / 2970 · product_j F_j^c_j / F_1 .
```
The apparent algebraic factors are integers: each (F_j=lambda^{5j}+lambda^{-5j}-2(-1)^j), with the first two terms satisfying the second-order integral recurrence from (lambda+lambda^{-1}=53).

## Why the integer cannot collide

For two partitions c,d, let j₀ be the smallest index with (c_{j₀}
e d_{j₀}). The exponent sum cancels. Divide the logarithm of the tree-count ratio by two:
```
sum_j (c_j−d_j) log(1−(−epsilon)^j).
```
The first term has sign ((-1)^{j₀+1}(c_{j₀}-d_{j₀})) and magnitude at least (arepsilon^{j₀}/(1+arepsilon)). All later terms together have magnitude at most (110arepsilon^{j₀+1}/(1-arepsilon)), since the two total cycle counts are at most 55 each. As (lambda>52), this tail is strictly smaller. Thus one integer retains every cycle multiplicity, but not the names of the sheets.

Over *all formal partitions* of 55, the product is uniquely largest for (1^{55}) (the flat chart) and uniquely smallest for (2^{26}3). Indeed the first index favors more fixed sheets and the second favors fewer 2-cycles for a larger count. For the minimum, use no fixed sheets and maximize the count of 2-cycles without leaving a singleton. These comparisons make no assertion that the extremizers occur in a real Moore graph.

## Typed archive parallels

Hoffman–Singleton does not share this argument: at degree seven, some (alpha=2) sheet modes are killed by the boundary Gram, as shown in the [five-column transport replay](https://github.com/eliottcassidy2000/math/blob/e7d6b6c765aba38294c7b81f9e940d199cfe8baf/research/euler-moore-pentagon-shell-five-column-transport.md). The [Hamming-hole obstruction](https://github.com/eliottcassidy2000/math/blob/65421a0c3077cd0b12862591279089f4f10f7a7f/research/weil-even-pool-hamming-deficit-two-hole-obstruction.md) separates scalar information that loses a mark from a collection that recovers it; here the scalar works because the residual factors have a strict small-parameter hierarchy. The [Bimonster incidence critical group](https://github.com/eliottcassidy2000/math/blob/7b5370be5d524171fa88cdcfa1bd220762e4b29a/research/weil-paper-digest-sierpinski-seams-moore-and-observers.md) also has a graph Laplacian product, but that determinant does not identify the covering monodromy. The present decoder recovers a single pentagon return partition, not an automorphism tower or graph isomorphism type.
