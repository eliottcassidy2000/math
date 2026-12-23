# Exact cover degrees for named and unordered window fragments

Cycle 48/223. [Source 204](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy) describes a Möbius obstruction in overlapping local windows. We isolate an exact finite graph-cover model, not a local-testing or security theorem.

## Theorem
Let a connected graph of windows have k locally named fragments at each vertex and permutations matching them on every edge, inverse on reversed edges. Choose a base vertex and a spanning tree; gauge its edge transports to identity. Assume the remaining fundamental-loop permutations are transpositions or identity. Make a graph on the k labels with one edge per such transposition; let its connected component sizes be s_1≤...≤s_d (including singleton labels).

For a connected finite cover of the window graph, we can ask to recover j distinct individually named, globally transported fragments, or merely a globally transported unordered j-element set. The exact minimum cover degree, optimizing which j labels to recover, is:

- Named: fill the smallest components first, choosing a_i=min(s_i, j−Σ_(h<i) a_h) (truncated below at zero). Degree = ∏_i (s_i)_(a_i).
- Unordered: choose some whole components plus at most one partial component. Degree = min binom(s_i,j−Σ_(h∈I) s_h), over I⊂{1,...,d}\{i}, 0≤j−Σ_(h∈I)s_h≤s_i.

In particular an unordered j-set can exist on the original graph iff j is a subset sum of the component sizes, whereas j individually named fragments require j singleton components to exist on the original. For j=k the named minimum is ∏s_i!, unordered minimum is one, and the first is also the minimum regular cover trivializing all holonomy. These statements do not assert the same formulas for general non-transposition loop systems.

## Proof
Along the spanning tree choose coherent identifications. The resulting monodromy homomorphism ρ from the graph's fundamental group sends the non-tree loops to their gauged permutations. Transpositions of any connected graph on s labels generate S_s (conjugate edge transpositions along paths); edges in separate components commute, so H=imρ=∏ S_(s_i).

A connected cover corresponds to a finite-index subgroup L of the fundamental group. A specified ordered list or subset is globally transported exactly when ρ(L) fixes it pointwise or setwise respectively. Therefore the smallest index for those specified labels is the index of their stabilizer in H: take the inverse image under ρ to attain it. For allocations a_i among the components, the ordered orbit size is ∏(s_i)_(a_i); the set orbit size is ∏binom(s_i,a_i). This holds also for an arbitrary holonomy group with the actual orbit sizes, but the product formulas use transpositions crucially.

For ordered lists, the function log((s)_a) is concave on integer a since successive increments log(s−a) decrease. Consequently among two partial components the minimum at fixed total is at an endpoint. For any pair sizes x≤y, suppose total selected is t. When t≤x, selection of all t from x has no larger cost than all from y. If x<t≤y, compare filling x then t−x from y against selecting all t from y: the ratio is x!/ (y−t+x)_x≤1. When y<t≤x+y, both extreme allocations have identical cost x! y!/(x+y−t)!. Thus one may pack earlier smaller components to capacity without increasing the product. Induction gives the greedy minimum.

For unordered sets, log binom(s,a) is likewise concave (adjacent ratio (s−a)/(a+1) decreases). Moving mass between any two partially chosen components to an endpoint therefore never increases the product. Repeating leaves at most one partial component; each full or empty component costs one, giving the exact subset-sum formula. This construction also proves attainment. The normal cover trivializing all labels corresponds to kerρ and hence index |H|.

## Examples and exact checks
For the familiar multiset of size-4 tournament attachment counts (1,1,1,5), used here as **component sizes** rather than claiming equality of the objects, j=4 requires named degree 5 and unordered degree 5. At j=5 the named minimum is 20, unordered minimum is 1 (choose the entire 5-component). At j=8 the named minimum is 120, unordered one. A single Möbius 2-component requires degree 2 for a chosen fragment but unordered degree one for the pair.
9,172 exact comparisons: all integer partitions of 1≤k≤15 and every j=0,...,k, enumerate all allocations and compare their minimum falling-factorial and binomial products with the two formulas.

## Three historic roots
- [Classification-free critical injectivity monodromy](https://github.com/eliottcassidy2000/math/commit/b82507b10ea79994446275a9051962aa89de3c96): actual named permutation generators, rather than the abstract cycle count, specify the image.
- [Session22 converse endpoint transport correction](https://github.com/eliottcassidy2000/math/commit/336b76f137a6bc4843a9b1cb702132ad41574d58): endpoints can swap even on a fixed unordered pair; our two stabilizers differ for exactly that reason.
- [August minimal Mobius internal-split carriers](https://github.com/eliottcassidy2000/math/commit/069aace1d587cec3014ed72d6c17f77b9d9ce8ef): a four-color internal split is not itself an untwisted common chart; this graph version exhibits an exact sharply calculable lifting tariff.
Peer Littlewood's nonsplit cyclic Tate extension distinguishes named order from decomposed order-two phases; here subgroup stabilizers give a distinct, concrete distinction between named branches and an unordered total. No local-code testability or absolute-shtuka theorem is claimed.
