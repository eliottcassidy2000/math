# Exact binary four-plane registers at primitive lengths

Use [Ramanujan's projective-column criterion](https://github.com/eliottcassidy2000/math/blob/8d3f26d9a024898e19f59f66f857496bff7c96fc/research/ramanujan_grassmann_circuit_optimal_linear_register_arc_gate_20261214.md) for the marked circuit on the four-plane and complementary charts. For m=2^r−1 with r≥3, the least exact fixed-count register degree is **2r**. The Hamming count is one degree short. Excluding that apparently possible degree forces a vector-valued bent function with too many outputs. This is a coding-theoretic transfer to the exact finite rank identity, not a claim about the fewest reads for mere separation.

## Construction: cubic field graph

In F_(2^r)×F_(2^r) use columns (x,x³) for all nonzero x. Include (0,0) temporarily. If x≠y, the unordered pair is determined by its sum s=x+y≠0 and x³+y³, because s³+x³+y³=xy·s. Thus all unordered pair sums of distinct points are unique. With the zero point included, this implies that every set of at most four nonzero columns is independent: a vanishing triple collides with a pair involving zero, and a vanishing quadruple collides between its two disjoint pairs. This is the familiar binary double-error-correcting BCH column construction.

## One degree less would force a tiling

Suppose the same column condition were possible at degree ≤2r−1. Embed in G=F₂^(2r−1), add the zero point, and write A for the resulting set of size N=2^r. Its unordered pair sums are all distinct, and |G|=N²/2. For each x outside A, triples of distinct elements of A with sum x are pairwise disjoint: one shared point would give a pair-sum collision. No triple sums to a point of A, as either four distinct points give a collision or cancellation leaves two equal points. Consequently the average number of triples per outside point is
```
binom(N,3) / (N²/2−N) = (N−1)/3,
```
with individual cap floor(N/3). If r is odd this exceeds the cap, ruling out degree 2r−1.

For even r, N≡1 mod 3 and every outside point has exactly (N−1)/3 triples, leaving one unused element a of A. Let U be the nonzero elements that are not pair sums from A. For x outside A, the unused element is exactly the one for which x+a∈U. Indeed a pair representing x+a cannot use a itself (it would put x in A). For x inside A all nonzero differences to A already are pair sums. Thus B={0}∪U, of size N/2, tiles G with A by unique addition.

## A tiling makes the bent obstruction unavoidable

Use unnormalized Walsh transforms, writing Â and B̂ for the transforms of their indicators. For each nontrivial character, uniqueness of the unordered pair sums gives Â²=N−2B̂. Tiling gives Â B̂=0. Hence if B̂≠0 then B̂=N/2, and otherwise Â=±sqrt(N). The nonzero Walsh coefficients of B are exactly those characters identically one on it. Equivalently B is the subgroup cut out by those characters (the transform of the uniform measure is their indicator, so inversion gives the uniform measure on the annihilator).

Choose a complement G=X⊕B. Unique tiling makes A the graph of f:X→B. For each nonzero output character χ, the graph transform on the character trivial on X and equal to χ on B is ±sqrt(N), since this character has B̂=0. Fourier inversion just on B therefore gives, for each b∈B,
```
|f^(−1)(b)| = (N + sqrt(N) · odd_integer)/(N/2).
```
There are N/2−1 signed terms in the odd integer. With r even, the numerator has exact 2-adic valuation r/2, strictly less than r−1 for r≥4. This contradicts integrality. The proof uses only one slice of the usual vectorial bent-function obstruction.

Every allowed register must satisfy the column condition, and the cubic construction has dimension 2r by the lower bound. Since 2r>4 the separate full-support condition at dimension k does not apply. Thus equality gives one exact register for both complementary charts.

## Adjacent lanes

For three-plane binary registers the column condition simply forbids a sum x+y=z. Translating a sum-free set by one of its elements gives a disjoint set, bounding its size by 2^(e−1). A coset of a hyperplane attains the bound, so the minimum degree is max(4,1+ceil(log₂ m)) for m≥4. At m=4 degree three has row space the length-four even code, containing the full-support word, and hence fails the extra gate.

At e=k the row code is MDS. The classification in [Alderson, Theorems 3–6](https://arxiv.org/abs/1910.05634) shows that for k≥3 a missing full-weight word can occur only in the binary even-weight code at odd length m=k+1. In particular the field-even hyperoval is not a shortcut: its external lines give full-support words. For e>k the same column criterion is the parity-check description of a linear code of distance ≥k+1. The marked Grassmann rank problem thus imports both packing obstructions and explicit parity-check constructions without any identification of the underlying actions.

The [replay](replay_hardy_grassmann_binary_four_plane_primitive_bch_register_20261214.js) checks all unordered pair sums of the cubic column graph for 3≤r≤10, including 120 at r=4 and 523,776 at r=10. The lower bound is uniform and does not require enumeration.
