# A count-distribution tree program for more than two missing coordinates

The [unequal-mass pair optimizer](./absolute-shtuka-fractional-layer-unequal-mass-prime-tree.md) treats layers missing two axes. There is an exact extension to **any fixed number k of missing axes**, using a single ordered Vandermonde packet. The state at a residue node is now the *law of its missing count*, not just its mean; two child laws must be joined over their possible split counts. The resulting linear program has O(N k²) variables after binarizing the residue tree. It solves the ordinary **one-prime** layer optimization and constructs a realizing joint law.

## One physical ordered packet

Take N coordinates with distinct integer marks t_i. Append the k columns with entries t_i^j for j=0,…,k−1 in this fixed order, after the identity block. In each layer exactly k axes are missing, indexed by a set A. The appended projected columns always increase rank successively: a polynomial of degree less than k vanishing at all k available marks is zero. The retained determinant has magnitude
```
∏_(i<j both in A) |t_i−t_j|.
```
One ordinary layer's valuation at p is therefore
```
Σ_(nonroot residue boxes C) ℓ_C binom(|A∩C|,2).
```
Here ℓ_C is the number of precision levels represented by its incoming tree edge after compressing unary runs. This is the same marked ordering in every layer and at every prime. Prescribe missing probabilities a_i∈[0,1] summing to k; the initial identity masses are 1−a_i and all appended-column masses are one.

## Exact split-count program

Binarize the residue tree by inserting zero-length nodes for multifurcations. For each node C keep probabilities u_C(s) for s=0,…,k. For each binary parent C with children D,E keep nonnegative z_C(i,j) for i,j≥0 with i+j≤k. Impose
```
Σ_j z_C(i,j) = u_D(i),
Σ_i z_C(i,j) = u_E(j),
Σ_(i+j=s) z_C(i,j) = u_C(s).
```
The root count is k. Leaf i has mass a_i at count 1 and 1−a_i at count 0. Maximize the linear expression
```
Σ_(nonroot C) ℓ_C Σ_s binom(s,2) u_C(s).
```
These conditions are necessary in any common layer law. They are sufficient because the factor graph is a tree. Start at root count k. At a sampled parent count s, sample (i,j) conditionally with weights z_C(i,j)/u_C(s) over i+j=s. Zero-probability states need not be sampled. Continue down the children independently conditional on the selected counts. This realizes all split and node marginals, gives the required leaf means, and has exactly k missing axes on every realization. The objective follows from the displayed Vandermonde product. Total size depends linearly on the number of residue nodes and quadratically on the quota, rather than on binom(N,k) possible layers.

This is a general one-prime program for the specified Vandermonde packet, not an assertion for arbitrary added columns where minors need not factor. It also does not patch optima across primes: two different residue trees can require incompatible joint subsets even with the same leaf means. The [prime-simplex obstruction](./absolute-shtuka-fractional-layer-prime-simplex-obstruction.md) already shows that at k=2. The [marked quotient chain moments](./absolute-shtuka-affine-repair-entire-quotient-flag-moments.md) offer a related distinction between marginal types and a joint diagram; here the tree factorization makes the gluing constructive. The [projective prefix energy](./absolute-shtuka-projective-prefix-optimal-pair-energy.md) uses the same cumulative pair-count kernel but with all names fixed rather than a sampled subset. No arithmetic height axiom is claimed.
