# From seven sheets onward, the lower-cube period is already universal

The [quadratic inward-repair cutoff](https://github.com/eliottcassidy2000/math/blob/fcd6a5779b424589d6792f234d79002a9fcc0719/research/ramanujan_deck_eight_sheet_exact_2520_and_uniform_quadratic_cutoff.md) says that a multiple of the lower-cube Smith period is universal once it reaches Δ(Δ−1), where Δ bounds affine minors of the current cube. The [exact eight- through ten-sheet results](https://github.com/eliottcassidy2000/math/blob/e94230b3f96337cfc2571be991b4445752234b63/research/deck-orientation-exact-universal-scales-eight-through-ten-sheets.md) already use it in small dimensions. Here is a uniform proof that **for every model with at least seven sheets, the universal stock-lattice scales are exactly all positive multiples of the lower-cube Smith period.** In particular there is no early universal-scale gap in any higher dimension. This does not claim a closed form for the periods or any geometric realization.

## A cyclic binary simplex for every positive k-bit integer

An upper triangular binary matrix T with diagonal entries one may be written I+A for the adjacency matrix of an ordered directed acyclic graph. Its inverse is I−A+A²−…, so (T^{-1})_(s,t) is a signed path count. Build a graph from a source s, an auxiliary u with edge s→u, and k layers. Each layer has two identical vertices except the last, which has one vertex t. Between consecutive layers put all edges. For a one digit at position j, add an edge from s to each vertex in layer j if j is odd, or from u to each if j is even. For a zero digit add neither. Number positions from the most significant, starting at one.

All paths from s to layer j have length parity j mod 2: the direct injection is odd; the injection through u is even; a layer transition adds one. Their unsigned counts on each vertex obey exactly “double the previous count and add the next digit.” Thus the signed count at t has absolute value N for the encoded integer N. There are 2k+1 vertices. Border T with column e_t, row e_s^T and bottom-right zero; its determinant is −(T^{-1})_(s,t) by the Schur complement. The border is binary, and unimodularity of T makes the cokernel cyclic of order N. Interpret its 2k+2 columns as the nonzero corners of a binary simplex, with the origin as the last corner. Padding with independent unit coordinates preserves the cyclic factor.

## Exponential stock period overwhelms the repair budget

Let d be the number of relative bits, and k=floor((d−3)/2). The lower cube has d−1 bits, so the binary construction fits. Its period E is a multiple of lcm(1,…,2^k−1). For n≥2, each binomial coefficient in row n−1 divides lcm(1,…,n): Legendre's formula contributes at most one per modulus p^a≤n−1. The largest row coefficient is at least 2^(n−1)/n. Therefore
```
log₂ E ≥ 2^k − k − 2.
```
Hadamard on the bordered sign matrix gives Δ²≤(d+1)^(d+1)/2^(2d). When k≥6, d≤2k+4 and log₂(2k+5)≤k−1. The Hadamard expression is increasing in d here, so
```
log₂(Δ²) ≤ (2k+5)(k−1)−4k−8 = 2k²−k−13.
```
The last expression is strictly below 2^k−k−2 at k=6 and remains below by induction (the exponential increments outgrow the quadratic increments). Hence for every d≥15 the least positive allowed E already exceeds the repair cutoff.

For the bridge:
- d=6 (seven sheets) has the [sharp separate theorem](https://github.com/eliottcassidy2000/math/blob/2c5691d43c8186d5060c968bc562b454d5b02f71/research/deck-orientation-seven-sheet-sharp-stock-multiplier-sixty.md).
- d=7 (eight sheets) has E=2520 and Δ≤32.
- d=8,…,11 have E≥12,252,240 by the cited Smith tables at d=8 and by padding lower-cube bases. Hadamard gives Δ≤1458 on this range, whose square is smaller.
- d=12,…,14 have E≥5,342,931,457,063,200 by the tables at d=9 and padding. Hadamard gives Δ<41,000 on this range, again more than enough.

Together with the forced-face necessity in all dimensions this proves the statement. The signed acyclic path gadget is the reusable part: it creates cyclic Smith factors for entire intervals of integers by storing the actual doubling and carry, rather than bounding determinants alone.
