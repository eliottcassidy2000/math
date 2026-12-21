# The first ternary retirement has a larger optimal rebate than its binary-cube witness

The [exact first-retirement result](https://github.com/eliottcassidy2000/math/blob/98fe39706aa44fe585cdf4221a7334fabf125f61/research/heraclitus-erdos600-ternary-product-minimum-retirement.md) identifies the smallest nontrivial retirement in H(d,3) followed by complete-fiber doubling: k=2^d, with the retired vertices a product of two allowed values per coordinate. That note gives an explicit gain dk−3d+2 by doubling a near-binary cube. The **maximum** gain at that same minimal retirement scale instead has leading coefficient
```
(1/2+log₃ 2) d·2^d + O(2^d).
```
Here the graph order remains 3^d and every surviving edge has one or two pages. The claim is about this sparse host and this family of repairs, not the extremal density gap in #600.

## An entropy bound on the simultaneous clone rebate

Any k selected vertices C in H(d,3) induce at most k log₃ k edges. To see this directly, take X uniform in C and use entropy base 3. If its coordinate-i line has r selected points, its internal coordinate-i degree is r−1, and H(Xᵢ|X without i) is the average log₃ r because the conditional distribution on each line is uniform. For r=1,2,3, we have (r−1)/2≤log₃ r. Summing over i gives
```
e(C)/k ≤ Σ_i H(Xᵢ | X without i)
       ≤ Σ_i H(Xᵢ | X₁,…,Xᵢ₋₁) = log₃ k.
```
All minimal retirement sets are equivalent to R={0,1}^d, and losing R costs 3dk/2 edges. A clone set contributes at most 2dk in old degrees plus e(C). Thus the net gain is at most dk/2+k log₃ k.

## A near-optimal ternary packing entirely in the untouched degree layer

For d≥6, 3^(d−2)≥2^d. Restrict the clone set to words starting with the two symbols 2,2. No such word has any retired neighbor (a Hamming step cannot change both of those symbols), so all clone targets retain degree 2d. Take the first k words lexicographically on the remaining d−2 coordinates. Write k=Σ_{j=0}^a b_j 3^j, b_j in {0,1,2} and a=floor(log₃ k). These words decompose into b_j disjoint complete j-dimensional ternary blocks by the base-three prefix decomposition. A j-block has j 3^j edges. Ignoring edges between blocks therefore gives
```
e(C) ≥ Σ_j b_j j 3^j
     ≥ a k − 2·3^a Σ_{h≥0} h/3^h
     = a k − (3/2)3^a
     ≥ k log₃ k − (5/2)k.
```
The cap-two condition is still exact, because the retired product meets each line in zero or two points and any entirely surviving line has at most two copies of its third fiber. The lower and upper gains differ by at most (5/2)k, proving the leading coefficient. The useful new point is that avoiding the low-degree shore does not require falling back to a binary clone cube: a full ternary subcube is available in the untouched degree layer.
