# Three Witt sectors: a slope obstruction and an exact high-window intersection

Use the [depth-three no-cancellation basis](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md) in the three source sectors of [M34780:14–37](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L37). Write D for homogeneous integral degree (p² times the source weight), and w_i for the raw t-order in sector i with exponent e_i, with 2≤e_i<p. Let ℓ_i be that sector's zeroth collapsing coordinate, namely X₀,Y₀,X₀+Y₀. The coordinates ℓ_i are distinct linear factors in the original polynomial ring.

## A simultaneous upper slope, despite the cancellation

For any nonzero homogeneous P of degree D one has
```
sum_i w_i(P)/(e_i−1/2) ≤ 3D.
```
In particular for the same e in all three sectors, demanding w_i(P)>(e−1/2)D in all three is impossible. This is a necessary bound, not an attaining construction or a dimension formula for the entire intersection.

In the sector normal form, the degree-normalized values of U₁,U₂,R and the V_j are respectively e_i−1,e_i−2,e_i−1/2,0. Thus a polynomial with w_i>(e_i−1/2)D must be divisible by U₀=ℓ_i: every surviving basis term above the slope contains a U₀ factor. Now factor all three lines,
```
P=ℓ_0^a0 ℓ_1^a1 ℓ_2^a2 Q,    A=a0+a1+a2,
```
with Q indivisible by any ℓ_i. Each valuation gives its own line weight e_i and the other lines weight zero (their generic V₀ terms are nonzero). The factor-free Q has degree D−A and lies at or below the slope in each sector. Therefore
```
w_i(P)/(e_i−1/2) ≤ D−A + (e_i/(e_i−1/2))*a_i.
```
After summing, the cost of a line power in the other two sectors is larger than its gain in its own, proving the bound. If any line factor is present the displayed simultaneous inequality is strict.

## Exact dimension if one sector asks for near-maximal order

Let the three desired integer raw orders be h_i≥0. If some sector i asks for
```
e_i D−p < h_i ≤ e_i D,
```
the intersection of the three filtered spaces in degree D has exact dimension
```
max(0, D+1 − sum_i ceil(h_i/e_i)).
```
If some h_i>e_i D the space is automatically zero, even without the near-maximal condition.

Indeed assign each normal-form generator its deficit e_i times degree minus raw order. These are 0 for U₀, p for U₁, 2p² for U₂, p² for R, and e_i p^j for V_j. With deficit <p only U₀,V₀ can occur. Their coordinate ring is exactly K[X₀,Y₀], independent of sector. On homogeneous binary forms w_j is just e_j times the exponent of ℓ_j: the other independent linear coordinate has generic nonzero residue. The three conditions therefore amount to divisibility by the product of the three distinct linear powers with exponents ceil(h_j/e_j). The remaining space is the ordinary two-variable homogeneous space, giving the formula. For example p=5, e_i=2, D=4 and orders (5,2,0) force precisely the one-dimensional span of X₀³Y₀. Raising the second order to 3 makes the space zero.

The threshold uses the actual source order, with source vanishing g corresponding to h_i=p²g (rounded upward for real g). This is a restricted simultaneous sector result at fixed depth and chosen exponents. It does not include the remaining slot and coefficient constraints of w516496 and does not reconstruct the absolute shtuka.
