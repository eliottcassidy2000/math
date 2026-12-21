# A Fourier denominator obstruction to small-support slab signs

The [all-face sieve](https://github.com/eliottcassidy2000/math/blob/43cbf685822b7bbbbcb06f4b63ecc4d9aa11d26c/research/hardy-slab-pure-higher-sign-gauges-all-face-sieve.md) leaves half-weights 7 and 15 for pure quintic Boolean signs. The parity methods cannot distinguish genuine signs from [odd integer harmonics at both Mersenne rungs](https://github.com/eliottcassidy2000/abstract-structures/blob/7e5268c6df4f445f4c5f045616b13fdbc543a905/concepts/curvature-and-duality/mersenne-slab-odd-integer-harmonics-parity-barrier.md). A different necessary condition applies to the Boolean square law: **a pure quintic Boolean sign at half-weight 15 must use at least 21 essential names of the 30**. This does not settle existence. The proof extends the linear-coefficient obstruction from [Littlewood's cubic five-interchangeable-names argument](https://github.com/eliottcassidy2000/math/blob/8f8203689fd3d85f5c7d5a2242fb2d0b6ada1728/research/littlewood-cubic-gauge-no-five-interchangeable-names.md) to arbitrary odd degree.

## Why enough unused names give a genuine Boolean cube

If the sign depends only on s active coordinates, average a degree-d representative polynomial over permutations of the unused ones. Replace a monomial of k unused variables by (m−j)_k/(2m−s)_k, where j is the active weight. This gives a polynomial P on the active cube of degree at most d, agreeing with the sign on all feasible layers j between max(0,s−m) and min(s,m). The procedure uses real polynomials and does not need an integral representation.

A multilinear polynomial of degree ≤k that vanishes on at least k+1 consecutive central weight layers (symmetric about the middle) is zero, and the same is true if the layers cover the full cube. To prove it, take its antisymmetric difference on a coordinate pair split as 10 versus 01. The difference has degree ≤k−1 and vanishes on the central band shifted down by one, on a cube with two fewer coordinates. If the original band was not the whole cube, this shift loses no layer. Induction makes every difference vanish, leaving a symmetric multilinear polynomial, whose layer values form an ordinary polynomial in the weight of degree at most k. That polynomial has at least k+1 roots. The constant base case is immediate.

If at least 2d names are unused, the feasible band is the whole cube or has at least 2d+1 layers. Apply the lemma to P²−1 after multilinear reduction: P is Boolean on the full active cube. Apply it also to the complement parity defect and the eigenfunction defect below. Since d is odd, P is then complement-odd on the whole cube.

## An eigenvalue identity for coefficient sums

Use sign coordinates xᵢ∈{−1,1}. The transposition Laplacian on the balanced slice acts on a degree-k monomial x_T by
```
L x_T = k(2m+1−k) x_T + 2 Σ_(unordered pairs u,v in T) x_(T minus {u,v}).
```
Indeed only swaps between T and its outside contribute, and Σ_(j not in T) x_j=−Σ_(j in T) x_j on the slice. This formula defines a degree-preserving operator on polynomials in the active names alone. Its difference from λ_d P vanishes on the feasible band; the band lemma makes it vanish as a cube function. Let C_k be the sum of Fourier coefficients at level k of P. Then
```
(λ_d−λ_k) C_k = (k+2)(k+1) C_(k+2),   λ_k=k(2m+1−k).
```
The odd levels sum to the sign P(1,…,1)=±1, so this recursion fixes the signed value of C₁ up to that common sign.

For d=5 the ratios C₃/C₅ and C₁/C₅ are 10/(2m−7) and 15/[(2m−7)(2m−5)]. At m=7 and 15 this gives C₁=±5/56 and ±1/56 respectively. But a degree-d Boolean cube function has all its sign-basis coefficients in 2^(1−d) Z: in the 0/1 basis all nonconstant coefficients are even by inclusion-exclusion, and substitution x=(1+y)/2 introduces at most d powers of two. In the two quintic cases C₁ has an odd denominator factor of 7 and cannot satisfy that requirement. Thus at m=15 at most nine names can be unused, giving the stated 21-name floor. The m=7 numerical contradiction also holds for a full-cube extension, though the ten-unused threshold would already leave fewer than five active names.

This can be applied to a marked support or to an explicitly constructed representation independent of a set of names. It does not rule out large-support signs or show that any remaining half-weight admits a gauge.
