# Arbitrarily high shape contact at the equilateral placement

**Status: PROVED in the local marked two-error spectral model.** A generic scalene curve can [recover shape rather than area](https://github.com/eliottcassidy2000/math/blob/d1c627fa024f4d7af08f34b58e34ac3d08ff778a/research/marked_matrix_scalene_curve_recovers_block_shapes_20261213.md), but its separation near the equilateral placement can vanish to arbitrarily large order. For every k≥1 there are integer paired-block masks with the same three cut ranks and the same area multiset whose precision curves differ to exact order k in a small scalene perturbation. The order reflects conditional log-aspect moments, not the number of rows or a new wire cost.

## What a small deformation sees

Keep half-perimeter one. Take the row, column and inner sides to be 2/3+δ, 2/3−δ, 2/3 respectively, with |δ|<1/3. Fix the inner width j and total area S. For each block let A=u v, p=A/S and L=log₂(u/v). Its dual coordinate is
```
X=w−log₂ p=C−(1/3)log₂ A+δL,
C=(2/3)log₂ j+log₂ S.
```
Use the [local curve and exact conjugate](https://github.com/eliottcassidy2000/math/blob/c372676a6888dd9e69b2822595041d59dbd1f442/research/marked_matrix_reliability_curve_renyi_inverse_20261213.md). At multiplier λ≥0 set s=1/(1+λ). The conjugate is
```
F(λ,δ)=(1+λ) log₂ Σ_i p_i 2^(s X_i).
```
For two boards with equal area multiset, suppose the sums of L^j within every area bucket agree for j<k, and write D_k(A) for the signed difference of k-th sums. Then the first possible differing coefficient of the conjugates is
```
[δ^k](F_+−F_-)
 = (ln 2)^(k−1)s^(k−1)/k!
   ⋅ [Σ_A (A/S)·2^(s(C−log₂ A/3))·D_k(A)] / [Σ_i p_i 2^(s X_i(0))].
```
The area-bucket differences at order k vanish identically iff this coefficient vanishes throughout the open multiplier interval, because exponentials of distinct log areas are linearly independent. Thus the first differing bucket moment defines the order of contact of the conjugates as functions of λ. For any fixed positive error exponent with a strictly interior optimizer λ₀ at δ=0, the optimized primal curves inherit the same coefficient evaluated at λ₀, whenever it is nonzero. Indeed each optimizer stays λ₀+O(δ) by strict convexity and the implicit function theorem; evaluating each objective at the other optimizer sandwiches the minimized difference between two evaluations of the same dual difference. For a strictly saturated error exponent the same argument simply uses λ₀=0. At η=0 the rate reads only the global expected X, so k>1 examples remain indistinguishable there even away from equilateral. These are local analytic statements, not a uniform estimate at a moving saturation boundary.

## Integer masks with any exact contact order

Put D=k+2 and form the signed integer multiplicities c_i of
```
P(z)=(z−1)^k(z−2)(2z−1).
```
At i=0,…,D use shape (2^i,2^(D−i)): its area is 2^D and log aspect is exactly 2i−D. Positive c_i go to one board, negative c_i to the other. The root at 1 matches the block counts; the roots at 2 and 1/2 match the row and column sums. Thus all three cut ranks agree. The multiplicity k at 1 matches every aspect moment below k and gives signed k-th moment −2^k k!, which is nonzero. Only one area bucket differs, so its coefficient cannot cancel against another bucket at any finite λ. One common area-one block makes the reference law nonuniform if an interior regime is desired. Since the symmetric geometric weights satisfy |c_i|=|c_(D−i)|, the two row and column totals are equal for odd k. For even k the coefficient lists are separately symmetric under reversal, so the totals are also equal. Thus these examples can have square outlines.

For k=3 the multiplicities in increasing i are (−2,11,−23,23,−11,2). Before the common block each mask has 36 blocks of area 32, 1,152 retained cells, row and column totals 270, and third log-aspect difference −48. All lower moments agree. Near δ=0 these two masks can therefore agree through quadratic order despite different exact shape multisets. The inverse need not be well conditioned in the placement parameter.
