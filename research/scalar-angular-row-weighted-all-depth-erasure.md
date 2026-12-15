# One-digit erasure in the row-weighted balanced angular chart

This is the complement to [the transpose-weighted distance](https://github.com/eliottcassidy2000/math/blob/86f8c2e5e9d91c3247a0a42e61409b12d4c114a5/research/ramanujan_angular_balanced_first_relaxed_erasure_distance.md) and extends [the exact isolated order-p layer](https://github.com/eliottcassidy2000/math/blob/6aab287230dac60997f7d25727eef57e201fa9b7/research/scalar-angular-order-p-supported-seam.md). Use B=(Z/p^b)^2, b≥1, and nontrivial weight ω^j. The angular matrix X has row weight p^(d−1) on depth d. Its inverse is Y/p^(2b−1), with Y the reciprocal angular matrix, also row-weighted. All marks remain in their fixed projective coordinates.

A single output at depth d can first be changed at p^(b+d−1). Allow every erased depth-d mark to vary one digit earlier, by p^(b+d−2) times an integral amplitude. Then:

1. Different depths decouple entirely.
2. At depth one the minimum support is p+1−j.
3. At each depth d≥2 the minimum is two. A pair works exactly when its two marks project to the same direction mod p, and their appropriately normalized amplitudes sum to zero modulo p.
4. For that two-mark pattern one may choose constant integral amplitudes ±1 in compatible projective charts. No higher-depth output need change.

The erasure code is therefore not determined by the three-band Smith list: its transpose has the same list but, in the transpose-weighted comparison, the first relaxed distance is p+1−j at every depth.

## Proof

In Euler's [paired projective charts](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md), a row of Y at depth e and a column at depth d give the zero block when t=e+d−b≤0. Otherwise entries lie in p^(e−1)Z_p and have unit normalized entries when the determinant divided by p^(t−1) is nonzero modulo p. At t=1 every column has a unit entry after normalization. Hence the least valuation in a column at depth d is b−d, attained at e=b−d+1. Dividing Y by p^(2b−1) proves the singleton claim.

For the one-digit allowance write each output change as p^(b+d−2)u. Then the row contribution from an individual column is zero when t≤0, is p^(2b−2) times its elementary projective value when t=1, and is divisible by p^(2b−1) when t≥2. Thus row depth e sees precisely column depth d=b−e+1, and only modulo p. The residual test is F_(1,k) applied to the projective fiber sums mod p, with reciprocal weight k=p−1−j. There are no further integral tests, since every other term in the inverse numerator is already divisible by p^(2b−1).

On P¹(F_p), any k+1 columns of F_(1,k) are independent by homogeneous interpolation and all columns span dimension k+1. Therefore the first-layer kernel has distance k+2=p+1−j. In higher layers every direction has p^(d−1) children; two with the same parent direction at depth one give the same residue column, and two distinct directions are independent. Choosing opposite amplitudes on a pair in the normalized charts gives an integral lift. For b=2 and p=3, two top-layer marks (1,0) and (1,3) may change by 9 and −9; individually the threshold is 27, and on the first layer three marks are necessary.

The modular calculation and the exact lifting use only the finite scalar comparison. They do not identify a Lean projective mark or construct an absolute shtuka.
