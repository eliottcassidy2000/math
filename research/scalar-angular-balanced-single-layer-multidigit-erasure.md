# Several relaxed digits: an exact erasure transition in one angular layer

Use the balanced, rank-two, **row-weighted** angular chart for B=(Z/p^b)^2 with nontrivial weight ω^j. Fix one output layer d, 1≤d≤b. An isolated coordinate there needs exponent b+d−1. Relax by k digits, 1≤k≤d: allow a change z=p^(b+d−1−k)u confined to this layer, with u integral and not all coefficients zero mod p. Then the exact minimum number of nonzero coordinates of u is

    2            if k<d,
    p+1−j        if k=d.

This extends the [one-digit distance](https://github.com/eliottcassidy2000/math/blob/a068ac94145aef2a67f09b57b827b5b14ead93a6/research/scalar-angular-row-weighted-all-depth-erasure.md). The transition occurs when the allowance exposes the last projective digit of the supported layer.

## Exact criterion with the higher digits retained

Use projective directions P_t=P¹(Z/p^t) and compatible normalizations, and write π_(d,t)*u for the vector of sums over the fibers of P_d→P_t. The [balanced reciprocal blocks](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md) give the following necessary and sufficient tests:

    F_t^(recip) · π_(d,t)*u = 0 mod p^(k−t+1),  1≤t≤k.

Indeed, in the reciprocal row layer e, set t=e+d−b. For t≤0 the block vanishes. For t>0 it is the pullback of the marked F_t on both indices times p^(e−1). After scaling the permitted change, its valuation prefactor is p^(2b+t−2−k). The reciprocal inverse divides by p^(2b−1), so t>k imposes nothing and t≤k gives exactly the stated condition. Pullback from P_t to P_e is injective on these congruences. No other layers vary.

For k<d, two distinct marks over the same depth-k direction with amplitudes +1 and −1 cancel every fiber sum exactly. A single nonzero leading amplitude cannot pass the t=1 test, since its elementary column is nonzero. This proves exact distance two. In fact any pair attaining it must have the same depth-k image: if the first split happens at t≤k, either the elementary columns are independent (t=1) or the two distinct children in a common fiber have linearly independent columns of the affine local block (t≥2).

For k=d≥2, the top test is one mod-p condition in each final parent fiber. In its normalized chart F_d is the reciprocal circulant with entry (v−u)^(p−1−j). These columns factor as endpoint evaluations on polynomials of degree at most p−1−j; any p−j columns are independent by interpolation, and any p+1−j are dependent. Thus at least p+1−j leading coordinates are needed in a common parent fiber. The dependence annihilates constant polynomials, so its coefficients sum to zero mod p. Lift those coefficients to integers and adjust one lift by a multiple of p to make their sum exactly zero. All earlier fiber sums now vanish integrally and the top condition still holds. For d=1 the same minimum is the elementary projective distance: any p−j degree-(p−1−j) projective evaluations are independent while the next one is dependent. No simultaneous multi-layer statement is inferred.

Example: with p=3,j=1,b=d=2, two marks over the same direction hide a change at p², but at p¹ three are necessary; use all three children with integers 1,1,−2. The last comparison is a shared-normalization condition, not an inference from an unmarked Smith count or a projective arithmetic lift.
