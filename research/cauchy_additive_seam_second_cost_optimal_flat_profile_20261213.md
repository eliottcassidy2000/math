# Exact optimal-subflat profile of a second-cost seam

Let q=2^r with r≥15. An optimal mask gives the eight cosets of a codimension-three subspace W. At the second attained cost, use [Heraclitus's one-row classification and uniqueness](https://github.com/eliottcassidy2000/math/blob/f7dc376776b220795485682da840dddc973c0868/research/heraclitus_additive_seam_second_cost_mask_classification_20261213.md): the mask is produced by a unique edit at x with difference covector λ nonzero on W.

**New profile.** Fix 6≤k≤r and write G(n,d) for the binary Gaussian binomial coefficient. Put

    A_k = G(r−3,k−3) · 2^(3(r−k)),
    B_k = G(r−4,k−3) · 2^(3(r−1−k))    if k<r,
    B_r = 0.

The number of affine k-flats whose restricted mask is optimal at rank k is

    (2^(r−k)−1) A_k + B_k.

The corresponding count in the unedited optimum is 2^(r−k) A_k. Thus the single edit destroys exactly A_k−B_k optimal k-flats and creates none. For k=r−1 it leaves exactly **q−7 optimal affine halves**, compared with 2(q−8) before the edit. The statement is independent of which second-cost mask is chosen.

## Exact criterion

A direction V of dimension k yields optimal baseline cosets exactly when V maps onto the full three-bit quotient F₂^r/W. Indeed every fiber of the restriction has 2^dim(V∩W) points, and by the [all-ranks seam theorem](https://github.com/eliottcassidy2000/math/blob/6966bb0372208cef3291c9da204542fc7a703689/research/hardy_additive_seam_all_ranks_after_gap_seed_20261213.md) its cost is minimal precisely when dim(V∩W)=k−3. If the quotient image has dimension below three, then the baseline cost exceeds the optimum by at least 2^(2k−4), which is larger than 2^(k−1) for k≥6. No single covector edit can make such a restriction optimal: it flips either zero or exactly 2^(k−1) incident pairs in any affine k-flat.

For V mapping onto the quotient, all cosets avoiding x remain optimal. The unique coset through x remains optimal exactly when λ|_V=0. Otherwise exactly 2^(k−1) pairs flip and at most 2^(k−3) of them were bad, a strictly positive increase. This proves the criterion in both directions.

To count surjective V, choose V∩W of dimension k−3, then choose a linear section to the three-dimensional quotient in the ambient space modulo this intersection. The possible sections are an affine space of cardinality 2^(3(r−k)), yielding A_k. To count those V lying in ker λ, perform the same construction in ker λ, whose intersection with W has dimension r−4 and whose map onto F₂^r/W is still onto because λ is nonzero on W. This gives B_k. Each V has 2^(r−k) affine cosets and exactly one contains x, proving the formula.

The edit is also visible without choosing a reference half: the degree of x becomes q/2−1 while all other degrees differ by at most one from q/8−1. Removing x makes the quotient kernel recoverable as the set of all observed bad-pair directions plus zero. The flat profile sees that kernel and the restriction gate λ|_V=0, whereas the total cost alone forgets both. It does not classify higher error levels.

## One bit per named subflat suffices for recovery

[Riemann's named-half decoder](https://github.com/eliottcassidy2000/math/blob/e286433f0b07f62f9740b24f6a428e04b3d2f46b/research/additive-seam-all-rank-second-mask-single-row-rigidity.md) uses the costs on affine halves. In fact, for any fixed 6≤k<r, just the optimal/nonoptimal flag on each named affine k-flat determines the whole second-cost mask.

For each pair of opposite halves, count the flagged k-flats in each half. If their normal annihilates W, neither half contains any surjective direction, so both counts are zero. Otherwise the half avoiding x contains all surjective k-flat directions in that half. If its normal equals λ, the opposite half has the same positive count. For every remaining normal the half through x loses a positive number of flags. To see strictness, pick a vector in the half direction on which λ is nonzero and extend it to a k-direction mapping onto the quotient: at most three additional independent vectors are needed to span the quotient image, and k≥6. Its coset through x is one of the lost flags.

The zero pairs recover W's annihilator, and the unique equal positive pair recovers λ. The lower-count halves in the unequal pairs contain x. Their q−9 normals span the full dual (a proper subspace contains at most q/2 normals), so these sides recover x uniquely. The full mask follows by the single-row classifier. The aggregate profile above needs no labels, but this inverse specifically uses the named affine flats, not just the histogram of flags.

## Third cost: the same flags lose exactly seven possibilities

[Hadamard's third-cost theorem](https://github.com/eliottcassidy2000/math/blob/1af52303d49a6197677ae9818b19c2d9c040ef3e/research/additive_seam_third_cost_one_row_annihilator_20261213.md) gives a one-row change with a nonzero λ vanishing on W for r≥16. Every surjective direction has λ nonzero on it, since λ is a nonzero form on the quotient. Thus no optimal flag through the edited row survives. The count is (2^(r−k)−1)A_k, including q−8 optimal halves.

For 6≤k<r, named flags recover W and x exactly: the zero pairs identify the annihilator of W, and now all positive opposite pairs are unequal, with the zero side containing x. But the seven possible forms give identical flags and different masks. Exactly three extra binary edge reads are necessary in the worst case, since two permit at most four answers. They suffice: after recovering x and W, query its three incident edges in directions representing a quotient basis. These edges were clean in the baseline, so the answers specify λ. This contrasts with [Shannon's numerical half-cost decoder](https://github.com/eliottcassidy2000/math/commit/aac844f06014902553658d12c194a60e9284208b): the information loss here is caused by replacing each count with a single optimality flag.

## Three archive draws and what transfers

- [Full versus fixed-Hamilton tilings](https://github.com/eliottcassidy2000/math/commit/15a6ad91ccbc8fce29e18794bc7e8598a545d1df) distinguishes a free marked edit from changing the reference Hamilton spine. Here the unique recovered reference is the optimal mask, not a Hamilton spine.
- [Squarefree symmetry boundary](https://github.com/eliottcassidy2000/math/commit/130bfba5d836e5a7a4d9b2c1b964eb991f81cd9c) distinguishes a changed child from a different orbit decomposition. Removing the two putative edited centers in the seam makes the common fiber direction recoverable; symmetry by itself would not give that inverse.
- [Native square-sum path threshold](https://github.com/eliottcassidy2000/math/commit/bc388b843b6c795bf4604f3a0d14e1b658cc3119) uses a forced star as an obstruction. Here the star is instead the complete edit signature, and its prescribed half-set of linear directions, not just its degree, is required. Neither use proves a prime-gap or a pointwise Pollock statement.
