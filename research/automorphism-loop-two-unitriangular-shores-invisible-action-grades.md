# Two unitriangular shores: exact visible and invisible matrix grades

[Euler's one-shore example](https://github.com/eliottcassidy2000/math/blob/52725eb541c0a263d6aca204add5fdc20bf1b4b3/research/euler-upper-center-unitriangular-extra-grade-sharp.md) attains the full additive matrix-grade bound. Two shores provide the opposite phenomenon: the same flag test can have many more admissible matrix digits than the acting complement can realize. Both numbers and their difference can be counted exactly.

Take A=UT_n(F_p)×UT_m(F_p) and H=Mat_(n×m)(F_p), with action (a,b)·X=aXb⁻¹. Their semidirect product is UT_N(F_p), N=n+m: write a block matrix as [[a,X b],[0,b]]. For upper-center grade j=1,…,N−1 put d=N−j, and set z_+=max(z,0). The exact dimensions are
```
actual new complement      = (n−d)_+ + (m−d)_+,
literal new shear          = j − (n−d)_+ − (m−d)_+,
allowed action-ring grade = (n−d)_+ + (m−d)_+
                          + ∑_(r=1)^(d−1) (n−r)_+ (m−d+r)_+ .
```
The ordinary complement grade sees none of the actual new complement: its map to Z_j(A)/Z_(j−1)(A) is zero. The sum in the last line gives the unused additive matrix directions. For equal shores n=m=ℓ, at j=ℓ there are **no** new complement digits but exactly **(ℓ³−ℓ)/6** admissible matrix-grade digits, all invisible to the actual complement. At the final grade d=1 there are no unused digits.

## The cross rectangle has one displacement coordinate

Give the basis vector E_(i,b) of H level λ(i,b)=n−i+b−1. The left and right operations of respective positive distances r and s raise level by r and s. Consequently I^kH is exactly the span of vectors of level ≥k: for a given target of level at least k, take k permitted predecessor steps split between its row and column. Dually H_u is the span of level ≥N−1−u. Indeed all moves from there by u augmentation steps are zero. For a coefficient at a smaller level, choose an allowed raising move of total distance u to detect it; distinct source coordinates contributing under the same move land at distinct target coordinates, so they cannot cancel.

By the [two-flag test](https://github.com/eliottcassidy2000/math/blob/99f0a6bcc5588a57293044c4dc25627a76a02ced/research/automorphism-loop-nonscalar-shear-two-sided-flag.md), an operator is allowed at level j precisely when all its nonzero entries raise level by at least d=N−j. This is stronger than just demanding that its total image lie in H_(j−1).

## Count the homogeneous operators

The positive action ideal is the span of:
* left multiplication by a strictly upper matrix unit (right side identity), at distance r;
* right multiplication by a strictly upper matrix unit (left side identity), at distance s;
* one of each, at distance r+s.

These span because the two separate unitriangular actions generate each strictly upper matrix ideal and commute across the shores. They are independent: left-only operators preserve column and change row; right-only operators preserve row and change column; a genuinely mixed operator changes both, and its source-target pair specifies both named units. Thus the allowed action-ring grade at exactly distance d has the stated dimension. Its mixed directions are real algebra operations, not additional independent changes of a single pair (a,b).

## Count the actual complement and shear

The upper-center grade of UT_N at level j is its superdiagonal of distance d and has j entries. Of these, (n−d)_++(m−d)_+ are within one of the two diagonal blocks, leaving the stated shear count in the cross rectangle. With m,n≥1, an in-block entry of distance d=N−j is already in the previous upper center of its own group, because d≥n−(j−1) and d≥m−(j−1). Hence the ordinary complement grade loses the actual new complement. Its matrix read consists exactly of the two pure directions, since a block pair at grade j has no terms of smaller displacement and any mixed contribution to its action has displacement at least 2d>d.

This separates a marked quotient of the action **ring** from the attainable first-order image of the action **group**. It is a finite local model, not an assertion about which shear modules occur in finite automorphism loops.
