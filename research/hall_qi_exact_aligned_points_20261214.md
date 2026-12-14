# The only aligned Hall points over the Gaussian rationals are the degenerate ones

The [rank-zero and twist gate](https://github.com/eliottcassidy2000/math/blob/f77cb5becf35b843e0c726f783a2fdd132254fb7/research/hall_noncm_factor_rank_zero_and_quadratic_lift_rank_gate_20261214.md) leaves one locally admissible quadratic field in the torsion lane: Q(i). In that field the normalized genus-three aligned cover has exactly four points, all with k=0:

    (r,k,w)=(±i,0,±i), independently signed.

In particular there is no **nondegenerate** aligned lift in Q(i), despite solubility at every completion and despite the existence of actual aligned points.

## Rank of the −1 twist

In shifted coordinates E is y²=X(X²−3X+9). Its −1 twist is y²=X(X²+3X+9), whose 2-isogenous partner is y²=X(X−9)(X+3). On the twist the squareclass image is contained in {1,3}, by positivity of X and the prime support of 9. Both occur: the origin and (3,9).

On the partner the available classes are ±1,±3, with 1 and −3 realized by 2-torsion. Class 3 would require coprime u,v with

    n² = 3 u⁴ − 6u²v² − 9v⁴ = 3(u²−3v²)(u²+v²).

If 3 does not divide u the right side has valuation one at 3. Otherwise v is a unit at 3, the valuation is two and the unit after dividing by 9 is −1 modulo 3. Neither can be a square. Since the image is a group and −3 occurs, class −1 also fails. The rank formula gives 2^rank=(2·2)/4=1. Together with rational rank zero of E, this gives E(Q(i)) of rank zero.

## Exact torsion and pullback

Only 2-primary torsion is possible, by the good reductions at 5 and 7 as in the earlier proof. At 5 the field Q(i) splits, so reduction injects all 2-primary torsion into E(F₅) of order four. The points at X=−3, with y=±9i, have order four by the duplication formula, so the bound is exact.

The aligned cover satisfies 3k²=r²+1 and w²=−3r⁴−3r²−1. Infinity cannot occur over Q(i), since 3 is not square there; r=0 is excluded by k²=1/3. At every other point put z=r². The quotient to E in the original x-coordinate is x=−3/z−4 and y=9rkw/z². It is finite and cannot hit the two order-four points, whose x is −4, for any finite nonzero z. The only remaining image is the two-torsion point x=−1, which requires z=−1 and gives exactly the displayed four points. All four are smooth since r and w are nonzero. This exact result is for the marked Hall cover; it does not settle global alignment over the other quadratic fields.
