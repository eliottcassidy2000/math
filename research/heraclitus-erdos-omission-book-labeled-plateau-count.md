# Counting named repairs at the first and full omission plateaux

The [four-type and partition-type census](https://github.com/eliottcassidy2000/math/blob/9e7138d9579fda46e2a2a5b50fa537414dfd68f1/research/erdos-omission-book-plateau-endpoint-census.md) classifies optimal endpoint tables up to shore symmetries. Here we keep the physical row/column labels and all original omission names, fixing the initial maximum-floor table. Count final labeled assignments, not sequences of edits. In the same host, let r≥5 and n=r+1. Define A(z)=Σ_(j≥0) z^j/(j!)². Then the exact number of optimal named repairs is
```
t=r−1:    N₁ = n² r [r²(r²−1)+2r+2].
t≥r:      N₂ = N₁ + 2n²r + 2n²r² + 2n(r!)² [z^r] A(z)^n.
```
For r=5 these are 110,160 and 4,722,192. Thus the isomorphism plateau admits a finite count on each side of its one-step floor transition, but the physical multiplicities of the types are very unequal.

## Label counts, with no division by edit order

Optimal cost is r, with h=0 by [cap rigidity](https://github.com/eliottcassidy2000/math/blob/142d99336e74c6a0cd0b1d8aff0d35db4476ecdd/research/heraclitus-erdos-omission-book-all-slack-and-cap-rigidity.md). Every edit is one of the r labels at the endpoint's high-block holes; none of the initial r marked labels moves. For any fixed endpoint table, the r moved labels may be allocated to the receiving cells in exactly r!/∏a_j! ways, where a_j are the additional occupancies of those cells. Consequently arrows or edit orders are not counted.

Orient (p,q)=(1,r−1) at the first plateau. Pick the deficient row in n ways and the r−1 deficient columns in binom(n,2) ways. The extra hole meets only the row in 2 ways, only a deficient column in r(r−1) ways, or neither in 2r ways. The receiving multiplicities are (r−1,1) in the first case and (r−2,1,1) in the other two, giving weights r and r(r−1) respectively. The fourth table type has one special row and one special column, n² labeled choices and weight r. Doubling for the transposed orientation and simplifying gives N₁.

At full plateau the additional (1,r) type has n² choices and weight r. In (0,r), choose the unique high column without a hole in n ways. If all high row increments are 1, write u_i for the hole occupancy of row i, so Σu_i=r. The r different hole columns can choose rows in r!/∏u_i! ways, and their r labeled omissions are reallocated to the arms in precisely the same number of ways. The product of the two factors explains the **squared factorial** in the coefficient. Finally, the exceptional (0,r) type has all holes in one row and a different row with increment 2; n²r choices each have weight r. Double again for transposed orientations. These cases exhaust the prior table census.

## Typical hole rows at full plateau

The subfamily counted by A(z)^n dominates the other terms, which are polynomial in r: the occupancy vector with r entries equal to one already contributes (r!)² in a single orientation. Let ζ>0 be the unique solution of ζA'(ζ)/A(ζ)=1; the derivative with respect to log ζ is a strictly positive variance, and the mean runs from zero to infinity. In the dominant subfamily the hole counts of the n high rows have exactly the law of iid
```
Pr(X=j)=ζ^j/[(j!)² A(ζ)]
```
conditioned on ΣX_i=r=n−1. The classical lattice local CLT applies (span one and finite moments of all orders) and the conditioning event has probability of order n^−1/2. By exponential concentration of the iid occupied-row indicators, conditioning preserves their limiting proportion. Thus under a uniform optimal **named** endpoint with t≥r, the fraction of high rows carrying holes tends to 1−1/A(ζ)=**0.7151472646…**, where ζ≈1.6697803566. This is a conditioned occupancy law from counted labels, not the distribution obtained by weighting each partition or each unlabelled table type equally.

For an independent small weighted check, enumerating all 6^5 row assignments of the five distinguishable hole columns gives Σ 5!/∏u_i!=384,156 for r=5, as in the coefficient formula. All statements concern the reference finite host only, not unrestricted Erdős #600 or #1033.
