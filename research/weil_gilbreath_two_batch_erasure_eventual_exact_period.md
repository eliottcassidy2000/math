# Exact eventual periods in the circular two-batch pure-erasure budget

Let T_r(D) be the cost for 2r alternating runs, two batches of repeatable circular interval reports, no wrong replies, and D−1 marked erasures. This uses [Euclid's exact integer arc envelope](https://github.com/eliottcassidy2000/each-problem/blob/84394a1b27a550246d697ae40ff3196765262bd6/research/euclid-circular-two-batch-pure-erasures-all-orders-20261215.md), the [closed coefficient](https://github.com/eliottcassidy2000/math/blob/f4de25ad197565f54fa0a71942439050f13d690a/research/weil_gilbreath_circular_two_batch_coefficient_closed_form.md), and goes beyond the one-way period translation in [Tate's exact fourteen-run proof](https://github.com/eliottcassidy2000/math/blob/3799c96fed0e827df59158e18520d3c10df1938a/research/gilbreath_ten_run_exact_erasures_and_closed_leading_constant_20261215.md).

For r≥8 put k=max{j:j(2j−1)≤r}, P=4k+1, and N=r+2k(k+1). Then T_r(D)−ND/P is **eventually exactly P-periodic**, with an explicit cutoff and residue recipe. When r=k(2k−1), the statement simplifies to T_r(D)=kD for all sufficiently large D, not just multiples of P.

## Two strictly crossing arc lines

Suppose k(2k−1)<r<(k+1)(2k+1). Put x=r/P, a=N/P, C=r(k+2), and D₀=P(rC+r+1). Define the two-line integer cost
```
B(D,t) = max_(j=k,k+1) [ t + j(D−floor((2j−1)t/r)) ].
```
For every D≥D₀,
```
T_r(D) = min_(t integer) B(D,t).
```
In particular, write D=qP+b, 0≤b<P. Then
```
T_r(D) = qN + min_(u integer) B(b,u).
```
The residue minimum can be evaluated just over |u−xb|≤C, allowing negative u at these small representative budgets. This finite formula returns the whole eventual period, including any nonzero gaps above ceil(aD).

Proof: dropping floors gives the two lines of slopes 1−j(2j−1)/r in opening t, one strictly positive and one strictly negative. Both have absolute slope at least 1/r and meet at t=xD, value aD. Therefore B(D,t)≥aD+|t−xD|/r. Taking t=ceil(xD) incurs at most one from moving the opening and at most k+1 from a floor, so any B-minimizer lies in the C window. All other odd-arc lines, plus the full-erasure and no-tail lines, lie strictly below the continuous optimum there **at its center**: at x the two maximal arc indices are exactly k,k+1, and the full-erasure line is strictly lower for r≥8. All line values at x have denominator dividing P, so their gap at t=xD is at least D/P. Moving C sites changes any such line by at most rC, and the floor adds at most r. Thus they stay below aD throughout the window for D≥D₀. The window is contained in the physical domain 0≤t≤rD at that cutoff. Even arcs are dominated by the preceding odd arc. Finally, adding P to D and r to t increases each of the two remaining lines by exactly N, so the two-sided minimum translates without assuming any initial period of rounded equality.

## Flat arc cases

If r=k(2k−1), the j=k line is t+k(D−floor(t/k))≥kD. Choose t to be a nearest multiple of k to D r/(4k). It attains kD on that line. At the unrounded center, each other odd line lies below kD by at least D/(4k): the closest neighboring index k+1 loses 1/(4k) in normalized cost, and k−1 loses 3/(4k), by the concave quadratic in arc index. The all-erased and no-tail lines are also strictly lower by at least that amount since r≥8 implies k≥3 and r/(4k)>1. Rounding the opening changes another line by at most rk/2, and its floor adds at most r. Thus D≥4k(rk+r) is a sufficient cutoff for exact kD.

The cutoffs are conservative. The point is to replace the unbounded progression search by a fixed finite recipe at every circular order. These are pure report erasures, not lies or prime gaps.

## Exact eighteen-run budget at every D

For r=9, one two-line residue period b=0,…,8 is
```
  0,3,6,8,10,12,15,17,19 .
```
Thus T_9(D) equals 21 floor(D/9) plus this entry, with the sole exception T_9(1)=4. To see the exact residue lower bound even before the general cutoff, minimize the two-line envelope on b−representatives: for b=0,…,8 the bound B(b,u)≥7b/3+|u−b|/9 and a test at u=b allow a finite scan of |u−b|≤36. Translation adds 21 to B. For the upper bound, base budgets D=2,…,10 are attained by openings 2,4,4,6,6,9,9,9,9, respectively. Repeatedly add 9 to D and to the opening size. All full-envelope lines increase by at most 21, and the two-line lower bound increases by exactly 21. At D=1 the cost 4 follows directly from the full envelope (a budget of 3 forces t≤3, and none of those four openings works).

The persistent residue offsets above ceil(7D/3) are exactly one at D≡2,3,6 (mod 9) and zero otherwise, apart from the additional small exception D=1.
