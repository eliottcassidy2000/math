# All coprime periodic Helly directions, including the single even axis (pass 135)

Directory 000074: operational technology excluded. Independent extension of [all-odd theorem](https://github.com/eliottcassidy2000/math/commit/df5d22de27de17824fe08906a19dfb304c975e8a). The odd restriction is fully removed: for ANY pairwise coprime integer orders d_i>=2, any alphabet with >=2 symbols, n divisible by their product, first failure of the same-radius neighborhood intersection identity is exactly

    T = sum_i floor(d_i/2).

At most one order is even, and its half-leg in this formula is integral. This covers 2 as an actual binary coordinate, not an asymptotic.

## Two-axis and upper bound
The cross-period lower distance d+e−2 for centers outside their common code used only coprimality and nonconstant line histograms; valid for order2 too (the extreme histogram (1,1)). The first possible shared radius is ceil((d+e−2)/2) = floor(d/2)+floor(e/2) for coprime orders (at most one even). For all axes choose coordinate-star marked occupancy floor(d_i/2)+1 on each line through the common root. Weight T+1; nearest individual code costs T for odd line, T−1 for even line. Common distance is T+1 since product >=2(T+1) (equality possible only 2,3), so sharp.

## Lower: verify the two integer guards, then reuse exact ledger
For k>=3, s largest, r second largest, suppose t<T. The largest-axis projection as in pass127 is within B=floor(2t/s)<=k−1 of every shorter code. We need (i) B below their common-code weak two-largest threshold, and (ii) 2(B−1)<=r−2, so the cycle-rank correction is absorbed. The only possibly new issues come from the even axis.

Sorted orders d_j>=2j−1 for j>=2 (there is at most one even). For k>=5, two largest remaining sum >=(2k−3)+(2k−5), so weak threshold >=2k−5>k−1. For k=4, possible weak failure only if r=5, next=3, with first even 2 or4: then 2t<=s+12−3−2=s+7, B<=2, weak threshold3. For k=3, possible weak failure only remaining 2,3; then 2t<=s+1, B<=1, weak threshold2. Thus (i) always holds. We used that the weak lower theorem merges the two largest coprime orders first, then merges their product with each smaller one, preserving the strict threshold; it does not depend on parity.

For (ii), r>=2k−2 suffices. For k>=6, r>=2k−1: if r<=2k−3, the first k−1 orders would need every odd 3,5,...,2k−3 and one even; this includes both 3 and9, contradiction. For k=5 the only smaller r is7, and the first four orders are at most 4,3,5,7 (even may be2 or4). Hence s>=11 and 2t<=s+19−4−2=s+13, B<=2, so guard holds. For k=4 r=5 gave B<=2 above. For k=3 r=3 gave B<=1. All guards proved.

Now choose B-word in C_s within t, quotient lies within b<=B of common, normalize baseline; nonzero support b s-lines. For r-majority lines, write u count, h named surviving intersections, A additions and A_r additions on these lines, C components, beta cycle rank of their bipartite incidence graph. Same derivation:

    A−A_r+C <= t−b(s−2)/2−u(r−2)/2+beta
       <= t−(s+r−4)/2
       <= sum_remaining floor(d_i/2)+1+floor(s/2)−s/2+floor(r/2)−r/2.

If both s,r odd, last expression is exactly remaining half-leg sum. If one even it is that sum+1/2, and LHS is integer, still at most that sum. The second inequality uses beta<=(b−1)(u−1) and guard (ii). Every positive line in a fresh direction d contains at least floor(d/2)+1 nonzero sites, regardless of parity. Attach it to distinct old components at shared nonzero sites. Hence unaccounted additions + component count drops by at least floor(d/2), exactly the appropriate integer price. At all axes exhausted it is <=0, impossible since at least one component persists. This is the all-order proof including even directions.

Examples 2,3:2; 2,3,5:4; 4,5,7:7; 2,3,5,7,11:12; 8,9,25:20. The even half-axis may overpay one edit on its own local chart but not in global threshold.

## Atlas roots
- [Antipodal CRT digit cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-digit-cubes-crt-support-packing.md): binary axes require their own named support.
- [Common CRT sign deadline](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-crt-sign-reveal-deadline.md): one phase may have a different integral rounding than the others.
- [Armstrong CRT valuation simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-two-digit-crt-valuation-simplex.md): separate valuation-coordinate roles before taking the full sum.

Shannon's balanced binary shortening similarly carries a radical only at one parity of the shore size. Here the half-unit parity rounding is exact and the component budget absorbs it without changing the integer global price. No arithmetic conjecture follows from this model alone.
