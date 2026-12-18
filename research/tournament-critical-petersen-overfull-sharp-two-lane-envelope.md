# A sharper full-model range for the overfull Petersen face

The [two-lane unrestricted proof](https://github.com/eliottcassidy2000/math/blob/ad95bdbe7c050f99bac5ce60b0902c9c9eb6e971/research/tournament-critical-petersen-overfull-half-cap-full-model.md) proves the optimal excess q(b+c)(a−q)+bc min(a,2q) for any b,c≤q once a≥5q−2. The *same two disjoint read pools*, compared before rounding, improve the far-overfull threshold to

    a >= ceil((1+2 sqrt(2)) q).

There is an even sharper integer test below. This is sufficient for the true unrestricted optimum; the integer test is sharp for these two particular lane estimates, not necessarily for the actual optimization problem.

## The worst lane has no flipped BC incidence

Use the linked notation in one small-shore lane: x canonical AB arcs and y=a−x flipped, and f flipped / r unflipped BC neighbors of its small endpoint, where f+r≤q. The unchanged arguments cover x≥r or y≤q. In the remaining case x<r, y>q, the two available penalties above the same lane baseline are

    P=x(y−q)+q(q−f),
    O=q(a−2x−q−f).

Here x+f<q, so no positive-part term was dropped in evaluating O. It is enough for one penalty to reach 2qr (the actual endpoint charges are at most 2qr). Since r≤q−f, each difference from that sufficient target is bounded below by the corresponding expression at r=q,f=0:

    P−2qr >= x(a−x−q)−q²+qf,
    O−2qr >= q(a−2x−3q+f).

Thus it suffices that for each integer 0≤x≤q−1, at least one of

    a >= 3q+2x,    x(a−x−q) >= q²

hold. For a≥(1+2 sqrt(2))q, if the first test fails, x>(a−3q)/2. On 0≤x≤q the function x(a−x−q) is increasing in this range of a. At x=(a−3q)/2 its value is (a−3q)(a+q)/4≥q². If (a−3q)/2≥q the first test already covers all x. The two-lane construction and the counting of unflipped transversals in the linked proof apply unchanged.

## Exact integer cutoff for the sufficient tests

For an integer a between 3q and 5q−2, put z=floor((a−3q)/2)+1. If z≥q the test passes automatically. Otherwise just check z(a−z−q)≥q², since the first inequality covers smaller x and x(a−x−q) is nondecreasing on integer 0≤x≤q−1 when a≥3q. Equivalently the threshold for these sufficient tests is

    max over 0<=x<=q−1 of min(3q+2x, x+q+ceil(q²/x)),

where the second entry at x=0 is infinity. For q=2,4,6,8,10 this gives a=7,14,22,30,38 respectively. For q growing, the ratio tends to 1+2 sqrt(2): take x close to (sqrt(2)−1)q, where the two thresholds cross. For a≥3q, every such x has y>2q, so with r=q,f=0 the full endpoint quota is exactly 2q². Hence below this integer cutoff in the far range, the pair of estimates can genuinely miss that quota. No counterexample to the optimization formula follows.
