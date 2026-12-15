# A cap of three is necessary in the lower range of the optimal four-phase line tariff

The [rational-normal-curve bank](https://github.com/eliottcassidy2000/math/blob/41e4a7233c1078f81fbc0157b5b089f0513b094e/research/gilbreath-line-bank-three-load-rational-normal-curve.md) attains the repeated-bank optimum with no direction used more than three times in PG(3,q). Its open question was whether a different bank with cap two could also attain that price, since the intersection of three planes only rules out a bank explicitly made of planes.

**Theorem.** For 3≤t≤floor((q+1)/2), every integer-weight bank that provides at least t reports on every projective line, at the optimal total price t(q²+q+1), has a direction of load at least three. Thus the cap-three construction is optimal in that range, among *all* banks. For example at q=5,t=3, all optimal 93-report banks must repeat some direction at least three times. The final section sharpens this to floor((2q−1)/3).

## A positive fractional plane representation forced by equality

Write P=q²+q+1 and w(x) for a point weight. Some point z has weight zero, since there are qP+1 points and the total weight is tP≤qP. At **every** zero point the P pencil lines partition the other points, so each line in its pencil has weight exactly t. Consequently a plane H containing a zero point has weight w(H)=(q+1)t.

A plane without a zero point has weight at least P, strictly larger than (q+1)t. Define
```
alpha_H = (w(H)−(q+1)t)/q².
```
The coefficients are nonnegative, strictly positive exactly on those full planes. Counting all plane margins through a point x gives
```
w(x) = sum_(H contains x) alpha_H,
sum_H alpha_H = t.
```
Indeed a point lies in P planes, a pair in q+1, and the coefficient of w(x) after subtracting P baseline plane sums is q². This is an equality certificate for *any* optimum, not an assumption that it is an integral sum of planes.

## Bootstrap from a half to two thirds

Assume all w(x)≤2. Let M count the full planes. A common point of any two full planes shows that their coefficients sum to at most two. Because t≥3, there must be at least three full planes; averaging the pair inequalities gives M≥t. Every full plane has
```
alpha_H ≥ [P−(q+1)t]/q² = 1−(t−1)(q+1)/q² > 1/2.
```
It follows that every point on the intersection line of two full planes has weight two (its integer weight is strictly greater than one). No line can lie in four full planes, because their coefficients would sum to more than two at its points.

Fix a full plane H. Its M−1 intersections with other full planes yield at least ceil((M−1)/2) different doubled lines in H, since each such line is shared by at most two other planes. Choose r=floor(t/2) of these lines. They cover at least r(q+1)−binom(r,2) points by inclusion–exclusion; two distinct lines in a projective plane meet in just one point. Hence
```
alpha_H ≥ 1 − (t−1−r)(q+1)/q² − r(r−1)/(2q²)
        > 1 − 1/4 − 1/32 > 2/3.
```
For the strict bounds use t−1−r≤(q−1)/4 and r≤(q+1)/4. But any three full planes in PG(3,q) have a common point, and their coefficients would now sum to more than two. This contradiction proves the all-bank obstruction. It is a projective multiplicity bound; it does not assert an actual prime selector supplies the corresponding reports.


## Sharpening: the same cap-three conclusion through floor((2q−1)/3)

In fact the all-bank obstruction holds for every **3≤t≤floor((2q−1)/3)**. Start with s=t−1 and s≤2(q−2)/3, so the prior plane representation gives every positive alpha_H>1/3. For any fixed H and any pair of other full planes, choose a point common to the three. It has weight two, since all three coefficients exceed 1/3. If at most R full planes pass through one point, a doubled point can be assigned at most binom(R−1,2) such pairs for this fixed H. Thus
```
number of doubled points of H ≥ binom(M−1,2) / binom(R−1,2).
```
Any three full planes have a common point, so their coefficient sum is at most two; averaging gives M≥3t/2. Therefore (M−1)(M−2)≥(9/4)s²−1/4. Starting with alpha_H>1/3 gives R≤5. The pair charge upgrades the minimum coefficient to at least
```
1 − s(q+1)/q² + [(9/4)s²−1/4]/(12q²) > 2/5.
```
The displayed quadratic decreases on the relevant s range; at s=2(q−2)/3 it equals 5/12+1/(3q)+79/(48q²). Now R≤4, so charging the same pairs again replaces 12 by 6. At the same endpoint the new value is 1/2+47/(24q²), hence every positive coefficient is above 1/2.

The pair-intersection lines are now all doubled and each line is in at most three full planes. Fix H and choose r=floor(3t/4) distinct such lines, possible because there are at least ceil((M−1)/2). Counting their union gives
```
alpha_H ≥ 1 − (t−1−r)(q+1)/q² − r(r−1)/(2q²) > 2/3.
```
Here t−1−r≤t/4, r≤q/2, and t≤2q/3 make the sum subtracted at most 7/24−1/(12q). A triple of full planes then contradicts cap two. The proof still allows all fractional decompositions and does not assume the original bank is a sum of integral planes. The range above this cutoff remains open in this argument.
