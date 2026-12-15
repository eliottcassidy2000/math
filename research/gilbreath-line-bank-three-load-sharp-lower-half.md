# A cap of three is necessary in the lower half of the optimal four-phase line tariff

The [rational-normal-curve bank](https://github.com/eliottcassidy2000/math/blob/41e4a7233c1078f81fbc0157b5b089f0513b094e/research/gilbreath-line-bank-three-load-rational-normal-curve.md) attains the repeated-bank optimum with no direction used more than three times in PG(3,q). Its open question was whether a different bank with cap two could also attain that price, since the intersection of three planes only rules out a bank explicitly made of planes.

**Theorem.** For 3≤t≤floor((q+1)/2), every integer-weight bank that provides at least t reports on every projective line, at the optimal total price t(q²+q+1), has a direction of load at least three. Thus the cap-three construction is optimal in that range, among *all* banks. For example at q=5,t=3, all optimal 93-report banks must repeat some direction at least three times. No claim for the upper half of the interior tariff is made.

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
