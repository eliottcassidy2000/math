# A tight moment alias forces an exact number of threshold crossings

Combine the [matched-moment clearance gate](https://github.com/eliottcassidy2000/math/blob/300a790270ca81107303f13c74913fcfb7ef7b03/research/gilbreath-collision-free-matched-moment-clearance-gates.md) with the [real-rooted clean-prefix law](https://github.com/eliottcassidy2000/math/blob/40082ee86e8239284e97dd5c2ea075c77b50abbe/research/gilbreath-clean-crt-tail-poisson-binomial-and-cost-order.md). Two distinct r-prime clean banks match the first r−1 survival reads and are applied after a common Poisson-binomial prefix. Assume that prefix can leave at least r sites with positive probability. Then their difference of cumulative count probabilities, read over increasing thresholds, has **exactly r−1 changes of sign**, ignoring zero entries. The difference of point probabilities has exactly r. The r=2 case includes the [single-crossing result for one balancing swap](https://github.com/eliottcassidy2000/math/blob/5df8e763977711b840dda5556032fce78ff738cc/research/gilbreath-collision-free-wheel-threshold-single-crossing.md).

## Proof

Write D_A(t)=∏_(x in A)(1−tx), and similarly for B. The hypotheses, including D_A(0)=D_B(0)=1, force

    D_A(t)−D_B(t)=c·t(t−1)…(t−r+1),   c≠0.

Indeed both polynomials have degree r; if the difference vanished, the unordered rate multisets would be the same. On the generating polynomial P(1+w) for the common prefix, a clean bank multiplies the w^j coefficient by D(j), since that coefficient is the sum of all named j-set survival probabilities. Thus the signed point-probability generating polynomial in z is

    c (z−1)^r P⁽ʳ⁾(z).

The signed cumulative-probability polynomial has one factor removed: dividing by 1−z gives −c (z−1)^(r−1) P⁽ʳ⁾(z). This is a polynomial since the signed total is zero.

A Poisson-binomial P has all its roots real and nonpositive, so the derivative also does by Rolle's theorem and continuity for repeated roots. It is nonzero under the entering-count hypothesis and P⁽ʳ⁾(1)>0. The point and cumulative polynomials therefore have exactly r and r−1 positive roots respectively, all at 1, and every other root is real nonpositive.

For completeness, Descartes' rule is exact for the number of positive roots of such a real-rooted polynomial. Remove powers of z first. If two consecutive nonzero coefficients have index gap d, the sum of their contributions to the sign-change counts for f(z) and f(−z) is 1 for odd d and 0 or 2 for even d, always at most d. Thus the total of the positive and negative sign-change bounds is at most the degree; all roots being real and nonzero forces equality in both Descartes bounds separately. Applying this gives the asserted exact crossings, even if isolated thresholds tie.

**Scope.** A mixed active prefix need not be real-rooted. The derivative identity survives for it, but the crossing count need not. Banks with more than r slots and only r−1 matched reads can have an additional factor in D_A−D_B, so the tight hypothesis matters. This is a conditional CRT law, not a statement about actual prime frequencies.
