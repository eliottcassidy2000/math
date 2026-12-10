# Mixed Haar covers extend to bounded-rank labelled intersections

**Status: PROVED** for product measures, including mutually exclusive residue labels at each coordinate. No converse is asserted for an activated union of ordinary integers. This extends the [mixed hub and edge charges](https://github.com/eliottcassidy2000/math/commit/6f6cb983082a6e969396263307305df0e0243e4e) to higher-order packets; compare [nonuniform expectation thresholds](https://epubs.siam.org/doi/full/10.1137/23M1587075) for adjacent threshold questions.

Let the coordinates be independent and have finite alphabets. A label is an exact value at a coordinate, of probability a_l>0. A packet e is a nonempty set of compatible labels prescribing at most r distinct coordinates. It is active if all its labels occur. Within each packet, write a(S)=product of the label probabilities for S contained in e. A mixed cover chooses nonempty labelled subpackets so that each e contains a chosen one, with cost equal to the sum of their a(S). Let C be its infimum.

With B_r=binom(r,floor(r/2)) and M_r=2^r-1, the exact comparison up to rank-dependent constants is
`C/(C+B_r M_r) <= P(some packet is active) <= min(1,C).`
For r=2 the constant in the denominator is 6; for r=3 it is 21. No independence is assumed between two values of the same coordinate.

## Pack, then charge the overlaps

For a finite packet family, process the packets greedily, giving e as much nonnegative weight y_e as all remaining subpacket capacities allow. Set a capacity a(S) on every nonempty labelled S contained in a packet, for the sum Y_S of weights of packets containing S. Every packet ends up containing a saturated subpacket, since raising its own weight encountered a tight constraint. The inclusion-minimal saturated subpackets still cover. They form an antichain, so each e contains at most B_r such subpackets by Sperner's bound. With Y=sum_e y_e, summing the tight capacities over the chosen cover gives C<=B_r Y.

Take Z=sum_e y_e * 1_(e active)/a(e), of mean Y. For compatible packets the normalized covariance is exactly 1/a(e intersect f)-1, with zero for disjoint coordinates. For incompatible packets it is -1, so dropping those terms is safe. Expand each compatible covariance as
`sum_(nonempty S subset e intersect f) product_(l in S)(1/a_l-1).`
For an upper bound on the resulting sums collect *all* packet pairs sharing each labelled S, even incompatible pairs (only nonnegative terms are added in this step). Thus
`Var Z <= sum_S Y_S^2 * product_(l in S)(1/a_l-1)
       <= sum_S Y_S
       <= M_r Y.`
The middle inequality uses Y_S<=a(S); the last line just counts at most M_r nonempty subpackets per packet. Cauchy–Schwarz gives P(Z>0)>=Y/(Y+M_r), hence the displayed lower bound. For the upper bound, a chosen subpacket must be active whenever a packet containing it is active, and the union bound applies. In the independent Bernoulli case with just one offered label per coordinate, the covariance expansion before the inequality is an equality.

## Infinite tails

For countably many packets, finite exhaustion preserves the bounds. The global infimum cost equals the supremum of finite-family minima: the feasible cover choices are binary, each packet condition is finite, and a uniform bound on the nonnegative total cost is a closed constraint imposed on every finite partial sum. Compactness joins the finite constraints.

For tails removing packets wholly supported in an increasing finite coordinate bank, the activated tail events decrease to the event that infinitely many packets are active. The finite alphabets ensure that only finitely many distinct packets fit any bank. Thus arbitrarily cheap mixed tail covers are equivalent to almost surely finitely many active packets, for any fixed rank bound. For prime coordinates, distinct exact root labels of one prime may be exclusive; the negative-covariance step explains why this does not spoil the product-Haar criterion. An arithmetic transfer still needs its own finite-tag and uniform truncation estimates.
