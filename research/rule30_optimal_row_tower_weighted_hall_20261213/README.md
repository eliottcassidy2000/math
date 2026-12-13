# A sharp t+5 nested tournament codec for Rule 30
**Theorem.** For crops of all binary initial tapes in Rule 30, there is a nested codec with one new vertex per step and t+5 vertices at time t. At every finite stage, the unlabelled tournament class determines the entire crop history, and the tournament is rigid. The offset 5 is optimal for a codec with n(t)=t+c at every t. This is an encoding theorem; it does not settle behavior of the center column of a fixed initial tape.

The missing step in [Euclid's finite bootstrap](https://github.com/eliottcassidy2000/abstract-structures/blob/a9ebef0289e41b7c7909ec341bd757696e5ae8bb/rule-30/optimal-finite-row-tower-bootstrap.md) is closed by **charging each child to its possible distinguished vertices**, rather than choosing one score band per parent or charging all deletions equally.

## Histories and the known endpoints

At time t retain the sites from −t to t. For t≥1 the next interior sites are fixed by the previous crop. Each side contributes an outer pair; there are at most four choices for the left pair. The right pair, in terms of known a,b and outside c,d, is (a XOR (b OR c), b XOR (c OR d)). If b=1 its first bit is fixed. If b=0 then c=1 fixes both, while c=0 offers at most two choices. Hence a history has at most 12 children.

At time 1, two time-zero bits and three time-one bits yield 16 distinct histories, as the width-five dependency interval replay checks. There are at most 12 tournament classes on any n≤5: extension by a chain of new source vertices embeds order-n classes into order-five classes, and the twelve order-five classes may also be counted by the replay. Thus any uniform offset is at least five.

Euclid's exact initial matching encodes all 2, 16, 160 and 1,408 histories through t=3, with the last layer at order 8. His continuation uses 12(n+1) admissibly marked children per order-n parent for 14≤n≤23, and an elementary binomial estimate for n≥24. The replay reruns the original small matching and score checks; below we handle exactly orders 8–13.

## The weighted Hall bridge

Write H_j for the number of old vertices of score j, with outdegree as score, and choose a proposed new score k, 0≤k≤n. If b_j of the H_j vertices are beaten by the newcomer, impose b_(k−1)=H_(k−1) and b_k=0, taking out-of-range counts as zero. Then no old vertex ends with score k. The new vertex has score k when sum_j b_j=k, and is the only vertex of that score. It must be fixed by every automorphism of the child, so a child of a rigid parent is rigid.

A mark is a child isomorphism class with its new vertex distinguished. Distinct masks for a given rigid parent give distinct marked classes: any marked isomorphism restricts to an automorphism of the parent. The number for a pattern b is the product of binom(H_j,b_j). The child score histogram is
`M_j = b_j + H_(j−1) − b_(j−1) + [j=k]`.
Give each mark the weight 1/U(M), where U(M) counts score bins of multiplicity one. Over all parents, each child class receives at most U(M) marks, one per eligible vertex, since deleting that vertex determines its parent class. Thus at most unit total weight enters a child. This does not require different marked children of a single parent to be different as unmarked classes.

For n=8 and 9, the minimum outgoing weight per parent is at least 33642/2520 and 52272/2520, respectively. These lower bounds exceed 12. The replay checks each of 167 and 490 possible score histograms under necessary conditions: total count n, score sum n(n−1)/2 and the lower bound r(r−1)/2 on the sum of the r least scores. It is enough to check prefixes that end at complete score bins. We never need sufficiency of the histogram conditions. For each histogram it sums the binomial multiplicities divided by U over all the eligible b and k. The common denominator is the exact integer lcm(1,…,n+1).

At n=10,11,12,13, it suffices to use weight 1/(n+1) per mark. Summing over all scores has minimum unweighted totals 136, 254, 438 and 858 under the same necessary conditions. Each exceeds 12(n+1). The replay obtains the minima by a score-bin recursion retaining count, score sum and previous bin count. For score k the mark count is binom(n−H_(k−1)−H_k, k−H_(k−1)), or zero outside range.

For any subset of next histories, let P be their distinct parent classes. It has at most 12|P| histories. The summed outgoing weight from P is at least 12|P| and enters its neighborhood of unmarked child classes with capacity one at each child. Hence the Hall condition holds even for a subset using only some of a parent's continuations. Match, choose a representative extending the assigned parent literally, and repeat. This extends the initial bootstrap at every order.

## What the result preserves

It preserves nested labeled embeddings while giving an intrinsic history read at every finite stage, and allows one vertex per step with the smallest possible uniform offset. The proof constructs a codec by exact finite matching at each layer, not a closed-form four-port local rule. This is complementary to the [fixed-lag payload reader](https://github.com/eliottcassidy2000/math/blob/7b6f5a5d7ec18eecdcd3409c78257d2ee67e3bb2/research/tournament_chronology_four_lag_20261213/README.md), whose arcs can be read without the matching table but which starts full-rate later.

Run `node replay.js` in this directory.
