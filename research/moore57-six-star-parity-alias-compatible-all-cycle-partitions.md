# No support-cycle partition alone excludes either small dyadic obstruction

The [small-patch classification](https://github.com/eliottcassidy2000/math/blob/4583f917b2b61a2246f221e751495400ec34e76f/research/moore57-small-degree-aware-margin-patches-odd-primes.md) identifies the first degree-aware binary dependence as the six stars of K6 on its fifteen edge labels. The named support cycles certainly constrain where the fifteen labels can sit: each five-packet must avoid all pairs at cycle distance one or two. Nevertheless **every permitted 45-site cycle partition admits a placement of the six stars satisfying this constraint**. Thus no test using only the cycle partitions and that forbidden-pair rule can remove the binary obstruction.

## Place a round-robin schedule in the named cycles

Use a one-factorization of K6, i.e. split its edge set into five perfect matchings of three edges. Explicitly label the six vertices ∞ and Z/5. For each j∈Z/5 the matching is
```
{∞,j}, {j+1,j−1}, {j+2,j−2}.
```
Each support cycle of length l≥5 has floor(l/5) disjoint chunks of three consecutive sites that are separated from one another, including across the wrap, by at least two unused sites. For example take positions 0,1,2 then 5,6,7 and so on. Across all cycles there are at least five such chunks: (l≤9\lfloor l/5\rfloor) for every (l≥5), and the lengths sum to 45.

Put the three edge labels of one matching in one chosen chunk, using five chunks. Any two labels within a chunk are disjoint K6 edges, hence cannot occur in the same K6 star. Labels in distinct chunks have support-cycle distance at least three (or lie in distinct cycles). Therefore each of the six star blocks is a legitimate radius-two independent five-set, any two blocks meet in precisely the single anchor labeled by their connecting edge, and their XOR is zero since every used anchor appears exactly twice.

## What remains untested

This gives the six-block binary dependence with legal support distances on every cycle partition, not six actual packets of a Moore graph. The remaining 84 five-packets, the exact pair design, the opposite bank, and the named exterior graph are not supplied or shown completable. A successful veto needs more than the support-cycle marks alone; for example it could use the neighbors of the six packets outside their five anchors. The construction is a round-robin analogue of retaining the named slots instead of just an aggregate degree, not a Moore-57 existence result.

## The two-fourfold pattern also fits every support-cycle partition

The [exponent-two pattern](https://github.com/eliottcassidy2000/math/blob/d5df683e357fac352e49501d6b3ed91592ae8e65/research/moore57-small-erased-packet-banks-exact-dyadic-patch.md) has eight blocks, arranged as the four left and four right stars of K4,4. Its sixteen edge labels are supplemented by one anchor shared by all four left stars and another shared by all four right stars.

For cycles of length l≥6, reserve floor(l/6) chunks of four consecutive sites, with two unused sites before the next chunk including across the wrap. On a 5-cycle use a single four-site chunk. The total is at least five: for every l≥6, l≤11 floor(l/6), and the single slot on a 5-cycle also satisfies that bound. Four chunks hold the four disjoint matchings of K4,4, labeled (i,i+j) for i in Z/4 and j=0,1,2,3. These four labels in each chunk belong to disjoint stars, so nearby positions do not create a forbidden within-packet support pair.

In the fifth chunk put the two fourfold anchors at its first two sites. They belong to disjoint stars and may be adjacent. Leave its other sites unused. In every cycle that also has a grid chunk, these anchors are more than two steps from the nearest grid label, by the two-site separating gaps (and unused suffix of the reserved chunk). If the reserved cycle is a 5-cycle, it contains no grid labels. Thus the full eighteen-label exponent-two obstruction also respects all named support distances, irrespective of the cycle partition. Its realization as part of a full packet design remains open.
