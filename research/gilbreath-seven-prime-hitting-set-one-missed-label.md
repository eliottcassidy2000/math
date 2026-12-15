# One missed label does not weaken the seven-prime scale bound at prime widths

In the [seven-prime hitting-set theorem](https://github.com/eliottcassidy2000/math/blob/a942883b9e34b92b94b20027488e25b7f2bbe404/research/ramanujan_gilbreath_large_sharp_tents_seven_prime_hitting_set.md), suppose the scale is coprime to 15 and **all but one** of the labels exceed 29 and are prime. At every *prime* width parameter (q\ge257), at least six of 7,11,13,17,19,23,29 still divide the scale. In fact the same wheel conclusion holds for every integer q≥252 except possibly **265 and 285**. Those two are genuinely repairable in the single exceptional wheel, not necessarily in the full set of wheels. At q=252 itself, a single missed label still does not open the (23,29) wheel.

A missed label here means we stop requiring one label to be a unit at every wheel simultaneously; it remains in the walk and affects the same signed gap relations. Different labels cannot be dropped separately at different primes.

## Cheap transfer for nineteen of the twenty-one pair wheels

If the clean rising frontier for a unit scale is already empty after h nonzero increments, then at width q≥h+1 the two end prefixes of length h have disjoint label sets. The reverse prefix is the same unit-wheel problem with reversed labels/gap signs. Both clean prefixes are impossible; exactly one missed label cannot hit both. This uses the “prefix empty” column, not the “last complete tent” column, of the [seven-wheel replay](https://github.com/eliottcassidy2000/math/blob/a942883b9e34b92b94b20027488e25b7f2bbe404/research/ramanujan_gilbreath_large_sharp_tents_seven_prime_hitting_set.md) and the [earlier five-wheel replay](https://github.com/eliottcassidy2000/each-problem/blob/edd20c9b9c390c390fb87ac53ced6b48bad843f3/gilbreath/large-sharp-tents-five-prime-hitting-set.md). All but two pair frontiers are empty by h=232. The two late pairs are (19,29) and (23,29).

## Exact two-layer reflection transfer for the two late pairs

Normalize a unit scale to one and leave the initial entrance arbitrary. Work modulo M=15ab. Write v for the current half-gap residue and t for the most recent label, after crossing that gap. At rising depth q keep for each v two bitsets of t, with **exactly zero or one** nonunit label so far. Initialize using the three labels t−4v,t−2v,t of the two leading equal gaps, allowing the missed label also to be the entrance. At the next increment h=q+1 use either preceding gap v−h or v+h, translate labels by 2v, and increment the defect count only if the new label is a nonunit. This keeps one actual sign word in all prime factors of M.

At the meeting gap, the reverse path uses gap −v and ends at t−2v. The two prefixes share **both** t and t−2v. Thus zero defects on one side and at most one on the other always glue. Two one-defect prefixes glue exactly when one of their shared two labels is nonunit: then both defects name the same label. If both central labels were nonunits neither prefix could have cost at most one. This central overlap correction prevents charging one physical defect twice.

The [bitset replay](https://github.com/eliottcassidy2000/math/blob/7e2fab6e456aa5851db1ddc4a156cd58d27d340c/research/gilbreath-seven-prime-hitting-set-one-missed-label.js) gives:

| Pair | Last complete with ≤1 miss | Empty rising frontier | Successful q≥252 |
|---|---:|---:|---|
| 19,29 | 220 | 417 | none |
| 23,29 | 285 | 428 | 265,285 |

Both listed late widths are composite. Thus at every prime width q≥257 every pair of the seven primes still forces one scale divisor. A vertex cover of the complete graph on seven vertices needs six vertices, giving the same product lower bound 7,436,429. The original span bound at q=257, **493,079,862,308**, follows even for a packet with one missed label. At q=265 and 285 these individual necessary tests only give the complete graph minus the (23,29) edge; no realization of simultaneous repair in all the remaining wheels is claimed.
