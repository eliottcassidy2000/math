# The exact gluing surcharge for three antipodal two-point charts

For the [circle transport model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/42e821f95cc84bc7afd3d2a9c9d2b8f9d1a365b4/sources/project-zeros-circle-transport-and-three-chart-obstruction.md), there is a sharp constant in the three-chart problem when each chart is uniform on an antipodal pair. Write the circumference as L, the chord cost as f(d)=d(L−d), and let a,b,c be the successive gaps between the three directions on the quotient circle of circumference L/2. The independent pairwise minimum, with probability mass one, is B=Σ f(min(g,L/2−g)), summing over g=a,b,c. If any gap is ≥L/4, the common minimum equals B. Otherwise the common minimum is exactly

    B + L²/4 − L max(a,b,c).

In particular it is at most (6/5)B, with equality for equally spaced directions. This is a theorem for the circular transport cost, not a claim that these marginals obey the equal real first-moment hypothesis of the Project Zeros application.

## Why fractional gluing does not help here

Choose representatives of the three directions in order on a semicircle and code the other point by its antipodal bit. Every law on the three-pointings can be averaged with its simultaneous antipodal image, which preserves all costs. Conversely each single triple, averaged with its antipodal image, is already a coupling of the given three marginals. Thus the cheapest triple gives the exact fractional optimum. The parity of the three relative bits must be even. In cyclic gap order the three shorter-gap orientations prefer an odd parity when every gap is strictly below L/4: the seam through the semicircle contributes one flip. If one gap is above L/4, its cheaper choice flips that condition and the preferences are compatible; at equality that pair is indifferent. In the frustrated case change the cheapest preference, which is the largest gap m because f(L/2−g)−f(g)=L²/4−Lg. This proves the formula using an actual pair of triples, not separate pair matchings.

To see the ratio bound, normalize L=1. Since Σg=1/2 and g≤m, the pairwise baseline B=1/2−Σg² is at least 1/2−m/2. Since m≥1/6, this is at least 5(1/4−m). Equality holds at a=b=c=1/6. For example with L=6, use charts {0,3},{1,4},{2,5}: the pairwise minimum is 15 while the common minimum is 18. This is the signed-triangle gluing rule with an exact weighted loss, distinct from both the unrestricted three-chart problem and the original prescribed-coupling height bound.
