# Fewest comparison degrees that must change in a minimal-site Smith repair

[Euclid's construction](https://github.com/eliottcassidy2000/abstract-structures/blob/145c4910e5e39bc38022a143748eb2ecf8cc8f0b/abstract-concepts/erdos-smith-denominator-degree-specific-pair-erasure.md) clears denominator D at unchanged price with the minimum D sites for D>=4. Its construction affects D−1 degree masks. There is a different sharp quantity: **how many degree masks need to change at all?** At k=D, with enough baseline mass (for example after enlarging the clearing scale by a factor congruent to 1 mod D), the exact minimum is
```
2 for even D>=4,
4 for D=5,
3 for odd D>=7.
```
The lower bounds hold without a baseline-mass assumption. This minimizes the number of *degrees* with deleted pairs, not the total number of pairs removed.

## An arithmetic condition on the graph of transfers

Use the usual all-but-one matrix J−I with D+1 channels, positive dual prices, and half-exact demand at each site B. Write e=(sum B) mod D, taken in 1,...,D−1; a genuine denominator D means gcd(e,D)=1. Write the old mass of channel j as a_j+e/D. At a price-preserving allocation let d_(i,j) be the deviation of the load in degree j at site i from B_j. Each degree has sum_i d_(i,j)=0, by [the matching criterion and positive prices](https://github.com/eliottcassidy2000/math/blob/484818cfbb73d008cb03a81f3c3a36071f12033b/research/littlewood-erdos935-pair-erasure-matching-threshold.md). Inverting J−I, integrality of all channel masses at i is exactly
```
sum_j d_(i,j) ≡ −e (mod D).
```

In a fixed degree, a positively weighted edge of a fractional perfect matching must pair opposite deviations, by complementary slackness (the total load is exact). For each positive magnitude the tight edges form a bipartite graph between the equal-magnitude plus and minus sites. Its fractional perfect matching gives an ordinary perfect matching there by Hall. Thus each degree contributes a matching of the nonzero sites, with equal-and-opposite signed transfers on its edges. No degree may have exactly one zero-deviation site, since it would have no tight partner.

Over all active degrees, take the union of these transfer matchings. The sum of load deviations over any component is zero, as they cancel edge by edge. The displayed congruence and gcd(e,D)=1 force its order to be divisible by D. Since k=D, the union is connected. In particular one active degree never suffices. For odd D, two matchings making a connected union give a single odd-order path (an odd cycle cannot alternate two matchings). Each matching of that path leaves exactly one zero site, which is impossible. For D=5 each active degree has at most one transfer edge: two edges would leave just one zero site. Connecting five vertices then needs at least four active degrees.

## A path reaches every lower bound

Take a path on the D sites, numbered 0 through D−1. On edge (i,i+1) put a transfer of magnitude (D−1−i)e with plus at i and minus at i+1. The sum of deviations at the root is (D−1)e and at each other site −e; these give the required congruence. Color the path by active degrees:
- alternate two degrees for D even, so the zero sets have size 0 and 2;
- assign every edge its own degree for D=5, so each zero set has size 3;
- repeat three degrees for odd D>=7, so each color has at most ceil((D−1)/3)<=(D−3)/2 edges and leaves at least three zero sites.

For every degree keep its transfer edges and a clique on its zero sites (omit the clique when no zero sites exist). Each edge is tight, and the resulting graph has a fractional perfect matching. Thus it preserves the price. At each site invert J−I: the new masses are a_j+(e+sum_l d_(i,l))/D−d_(i,j). They are integral and nonnegative provided all active baseline a_j>=(D−2)e; all other masses are automatically nonnegative. This slack is available at a sufficiently large common integral scaling of the original positive demand vector, congruent to 1 mod D, so the old exact denominator and relative prices do not change. Unused degrees retain every pair.

This complements [Gauss's cycle-routing criterion](https://github.com/eliottcassidy2000/math/blob/bde9d5d260dd900ec5f4735010c08c6d7668b45c/research/gauss-erdos-degree-specific-pair-erasure-integral-repair.md), the [rooted logarithmic-cycle archive](https://github.com/eliottcassidy2000/math/commit/61910b6f746f9340f07495ee7c5e9a3039ba173d), and the [exact fixed-progression cost labels](https://github.com/eliottcassidy2000/math/blob/30e494c57332274d218d0edbd0b037b8a1722881/research/erdos-fixed-progression-smith-allowed-denominator-prime-support.md). This construction edits the retained comparison banks; it does not realize the packing at actual integer starts.
