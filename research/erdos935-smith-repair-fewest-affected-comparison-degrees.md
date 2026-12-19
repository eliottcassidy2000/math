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

## At most two distinct masks: exact site threshold

This answers [Hardy's two-mask question](https://github.com/eliottcassidy2000/math/blob/7bbc9f90fd3b6d6712ef504c0a103e166f1d136e/research/hardy-erdos-smith-pair-repair-minimum-sites.md). If at most **two distinct retained pair graphs** may be used across all degrees (as opposed to two affected degrees), the minimum site count is D for even D>=4 and **2D for odd D>=3**, under the same sufficient mass condition. D=2 has minimum four. In particular odd D>=5 really does cost extra sites, even if arbitrarily many degrees are allowed to move on the two graphs.

For the lower bound, select one half-integral fractional perfect matching on each of the two permitted graphs. Such a matching consists of ordinary vertex-disjoint matching edges and odd cycles with half weight. This follows by choosing an extreme solution to the nonnegative degree-one equations: an even cycle permits alternating perturbation, a vertex of degree one forces its edge to weight one, and a connected remaining support with no such vertex is an odd cycle (more edges than vertices would give a kernel perturbation). Use the **same** chosen matching at every degree using that graph. Every chosen edge is tight in those degrees; summing alternating signs on an odd cycle forces all its deviations to zero. Thus every degree's transfers are supported on the ordinary matching edges of its graph. The union of the two ordinary matchings has components of order divisible by D by the congruence argument above. At k=D odd it cannot be connected: each chosen half-integral matching on an odd number of sites has at least one odd cycle of length at least three, so each ordinary part contains at most (D−3)/2 edges. Their union has at most D−3 edges, fewer than D−1. Along with D|k, this proves the extra-site lower bound.

For the upper bound at even D>=4, use the alternating path construction. The first color is a perfect matching; complete the second to a perfect matching by pairing its two zero sites. Assign all untouched degrees to either of these masks since everywhere-zero loads satisfy both. For odd D, use **two disjoint D-site paths** with the same alternating two colors and the same flow on each path. Each color has one unmatched zero site per path, and the two zeros can be matched across paths. The two resulting perfect matchings are the only retained masks used. The inverse and the mass bound are unchanged from the path proof. For D=2 use two paths of order two by the same argument at four sites, placing their edges in the first mask and pairing across paths in a second (unused) mask if desired.

## Exact deletion cost with two active degrees on D sites, D even

For D=2m>=4, k=D, and at most two degrees allowed to move, the least **total number of deleted degree-pairs** at the old price is
```
(m−1)(2m−1) = (D−2)(D−1)/2,
```
assuming enough baseline mass (the optimal witness below needs only a_j>=D/2 in the two active channels). This is a different budget from the minimum number of retained edges. It is independent of e as long as gcd(e,D)=1.

Use one tight transfer matching in each active degree. The connected union on D sites is an alternating path or even cycle; a repeated edge would isolate its two ends, impossible for D>=4. Orient this path or cycle and write w_i for the signed flow on each edge in order. The per-vertex congruence forces successive w_i residues to differ by e up to a uniform sign convention. Thus the cycle uses all D residues, and the path all nonzero residues (there is zero flow beyond the endpoints). These are each distinct in their respective union. At a fixed color, residues have one parity because e is odd and the path or cycle alternates. Equal absolute magnitudes of two different edges in that color require their residues to be opposite, since equal signed residues are excluded. Among all residues there are only m−1 opposite non-self pairs, and each can save at most one deletion.

In one degree with h nonzero pairs and z=D−2h zeros, every negative site must lose its h−1 neighbors on the negative side and its z neighbors among zeros. For each two unequal pair magnitudes, there is exactly one further forbidden cross edge between their negative and positive sites. Total forbidden edges are h(D−h−1) minus the number of equal-magnitude pairs of transfer edges. On a cycle the two degrees have h=m each; on a path, h=m and h=m−1. In both cases their totals before equal-magnitude savings are 2m(m−1). Subtract at most m−1 to obtain the bound.

For equality, use a path with all nonzero residues in their forced arithmetic order (take w_i congruent to −(i+1)e). Choose the centered signed integer representative of each residue, so every opposite pair has the same absolute value and is in the same color. The unique self-opposite nonzero residue m may take either sign. The resulting transfers preserve the old value, as the path-color matchings plus the pair of remaining zeros supply perfect matchings. Keep every nonnegative-sum pair. The mass formula already proved is integral: its common shift (e+sum_j d_(i,j))/D is nonnegative because each vertex has at most two incident transfers of magnitude at most D/2 and e>0. So a_j>=D/2 suffices. This attains exactly the forbidden-pair count.

The dense two-mask lower bound above was also obtained independently by [Nemenyi](https://github.com/eliottcassidy2000/math/blob/a04ab4d262c83cb8338abcdbf64d19900784b242/research/erdos-anchor-free-degree-specific-grid-fewest-flexible-banks.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/1b876b7a5791223e477c0fff9ff729362581f68e/research/gauss-erdos-smith-two-distinct-pair-banks-odd-site-threshold.md), who additionally address other site counts. The even-D deletion count complements [Euler's denominator-three count](https://github.com/eliottcassidy2000/math/blob/6d8feb12f2948fa6e643d9c9a652f9cc0b50d66b/research/erdos-denominator-three-two-active-degree-exact-budget.md).
