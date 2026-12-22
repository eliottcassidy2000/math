# A sharp full-distance horizon for reflection-symmetric overlap lengths

Generalize [the length-2-to-d+1 noisy overlap threshold](https://github.com/eliottcassidy2000/math/blob/3cecf7f8a2abd952a3337a84f03ba9a177d48af4/research/fermat-gilbreath-overlap-cut-distance-prism-horizon.md). Let S be any finite set of positive overlap lengths, a=min S, b=max S, d=|S|. Assume gcd(S)=1 and **a+b-s belongs to S whenever s belongs to S**. The first tape length whose whole interval bank has Hamming distance d is exactly
```
L=a+b-1.
```
The distance remains d at all subsequent lengths. In particular all d consecutive lengths a,...,a+d-1 reach distance d first at 2a+d-2, not just a=2. Skipping lengths is allowed provided the set stays reflection-symmetric: S={4,6,8,10,12} is disconnected (gcd 2), but S={4,5,11,12} has distance four first at 15.

## Endpoint obstruction and cyclic equality

In the prefix-height graph, rows are edges of allowed length, and distance is edge connectivity by thresholding a nonconstant difference of prefix-height potentials. For L<a+b-1 look at prefix vertex i=min(a-1,L). There is no neighbor to its left, and its rightmost possible neighbor is at distance <b. Thus its degree is at most d-1. (For the nonempty tape, there are at least two vertices.) The obstruction applies even without reflection symmetry.

At L=a+b-1, put n=a+b. An edge of length s is also a cyclic jump of length -s when traversed backward; the reflection condition means wraparound jumps keep an allowed physical length. Thus the graph is precisely the simple Cayley graph of Z/n on jump set S. It is connected by gcd(S)=1, vertex-transitive, and d-regular. Its edge connectivity is d, as the following elementary atom argument shows.

Suppose the minimum cut has size lambda and choose a nonempty side A of minimum cardinality among all minimum cuts, so |A|<=n/2. Translates are again such sides. Two overlapping distinct translates have proper union and smaller nonempty intersection, so cut submodularity would make their intersection another minimum cut, a contradiction. The translates partition the graph. The translates that meet A are exactly its stabilizers; in a Cayley graph this makes A a coset of a subgroup (translate to contain zero, then every a in A stabilizes it). Therefore every vertex of A has the same positive external degree k, and lambda=|A| k. Simple internal degree is at most |A|-1, so if |A|<=d then lambda>=|A|(d-|A|+1)>=d. If |A|>d then lambda>=|A|>d. Singleton cuts give the matching upper bound. This is the Cayley case of the classical regular vertex-transitive edge-connectivity theorem.

At every subsequent length the newly appended vertex joins d previous vertices. Any proper cut either already splits the old graph, costing at least d, or cuts it off from the new vertex, also costing d. The end vertex of each tape has degree at most d, so no larger distance is possible. For gcd >1 at and above the cyclic horizon the same argument applies separately on each residue component; there is no full-tape recovery without anchoring those components.

## Three archive connections

- [Saturated-outer cycle spectrum](../05-knowledge/results/shannon_saturated_outer_cycle_spectrum_and_gap_mixture_20261210.md) motivates identifying the exact cyclic rung, then treating subsequent attachments separately.
- [Ternary voltage Pfaffian](../05-knowledge/results/lovasz_ternary_voltage_pfaffian_fourier_and_orientation_obstruction_20261210.md) suggests checking whether the generating set survives the physical orientation change at a periodic cut.
- [Primitive permutation banks in the marked Moore grid](../05-knowledge/results/moore_marked_grid_primitive_permutation_bank_20261210.md) suggests looking for a forced block system. Here minimum-cut translates are literally cosets, which makes connectivity rigid.

This is recovery in the unrestricted interval-sum model, not a verification of the needed sums for arbitrary prime windows.
