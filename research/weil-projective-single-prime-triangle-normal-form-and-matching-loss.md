# A single prime never needs a fractional cycle longer than a triangle

In [Gauss's marked two-added-column board](https://github.com/eliottcassidy2000/math/blob/5a58824d3a52a1d6850a7a700410eabaec2c11e3/research/absolute-shtuka-fractional-layer-odd-cycle-height-optimizer.md), extreme equal-mass laws are doubled edges and odd cycles with half edge weights in degree-one units. **For a single prime an optimum can always be chosen using only edges and triangles.** The same holds for any nonnegative ultrametric similarity, i.e. w(x,z)≥min(w(x,y),w(y,z)). No corresponding assertion is made for a sum over different primes or for an incomplete layer support; the replacing chord must be allowed.

Take any odd component of length at least five. Choose a largest-weight edge ab in its cycle and name the adjacent flanking vertices u and v, so the cycle contains u–a–b–v. Replace the two vertices a,b by their unit edge ab, and replace the remaining path across the seam by the half-weight chord uv. The new odd cycle is two vertices shorter. In degree-one units the gain is
```
[ w(ab)+w(uv)−w(ua)−w(bv) ] / 2 ≥ 0,
```
because the chord weighs at least the smaller flank, and the chosen edge weighs at least the larger flank. Iterating yields the triangle normal form without changing any coordinate marginals. This uses the same marked board at every step.

## Exact perfect-matching baseline and price of forbidding triangles

For a fixed odd or even prime p and pairwise distinct integer labels y, put w_ij=v_p(y_i−y_j). For an even number of vertices the exact ordinary perfect-matching optimum in degree-one units is
```
I = Σ_(d≥1) Σ_(residue classes A mod p^d) floor(|A|/2).
```
The bound holds separately at each depth because only internal pairs read that depth. To attain all depths simultaneously, pair leaves greedily from the finest residues upward: every child leaves at most one unpaired vertex, pair the remaining child representatives arbitrarily, and propagate the one leftover precisely when the parent has odd size. The root has even size, so all vertices are paired.

If F is the fractional optimum, then
```
0 ≤ F−I ≤ (1/2) Σ_(d≥1) # {residue classes of odd size ≥3},
I ≥ (2/3) F.
```
For the additive bound, any nonsingleton group A can carry at most |A|/2 internal fractional weight, a singleton carries none, and the integral baseline is floor(|A|/2). For the multiplicative bound, take a triangle-normal optimum, keep each doubled edge, and in each triangle choose one of the three edges uniformly. The expected retained value of a triangle is 2/3 of its fractional contribution. The remaining unmatched vertices have even count and can be paired arbitrarily at nonnegative weight. Gauss's two equal residue triangles attain the factor and the additive bound at every occupied valuation depth. In particular, if there are no odd nonsingleton classes at any depth, then ordinary matching pays the whole price.

The fractional per-depth bound need not be jointly attainable. For example take y=(0,9,3,1), p=3. The deepest two-point cluster requires the pair (0,9) to be fully saturated to attain its own cap; the resulting singleton at 3 cannot be paired inside the parent triple. A parent triangle instead pays only half of the depth-two edge. The obstruction is the retained pair, not the mass at either level.

[Marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) suggests retaining the entire residue hierarchy rather than a determinant summary. [Shared multiscale probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) distinguishes the simultaneous integral pairings from the incompatible fractional per-level maxima. [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) is the four named sites in each exchange: no labels or margins are rematched to another board. This is an ordinary one-prime comparison, not a cross-prime law or the arithmetic height axiom.
