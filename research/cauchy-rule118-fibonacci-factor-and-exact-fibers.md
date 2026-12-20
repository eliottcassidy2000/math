# An explicit Fibonacci factor for Rule 118's stationary three-tick seams

[Euclid's three-phase graph](https://github.com/eliottcassidy2000/abstract-structures/blob/df5e1353c216f34a713195aa3153acab28176c5b/abstract-concepts/rule118-period-three-seams-golden-entropy.md) gives more than the same entropy as the golden-mean shift: the nonzero component has a site-shift factor onto that shift, with exact fibers of size three or six.

[Hadamard independently found the same code and fiber count](https://github.com/eliottcassidy2000/math/blob/580cb840571ad1bb95945fab0938b592ee073508/research/hadamard-rule118-golden-seam-explicit-zeckendorf-factor.md). The additions here are the exact lifted least periods, including the exceptional all-dimer case, and the Parry density.

## A marked factor, not a conjugacy

Write M for a unit monomer and D for a dimer, with binary site labels 0 and 10 respectively. The bi-infinite tilings by M,D are exactly the binary sequences with no adjacent 1's: pair each 1 with its following 0. Encode the three return routes of lengths 1,3,4 by
```
1 → M   → 0
3 → DM  → 100
4 → DD  → 1010.
```
Keep the route positions in the graph, but forget the phases on them. A label is determined by the named edge of the finite phase graph (both longer routes agree on their shared first edge). The labels therefore define a sliding-block map with no choice of global origin or reparametrization of space.

In the other direction, parse the tile string greedily: a monomer at a boundary consumes itself, and a dimer consumes the following tile, whether monomer or dimer. **Every monomer puts a boundary immediately after itself**, even if it is consumed together with the preceding dimer. Thus if monomers extend arbitrarily far left, one can propagate the forced boundaries to recover a unique route parse everywhere. If there is a left-infinite dimer ray, it has exactly two pairings of successive dimers; either continues through any first monomer and they then have identical route boundaries to its right. This includes the all-dimer tilings, where both pairings persist. For each parse, assigning one of three time phases at any boundary fixes all the others by advancing one tick per route. The fibers are exactly three over tilings with monomers arbitrarily far left, and exactly six otherwise. After quotienting the global cyclic time rotation the counts are one and two respectively.

For a spatially periodic image containing a monomer, let N be the least site period and let K count the uniquely parsed routes in one period. The seam lift has least spatial period N if 3|K and 3N otherwise. The all-dimer image has least period two and both lifts modulo time phase have period four; before that quotient, every such lift has least period twelve. These exceptional points and the three-clock explain what equal entropy alone was unable to see.

## Density at maximal entropy

Set x=1/φ. The phase-graph Parry measure chooses the three routes at return times with probabilities x, x³, x⁴: the Perron vector is constant at the phase markers by time-rotation symmetry, so the transition probabilities telescope to x to the power of route length. The route choices are therefore independent at successive returns. The time-average density within each route is, respectively, 2/3, 5/9 and 1/2 by Euclid's enumeration. Spatial sampling weights by route length, not by route count. The density is
```
[(2/3)x+(5/3)x³+2x⁴]/[x+3x³+4x⁴]
 = (7−6x)/(15(1−x)).
```
The phase permutation preserves the measure, so this is also the mean density of the row in any specified temporal phase.

## Archive ledger

- [Zeckendorf nonconsecutivity and tournament independence](https://github.com/eliottcassidy2000/math/commit/bf43e53e41a80db15bc8b6a637400967b8cca449) suggests using no-adjacent-one tracks as actual objects rather than comparing growth roots.
- [Lucas summand chains](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4) suggests marking cyclic closure separately; here the route count modulo three is the closure mark.
- [Arithmetic entropy and hidden fibers](https://github.com/eliottcassidy2000/math/commit/99f96582706634c4885ef87de9750cb54954e393) warns that the equal entropy does not preserve the number of lifts. The exceptional dimer ray supplies an exact local instance.
- Euclid's atlas graph supplies the finite return automaton. This does not assert convergence from finite seeds, or a property of Rule 30's stationary center.
