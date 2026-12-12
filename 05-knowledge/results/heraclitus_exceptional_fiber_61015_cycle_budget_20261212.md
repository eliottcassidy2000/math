# The 6/10/15 exceptional-fiber bank has cycle budget between 15 and 30

**Superseded lower bound.** The exact minimum is 30; see [Ramanujan's sharp proof](https://github.com/eliottcassidy2000/math/commit/784ce3c7bc2e6cf1c461af83f8925f314164e141) and [the complementary-coprime version](https://github.com/eliottcassidy2000/math/blob/2f0414eaa1a88d596070c806b9d716b6537e72a4/05-knowledge/results/heraclitus_exceptional_fiber_complementary_coprime_orbit_budget_20261212.md). The separate 30-cycle construction and the branch-incidence proof below remain valid.

For a connected nodal fiber with rational geometric component normalizations and exact point-degree schedule 6N∪10N∪15N, its dual graph has at least **15** independent cycles. There is a geometrically realizable rail graph with **30**. These bounds refine the [branch-orbit budget](https://github.com/eliottcassidy2000/math/commit/62077d0278296a6f1bf45397868dab110d3a8283); the update above establishes optimality.

## Lower bound

Use the incidence subdivision; prune its trees, and compress degree-two chains to segments between branches, allowing loops and multiple segments. The branch orbit of length a and valence v contributes a(v−2) to 2b−2; every orbit length belongs to the degree schedule. An available n must fix a branch under Frob^(2n) (a fixed segment interior can exchange its two endpoints). The reads at 6 and 10 therefore require *distinct* branch orbits A and B of lengths in {6,12} and {10,20}, respectively.

Suppose b≤14, so total budget is ≤26. Besides the minimum A,B orbit lengths, each additional branch orbit costs at least 6, and every extra valence increment costs the size of its whole orbit. The complete list of multisets of branch sizes is therefore
```
{6,10}, {6,6,10}, {6,10,10}, {12,10}, {6,20}.
```
In the four multisets with at least 22 total vertices all valences are three. In {6,10} a single orbit can have valence four, but neither can have valence five.

Now Frob^15 fixes no branch in this list. The read at 15 requires a fixed segment interior in the core, with Frob^15 swapping its two endpoint branches in the same orbit. The only eligible orbit sizes dividing 30 and not 15 are 6 and 10 in the list. A reversed segment has a unique midpoint, which is a vertex of the incidence subdivision (there are no edge reversals on that graph). Its segment orbit has length dividing 15. The midpoint is fixed by any element stabilizing its segment, so that length itself is available and must be 15. Thus these 15 segments charge 30 incidences to the endpoint orbit. Size 6 would require valence at least five, excluded. Size 10 requires three incidences at each branch. A trivalent size-ten orbit is then isolated from the other branches, impossible.

The last case is a valence-four size-ten orbit in {6,10}. This has one spare incidence per vertex, but connecting it to the size-six orbit requires a segment orbit of length divisible by lcm(6,10)=30: the two different endpoint orbits cannot exchange. Such a connection alone needs at least three incidences at each size-ten branch. This contradiction proves b≥15.

## A 30-cycle rail realization

Start with vertices A_i (i mod 6) and B_j (j mod 10), with Frobenius incrementing both indices. Use 30 connecting segments from A_(k mod 6) to B_(k mod 10), k mod 30. Their two connected components are the two common parity classes: every pair of the same parity is hit once by CRT. Add 15 segments joining B_(k mod 10) to B_((k+5) mod 10), indexed by k mod 15. This is an unordered pair, so it is well-defined mod 15: adding 15 swaps the endpoints. Each such segment crosses the parity classes. The connected multigraph has 45 edges and 16 vertices, so b=45−16+1=30.

Subdivide every segment by its own additional vertex. Its Frobenius orbit has length 30 for a connecting segment and 15 for an antipodal segment. The subdivided graph is bipartite, with rail orbits of degrees 6 and 10 on the first side, 15 and 30 on the second. Realize these as geometric vertical and horizontal P¹ rails in P¹×P¹, keeping only the required incidences by blowing up the other intersections. This is Frobenius-equivariant. Apply the [negative-definite contraction](https://github.com/eliottcassidy2000/math/commit/104e669b9200f66e47548d317ed51078b703243a) to the strict transforms, after further smooth-point blowups if needed. The available degrees are exactly multiples of 6,10,15 (30 adds nothing); any fixed crossing fixes both of its rails because the sides are preserved. Subdivision does not change b. This is local geometry and does not produce a pair of global companions.
