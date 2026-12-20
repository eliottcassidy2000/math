# Even converse sectors almost never overlap

Combine the [cycle test](https://github.com/eliottcassidy2000/math/blob/c61ce8f43118aea1f09e3c901246f4a327f628ad/research/tournament-switching-converse-cycle-types-and-first-chiral-pair.md), [Hardy's conditional symmetry bound](https://github.com/eliottcassidy2000/math/blob/7248cb129eed49d071832b55a40a7a467612a409/research/hardy-tournament-switching-typical-converse-uniqueness.md) and the [six-cycle correction](https://github.com/eliottcassidy2000/math/blob/b88fac37bfa998a5d84ef4255470854a98cc0320/research/riemann-tournament-converse-burnside-pair-ladder.md). Among self-converse switching-isomorphism classes on 2m vertices, the fraction containing a genuinely self-converse tournament is
```
1/(m+1) * [1 + (4m/(m+1))(m-1)(m-2) 2^(-4m+8)
             + O(m^6 2^(-9m/2))].
```

## Why the two sectors barely mix

A no-singleton converser with cycle valuations all equal to one has an odd power which is a perfect matching involution. Any converser with two fixed points similarly gives a reversing involution of that type; take the least common multiple of the odd parts of its cycle lengths as the exponent. A no-singleton converser of higher valuation cannot genuinely reverse a tournament: on an antipodal edge, a power of even exponent swaps the endpoints, which would require simultaneously preserving and reversing that edge. Conversely, a perfect-matching reversing involution on the switching class can genuinely reverse some representative. Its multiplier has equal switch bits on each matched pair by the antipodal orbit equation; choosing switching potentials on the two endpoints to have that difference gauges the multiplier to zero.

Suppose both reversing involutions a,b exist, with a perfect and b missing two vertices. Superpose their matchings, keeping colors. The alternating path between b's two unmatched vertices has an odd number of edges, thus an even number of vertices. The product ab acts as a single cycle on that path: walking two steps at a time goes down one parity of the path and back along the other. The product is an ordinary stabilizer. By the ordinary cycle test, all its cycles have the same 2-adic valuation. Since the path cycle is even, the product moves all 2m vertices.

Conditional on either one of the involutions, Hardy's uniform bound for a prescribed permutation moving n vertices is 2^(n-n²/16), where n=2m. Summing over at most n! choices preserves 2^(-Omega(n²)). Pass from these reversing incidences to classes: any overlapping class contributes at least 1/n! of its incidences to the two-fixed involution slice, so even this crude conversion retains the quadratic exponent. An exceptional converser of valuation at least two has total Burnside weight of the same negligible order: its even cycles all have length at least four, so the merge deficit t is at least m/2 in the pairing estimate. Consequently the true liftable count, divided by the total, differs from the no-singleton share of the Burnside count by 2^(-Omega(m²)). This is stronger than simply discarding all classes with nontrivial stabilizer.

## Correction

In the no-singleton sector the first relative coefficient is (4/3)m(m-1)(m-2), times 2^(-4m+8). In the two-singleton sector it is (4/3)(m-1)(m-2)(m-3) times the same exponential. The latter sector has m times the leading weight of the former. Taking the ratio subtracts the two coefficients, leaving 4(m-1)(m-2), with the additional mixture factor m/(m+1). The result counts switching classes with at least one genuine lift, not the number of genuine tournament isomorphism classes.
