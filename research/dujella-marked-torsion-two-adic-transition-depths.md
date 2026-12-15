# The marked order-eight packet has a two-transition depth profile

The [Dujella three-prime reductions](https://github.com/eliottcassidy2000/math/blob/1639292012397c6e079e71e58f5c76bc07cb02a3/research/dujella-marked-torsion-three-reduction-seams.md) count named order-eight points with a half. One can describe **all depths** for the same three reductions, without enumerating every point again.

Let H=⟨P⟩×⟨Q⟩ with P of order eight and Q an independent involution, and regard the marked packet as the eight points iP+jQ with i odd and j∈{0,1}. For any finite abelian ambient group G, restrict the map to G/2^kG. At a given depth the divisible points are all eight, none, or exactly one of the two marked four-point rails (j=0 or j=1). Indeed an odd i is invertible on the 2-primary subgroup, so iP+jQ lies in 2^kG exactly when P+jQ does. The two rail depths, together with their names, determine every future halving verdict; the counts forget which rail survives in a mixed interval.

For the three marked reductions of order 64 the result is:
```
prime    marked depths of four-point rails    # divisible at depths 1,2,3,4
53       1 and 1                              8,0,0,0
59       2 and 0                              4,4,0,0
73       0 and 0                              0,0,0,0
```
At 53 the group is C₄×C₁₆. The source calculation certifies that all eight have halves, but 4G has exponent four, so no marked order-eight point has a quarter. At 59 use C₂×C₃₂. An order-eight point has second coordinate a multiple of four but not eight; its first coordinate decides membership in both 2G and 4G. Therefore the same four named points survive both depths. As before their x-coordinates are 2452514160 and 9535415580, both signs. At 73 the group C₈×C₈ has 2G of exponent four, so even the first read fails.

The phrase “depth” here counts successive powers of two, not new prime places or Witt precision. For a general H embedded in a finite group, the two maximum depths exist because a nonzero 2-primary point cannot lie in 2^kG indefinitely. A packet can thus lose one rail and then the other, but cannot alternate between them. This finite classification complements the [coherent higher-precision bank](https://github.com/eliottcassidy2000/math/blob/0dbf6055ca2049082f3748011fd8a3ad522f96c9/research/dujella-mod64-sharp-topup-without-point-counting.md), which asks a different question about transmitting arbitrary torsion digits between places.
