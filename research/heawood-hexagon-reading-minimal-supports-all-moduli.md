# All moduli: which four erasures hide a Heawood reading?

The [real K₈ checker](heawood-hexagon-real-audit-eight-disjoint-fano-systems.md) gives 315 weight-four supports (four-cycles and perfect matchings). The [prime-field audit](heawood-hexagon-binary-and-ternary-reading-distance.md) finds only 84 at 3 and none at 2. Here is the exact lift rule over every ring Z/m, m≥2, for the **values of the hexagon reads**.

| Modulus | Minimum nonzero read weight | Number of minimum supports |
| --- | ---: | ---: |
| 2 | 8 | 21 |
| 3 or 6 | 4 | 84 |
| all others | 4 | 315 |

At weight four the support is always a K₈ four-cycle or perfect matching. Give it its primitive sign pattern (alternating on a cycle, all +1 on a matching). A nonzero scalar times this pattern is obtainable modulo m exactly when it passes the following CRT conditions:
- if 2 divides m, its scalar is even on the 2-primary component;
- if 3 divides m, its scalar is a multiple of 3 on the 3-primary component **only** for the 231 supports that fail the extra ternary check;
- no other restrictions.

These rules describe actual values and not just support counts. In particular, a direction absent at 3 returns modulo 9 as a multiple of 3, without requiring any new hexagon measurement.

## The integral check that stops weight-three ghosts

Let L be the image lattice of the integer flag-to-read map, and S its saturation in Z²⁸. The [Smith calculation](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) gives S/L ≅ (Z/2)^13 ⊕ Z/3. On the K₈ read labels, every integral member of L satisfies
```
A y = t·1,     Σ_e y_e = 4t.
```
The second equation comes from summing the vertex totals and dividing the integer identity by two **before** reduction. It must not be discarded at even modulus. Conversely over Z the first equation already gives the second and characterizes S by the real theorem.

Use these two necessary equations over Z/m. At support size at most four, if t is nonzero every vertex must be covered, so the four edges are a perfect matching and each weight is t. If t is zero, every occupied vertex has at least two edges in the support. The only possible graphs with at most four edges are a triangle and a four-cycle. The triangle needs weights of order two, all equal to c, but the second equation would give 3c=0, forcing c=0. A four-cycle can balance, with the stated alternating pattern. This proves no nonzero support of size below four for any m and classifies its possible shapes without assuming the ring is a field.

## Exact scalar obstruction

The two types have primitive integral representatives w in S. Localize at a prime p; write L_(p)⊆S_(p). At p>3 they agree. At p=2 or 3 the local quotient is an elementary p-group, hence p S_(p)⊆ L_(p). For an integral scalar c considered modulo p^a, the condition for c w to be an actual read is c w∈L_(p)+p^a Z_(p)^28. Since S is saturated and c w and L lie in S, such a difference divisible by p^a must belong to p^a S_(p)⊆L_(p). Thus the condition is exactly c[w]=0 in S_(p)/L_(p), equivalently either [w]=0 there or p divides c. At p=2, no primitive weight-four pattern is in the binary code (distance 8); at p=3 exactly the known 84 patterns are in the ternary code. Reduction to these prime-field tests detects the class because the respective local quotient has exponent p. Combine by CRT.

At m=3 or 6 the only nonzero weight-four components must come from the ternary field, giving 84 supports. For a prime-power factor p^a other than 2 or 3, either p>3 and there is no obstruction, or multiplying w by p^(a−1) realizes every pattern. This yields the remaining cases. The binary m=2 exception uses the [verified binary weight enumerator](heawood-hexagon-binary-and-ternary-reading-distance.md).
