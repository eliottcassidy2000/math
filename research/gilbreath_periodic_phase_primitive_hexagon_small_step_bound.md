# Primitive shifted hexagons sharpen the small-step phase bound

In the mixed q-periodic nonzero-flat class, retain [Lagrange's notation and turn decomposition](https://github.com/eliottcassidy2000/math/blob/b45e19d4d3587cbaeac501eff0cac04d48dcbd5e/research/gilbreath-periodic-phase-projective-turn-bound.md). Let n=q−1−floor(t/q) be the width of the zero-block interval, and D the least absolute integer representative of either straight increment ±(2C)^(-1). **If D≤n**, then
```
q ≤ (3/2 + 9/π²) n² + O(n log(2n)).
```
Thus this case saves (0.64396…+o(1))q^(3/2) input primes from q², rather than q^(3/2)/√3. If D>n there are no straight triples; the cited projective bound still gives q≤3n²+O(n), not the improved constant. This division is part of the result.

## Keep the hexagon after passing to projective directions

Normalize signs by reflection to s=D. For turning triples, the phase is determined by the projective direction of (D−a,D−b). Feasible increments satisfy |a|,|b|,|a+b|≤n. Thus the nonzero direction vectors lie in the translated hexagon H+(D,D), where H has area 3n². Assume 2n<q, since otherwise the bound is automatic. Dividing both vector coordinates by their positive gcd does not change the phase: this gcd is at most 2n and is a unit mod q. The primitive vector therefore lies in
```
K = conv({(0,0)} ∪ (H+(D,D))).
```
Neither filling the enclosing square nor counting both signs of a primitive direction is necessary.

If D≤5 is bounded, K and −K differ from H by only O(n) area. Count primitive points in their symmetric union and divide by two. This is at most (9/π²)n²+O(n log(2n)) turn directions. If 6≤D≤n, count K alone, without dividing by two. The only face of the translated hexagon visible from the origin is x+y=2D−n, and then only if D>n/2. Its added triangle has area n(2D−n)/2≤n²/2. Consequently the primitive count is at most (21/π²)n²+O(n log(2n)), uniformly.

The lattice estimate used here is elementary. For these polygons of bounded edge count and perimeter O(n), the lattice count in a dilation by 1/a differs from area/a² by O(n/a+1) by covering the boundary with unit boxes. Möbius inversion on the coordinate gcd, omitting the origin, gives density Σ μ(a)/a²=6/π² and error O(n log(2n)). The same applies to the union of the two polygons.

## Pay for the straight pieces separately

The cited reflected-entry bound for straights is (3n²+5n)/(2D). Combining with the primitive count in the bounded-D range gives the stated coefficient 9/π²+3/2 (the largest case is D=1). For 6≤D≤n the coefficient is at most 21/π²+1/4, strictly smaller. At least q−5 legal triples exist overall. Invert the resulting inequality in t<q²−qn.

This improvement isolates the case in which straight pieces actually can occur. The outstanding obstacle is to force collisions of modular projective directions for a translation by D>n, when the gcd reduction is no longer controlled by a small translated hexagon. Neither case bounds nonperiodic signs.
