# One erasure makes the marked-digit optimum a nesting problem

The [fault-free mixed-digit classification](https://github.com/eliottcassidy2000/math/blob/a32eda3d7afe3bddfe01039f990779e71c64b0e6/research/gilbreath-uniform-marked-exact-mixed-precision-budget.md) can attain the separate digit-tier minima simultaneously. With one erased interval, that can fail even with just two Lucas charges.

Take depth n=2^k−1, k≥3, with V=n+2 prefix addresses. Reports are distinct contiguous seed intervals, each with a chosen binary precision. A single erasure deletes all digits of its report. Any strict comparison signs may be supplied, and one fixed report bank must recover the apex mod 2^h in every sector. For h≥2 the exact minimum digit cost is
```
min(h V, (h−1)(V+1)+3).
```
For example depth 63 modulo 8 costs **135 bits**. At h=V−2 the two constructions tie; above it, reading a single cycle at full precision is cheaper. At h=1 the optimum is three bits.

## Layer conditions after an erasure

Let G_j contain edges read at at least j bits. After any single edge deletion, the all-depth marked-fold conditions say:
* for j≤h−2, the graph must remain connected;
* for j=h−1, each parity class must lie in one component (the two classes may share a component);
* for j=h, the two Lucas-charged addresses, 0 and n+1, must remain connected.

These are just the exact fault-free mixed-digit conditions applied to each surviving menu after the location is given. The last condition makes sense here because (1+X)^(n+1)=1+X^(n+1) over F_2. A read of b bits contributes one edge in every G_j, j≤b; all edge sets must therefore nest.

## Constructions

Read a spanning cycle at full precision, for hV bits. Or put the two charged addresses and one other prefix address on a triangle, and make a second cycle through all remaining vertices and one shared triangle vertex. Both cycles have length at least three. Their union has V+1 edges and no bridges. Read all its edges at h−1 bits and upgrade the three triangle edges by one. This costs (h−1)(V+1)+3 and meets every tier. For h=1 use only the triangle.

## Lower bound, including the nesting penalty

Two edge-disjoint paths between the charged endpoints require at least three distinct edges, so |E(G_h)|≥3. Both parity classes have at least four vertices; a vertex of degree less than two in G_(h−1) would be isolated by at most one erasure and split its parity class. Thus |E(G_(h−1))|≥V.

If the middle tier has at least V+1 edges, all lower tiers do too, giving (h−1)(V+1)+3. If it has exactly V, its degree is two everywhere and it is a union of cycles. Each parity class has to be contained in one cycle, so either it is a full spanning cycle or there are exactly two parity cycles. In the former case the top tier must contain the whole cycle: after losing an edge it still needs a path between the charged endpoints, so it must contain both cycle arcs. This costs hV. In the latter case the top tier contains the entire even cycle, of size A=(V+1)/2≥5. Every lower tier needs at least two additional cross-parity edges to survive any one erasure. The cost is at least
```
(h−2)(V+2)+V+A,
```
which exceeds (h−1)(V+1)+3 since their difference is h+A−6≥1. This proves the minimum and explains why adding independent tier minima would underprice the optimum.

This is a uniform robust readout theorem for supplied integer folds. It does not estimate the wall on consecutive primes.
