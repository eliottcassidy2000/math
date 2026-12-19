# Cycle compression for a named pair-petal bank

This extends [the separate star and matching tests](euler-ramsey-pair-petal-negative-coloring-compression.md). Under the random q-color negative test, condition on a clique core with c distinct colors and let r=q−c. Label the extra pairs by their graph F. Replacing all pair witnesses by the core adds conditional error equal to the probability that every edge of F fails to receive two distinct available colors.

If U is the subset of vertices receiving an available color, independently with probability r/q, the exact failure probability is
```
 E[r^(−|U|+c(F[U]))],
```
for r≥1, where c(F[U]) denotes the number of connected components of the induced graph. Indeed each component has to be monochromatic. This keeps shared vertices rather than pretending the pair tests are independent.

## Sharp rate at degree two

Put a=(q−r)/q, b=1/q. Merge all unavailable colors into state 0. Form a symmetric matrix B with B00=a, B0i=Bi0=√(ab), Bii=b for i≥1, and all other entries zero. A j-cycle has failure Z_j=tr(B^j); an m-edge path has failure uᵀB^m u for the unit vector u=(√a,√b,…,√b). These follow by multiplying state weights around a cycle or along a path. The spectrum is b with multiplicity r−1 and two remaining eigenvalues of [[a,√(rab)],[√(rab),b]].

For any simple graph F of degree at most two and m edges, its failure probability is at most
```
 ρ^m, where ρ=max(Z_3^(1/3), Z_4^(1/4)).
```
Paths are bounded using the operator norm, which is ≤Z_4^(1/4). For j≥4 the absolute eigenvalue ℓ^j norm is bounded by its ℓ^4 norm, and absolute values only increase an odd trace. Triangles contribute their exact rate. Multiply across independent components. This rate is sharp by taking disjoint copies of the winning component. Both winners occur: for (q,r)=(3,2) the triangle wins with Z_3=15/27 and Z_4=35/81; for (10,9) the square wins with Z_3=64/1000 and Z_4=280/10000.

At q=10 with a one-vertex core, a single square thus compresses at error 0.028. Neither available two-edge star nor two-edge matching meets a 0.03 budget: their actual errors are 0.036 (including the center's distinct-color test) and 0.0784. The example shows what the cycle bookkeeping adds to the earlier cutoff. It prices one local approximation move and makes no claim about the mission's unrestricted circuits.
