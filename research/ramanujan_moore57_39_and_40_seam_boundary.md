# Balanced Moore-57 mixing needs 40 seams; all-affected needs 41

This is conditional on degree 57, not an existence claim. Adopt the notation and trace constraints of the [39-seam support-spectrum floor](https://github.com/eliottcassidy2000/math/blob/df51beaaf69638d0a542bbaa258350e6674f3f05/research/ramanujan_moore57_balanced_mixing_floor_thirty_nine.md). Write F for the mixed support, M for its size, B for its adjacency, t for the affected count, and D_i=min(x_i,1−x_i) for the distances of the compressed projector's eigenvalues from the integers.

## With a clean branch, M≤39 is impossible

The clean census gives t≥30 in this range: t≤28 would have minimum affected degree four, hence t≤19 and the [clean compression trace veto](https://github.com/eliottcassidy2000/math/blob/8bf2dee9e4feaf5d5100c1db35ca3f35dae36437/research/moore57-clean-half-fiber-floor-thirty-five.md) applies. The same source records the 44-edge floor at t=29. Every affected vertex has degree at least two. Work on the induced graph of these t vertices. Its squared-adjacency row at v has sum at most 2M−2t+2+deg(v), by charging degree two to nonneighbors outside the closed neighborhood. Subtract the row of B, not the maximum degree:
```
(B²−B)1 ≤ (2M−2t+2)1 ≤ 20·1.
```
Multiply by a nonzero nonnegative left Perron vector of B; it gives ρ²−ρ≤20, hence ρ≤5. No sign assumption on the entries of B²−B is needed. This forces every D_i<2/15, since 225(2/15)(13/15)=26>25. Therefore tr(A−A²)>(13/15)(2/5)=78/225, contrary to M≤39.

## With every branch affected, M=40 is impossible

Now M=40 and t=57. The row sum of B² at v is 24 minus the sum of deg(w)−1 over vertices w outside the closed neighborhood of v. The exact cutoff from 2M/225 is: one needs some D_i≥1/9, since otherwise Σ D_i(1−D_i)>(8/9)(2/5)=80/225. Thus ρ²≥225(1/9)(8/9)=200/9>22. Some B² row sum is therefore at least 23, and all but at most one degree-excess unit lies in that vertex's closed neighborhood. Its component has at most 25 vertices (total excess is 23 and a connected component with m edges and n vertices has 2m−n≥n−2); the other components of positive excess together have at most three vertices. Thus at least 29 vertices are in isolated mixed pairs.

Use the unscaled leakage matrix G=225L*L. As ρ²≤24 and (1/8)(7/8)>24/225, every D_i<1/8. This first yields tr G≥315/4=78.75. At an isolated-pair vertex the Gram column has only a diagonal entry, because there is no other vertex with the same mixed neighbor. Each such eigenvalue γ≤1, and the total of these eigenvalues is at least 29−5/4: each non-isolated vertex contributes at most its degree to tr G, and the degrees sum to 80. On these isolated coordinates D_i≤2/225 and D_i≥γ/225, by γ/225=D_i(1−D_i). Consequently the exact identity
```
tr G = 225*(7/8)*Σ D_i + 225*Σ D_i*(1/8−D_i)
```
gives tr G≥315/4+(29−5/4)*(1/8−2/225)>80, contradiction. The trace on the isolated pairs cannot be spent at the large component's most efficient rounding distance. This curvature correction is what the uniform operator-norm bound alone misses at 40.

The isolated-pair coordinates are structural, not a saturation assumption; the [local primitive exchange planes](https://github.com/eliottcassidy2000/math/blob/c2554c9d43f828d655cfcff16f7339de5a389f2f/research/moore57-isolated-pair-primitive-2-and-7-adic-directions.md) retain additional information about an individual pair.
