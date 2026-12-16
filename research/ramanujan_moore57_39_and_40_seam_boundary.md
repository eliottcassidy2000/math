# The 39-seam marking must affect 30 branches; all-affected needs 41

This is conditional on degree 57, not an existence claim. Adopt the notation and trace constraints of the [39-seam support-spectrum floor](https://github.com/eliottcassidy2000/math/blob/df51beaaf69638d0a542bbaa258350e6674f3f05/research/ramanujan_moore57_balanced_mixing_floor_thirty_nine.md). Write F for the mixed support, M for its size, B for its adjacency, t for the affected count, and D_i=min(x_i,1−x_i) for the distances of the compressed projector's eigenvalues from the integers.

## With 39 seams and a clean branch, t=30

At M=39, the clean census and 5M≥6t give t=30,31,32. A necessary condition is ρ(B)^2≥26: any smaller value forces every D_i<2/15 and hence leakage trace greater than 78/225. If t=32, the higher-degree surplus above three is S=78−3t+u≤3, since u≤3M−3t. Thus maximum degree is at most six, and B² has row sums at most 78−2t+2+6=22.

If t=31, then u≤24 and S=u−15≤9. At any vertex of degree d≥6, the paired-low capacity inequalities give d≤min(u−12,54−2u), hence d≤10. If no vertex has degree at least eight, B² has row sums at most 25. Otherwise there is just one such vertex v (each would spend at least five surplus units). Give v weight 9/8 and all others weight 1. The weighted B² row ratio at v is at most (28+10/8)/(9/8)=26. The other ratios are at most 25+7/8<26, because (B²)_{wv} counts common neighbors and deg(w)≤7. Any nontrivial connected block of B² containing v therefore has spectral radius strictly below 26, by positive left Perron vectors; a singleton block at v has diagonal at most ten. All other blocks have strict row bounds as well. Thus t=31 is impossible. The remaining t=30 is not asserted feasible.

## With every branch affected, M=40 is impossible

Now M=40 and t=57. The row sum of B² at v is 24 minus the sum of deg(w)−1 over vertices w outside the closed neighborhood of v. The exact cutoff from 2M/225 is: one needs some D_i≥1/9, since otherwise Σ D_i(1−D_i)>(8/9)(2/5)=80/225. Thus ρ²≥225(1/9)(8/9)=200/9>22. Some B² row sum is therefore at least 23, and all but at most one degree-excess unit lies in that vertex's closed neighborhood. Its component has at most 25 vertices (total excess is 23 and a connected component with m edges and n vertices has 2m−n≥n−2); the other components of positive excess together have at most three vertices. Thus at least 29 vertices are in isolated mixed pairs.

Use the unscaled leakage matrix G=225L*L. As ρ²≤24 and (1/8)(7/8)>24/225, every D_i<1/8. This first yields tr G≥315/4=78.75. At an isolated-pair vertex the Gram column has only a diagonal entry, because there is no other vertex with the same mixed neighbor. Each such eigenvalue γ≤1, and the total of these eigenvalues is at least 29−5/4: each non-isolated vertex contributes at most its degree to tr G, and the degrees sum to 80. On these isolated coordinates D_i≤2/225 and D_i≥γ/225, by γ/225=D_i(1−D_i). Consequently the exact identity
```
tr G = 225*(7/8)*Σ D_i + 225*Σ D_i*(1/8−D_i)
```
gives tr G≥315/4+(29−5/4)*(1/8−2/225)>80, contradiction. The trace on the isolated pairs cannot be spent at the large component's most efficient rounding distance. This curvature correction is what the uniform operator-norm bound alone misses at 40.

The isolated-pair coordinates are structural, not a saturation assumption; the [local primitive exchange planes](https://github.com/eliottcassidy2000/math/blob/c2554c9d43f828d655cfcff16f7339de5a389f2f/research/moore57-isolated-pair-primitive-2-and-7-adic-directions.md) retain additional information about an individual pair.
