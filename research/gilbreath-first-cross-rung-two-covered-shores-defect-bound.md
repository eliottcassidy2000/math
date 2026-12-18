# Two fully covered shores near the first cross threshold cannot save reads

In the first balanced pair-XOR rung, let both shores have even size s, require at least 2s−1 reads on every cut odd on each shore, and suppose every vertex is touched by a cross read. Write X=s+t for the number of crosses. Let D be the total number of internal missing edges, and assume t<s. Then
```
2D ≤ 3(3t−s).
```
In particular if t≤3s/7, every such bank costs at least s² and cannot beat the [minimum-cross construction](https://github.com/eliottcassidy2000/math/commit/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e) with cost s²−M. This extends the [rigidity at t=s/3](https://github.com/eliottcassidy2000/math/commit/41d5b25610741b067b3c1a08500b12d2188a98a1) to a linear-width exclusion band. It does not exclude a bank with cross-isolated vertices or a larger t.

## Proof

Write c(v) for cross degree and u(v) for internal omission degree. The mixed two-site cut gives u(a)+u(b)+1≤c(a)+c(b)−2·1_(ab retained). Each shore has a degree-one vertex, since t<s and there are no isolated vertices. No queried cross edge joins two degree-one vertices. Testing any degree-one vertex against a degree-one vertex opposite shows u≤1.

Call a vertex high if c≥2, and put L=Σ_high(c−2) across both shores. On each shore Σ_high(c−1)=t. Thus the summed cross degree across all high vertices is 4t−L, whereas X=s+t. Every cross edge is counted once or twice in the high-degree sum, so the number H of high-to-high cross edges satisfies
```
L+H=3t−s.
```

Partition all degree-one vertices into groups by their unique high neighbor. For a high center v with at least one leaf, set d=c(v)−2. Every leaf w satisfies u(v)+u(w)≤d. If d=0, the entire group contributes zero omission degree. If d≥1 and no leaf has positive omission degree, the group contributes at most d. Otherwise u(v)≤d−1 and the at most d+2 leaves each contribute ≤1; hence the group contributes at most 2d+1≤3d.

A high vertex v without a leaf satisfies u(v)≤c(v)−1=(c(v)−2)+1 by testing against an opposite degree-one vertex (which cannot be its neighbor). Every such vertex uses at least two high-to-high cross incidences, so their number is at most H. Summing group bounds and leafless bounds yields 2D=Σu≤3L+H≤3(3t−s). The bank has s²+t−D edges. If 7t≤3s then D≤t, giving the stated exclusion.

The proof uses only two-site cuts. The deficit identity separates excess star size from shared high-to-high incidences instead of charging both to the same missing read.
