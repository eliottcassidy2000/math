# Optimal Fermat degree for prescribing sparse saturation torsion

The [partite-complex criterion](https://github.com/eliottcassidy2000/math/blob/cc937edfcc128d2ee79b571f3e5b3b3a3776b445/research/littlewood-fermat-sparse-saturation-partite-complex-torsion.md) translates sparse same-matching plane saturation on a complex Fermat fourfold to H₁ torsion of its unmarked partite board. For **every finite abelian group B**, there is a board with saturation quotient exactly B. Moreover, the *least possible Fermat degree* is
```
Θ(sqrt(1+log |B|))
```
with absolute constants. This is the fourfold and single-coordinate-matching setting, not a claim about the pinned endpoint or a Hodge class outside the marked span.

## Lower bound

The triangle boundary has 3d² rows (one for each allowed pair of alphabet labels), and each column has Euclidean norm √3. For rank r, the product of the nonzero Smith invariants divides every nonzero r×r minor. Hadamard gives |B|≤3^(r/2)≤3^(3d²/2). For B trivial use the standing d≥3 convention.

## A bounded-degree binary presentation

For a cyclic factor C_m, m≥2, read the bits of m from most to least significant and call their length L. Make a path of L sites. At site i attach two triangular loops x_i,y_i to its path vertex, with the other loop vertices private. Put x₀=y₀, and for i≥1 impose
```
y_i=y_(i−1),     x_i=2x_(i−1)+b_i y_(i−1)
```
where b_i is the next binary digit after the leading 1. Finally impose x_(L−1)=0. These relations are about abelianized loops. To realize them by actual attaching maps, take the corresponding short words in the loops, use the intervening path edge to visit the previous site and return, and choose signed loop directions for the coefficients. Every word is a closed edge walk of uniformly bounded length. Each site is used by uniformly many words, only at that site and the next one.

For an explicit simplicial realization, for each relator use a new polygon with vertices s_i mapping by the walk to graph vertices f_i. Add cylinder triangles {s_i,s_(i+1),f_(i+1)} and {s_i,f_i,f_(i+1)}, then cap the new polygon by a cone with its own vertex. Each edge of the walk is nondegenerate, so this is the standard triangulated mapping cylinder capped on the source. The added vertices are private to that relator. The capped cylinders attach disks along the relator walks and yield the asserted H₁ presentation. Successive elimination gives x_(L−1)=m y₀ and no remaining free generators. Thus the result has H₁=C_m, O(L) simplices, and uniformly bounded vertex degree. For several cyclic factors take a disjoint union. Barycentric subdivision gives vertex parts by original face dimension and still has bounded degree and O(1+log |B|) simplices.

## Pack the edges, not the vertices

In a bounded-degree tripartite complex with N edges, first assign a constant number of preliminary colors within each part, separating any two vertices in that part that share a neighbor. A greedy coloring works since the corresponding conflict graph has bounded degree. Then independently assign every vertex a shade from {1,…,s}. The final label is (preliminary color,shade) within its part. Edges sharing a vertex can never coincide in their label pair. For two disjoint edges on the same two parts, their joint label collision has probability at most s⁻²; its event involves four vertices. With bounded degree, each vertex occurs in O(N) collision events, so the dependency degree is O(N). The symmetric Lovász local lemma gives choices avoiding every collision for s=O(√(N+1)). The constants depend only on the bounded degree already fixed above.

Use these final labels as Fermat phases, padding to equal alphabet sizes. Leave unmarked exactly the images of the triangles. Injectivity on edges ensures injectivity on triangles; moreover every triangle boundary has exactly the old three coordinates, now under a common injection of edge labels. Thus the entire signed triangle boundary matrix is unchanged after permuting rows and adding zero rows for the unused edges of the complete tripartite skeleton. This is stronger than requiring a topological embedding: vertices may merge freely as long as **edges do not**. The nonzero Smith factors, hence all H₁ torsion, are unchanged. The criterion gives the desired B in degree O(√(1+log |B|)), matching the lower bound.

This is a different realization result from the [coefficient-order Picard quotients](https://github.com/eliottcassidy2000/math/blob/248f8d6a6b7b5218e2ab05be7d7171f700024c7f/research/euclid-hodge-crossed-picard-unbounded-tame-factors.md): here B is the *entire* saturation quotient of explicitly designated geometric plane classes, rather than merely a quotient of an abstract Picard kernel.

## All even dimensions

For a complex Fermat hypersurface of any fixed even dimension 2k≥4, the same argument gives the optimal degree **Θ_k((1+log |B|)^(1/k))**. In dimension two, this same-matching construction gives no torsion because H₀ is free.

For k≥3 take the product of the bounded-degree presentation complex with a fixed triangulated S^(k−2), triangulate the products of simplices by the usual staircase triangulation, and barycentrically subdivide. The resulting k-complex has O_k(1+log |B|) faces and bounded degree. Since the sphere homology is torsion-free, Künneth gives H_(k−1) torsion exactly B. There are now k+1 phase parts. The collision avoidance must protect **ridges of size k**, not just edges. Preliminary color separates same-part vertices at graph distance ≤2. Two distinct ridges of the same part pattern that share a vertex have some different pair of same-part vertices at distance two, so cannot collide. Disjoint ridges collide with probability at most s^(−k). Each vertex lies in O_k(1) ridges and hence participates in O_k(N) collision events for a complex with N faces. The symmetric local lemma gives s=O_k(N^(1/k)). Injectivity on ridges forces injectivity on top faces (a k-simplex is determined by its ridges) and preserves the signed top boundary up to new zero rows. Finally the lower bound uses at most (k+1)d^k rows and column norm √(k+1), so Hadamard gives log|B|≤(k+1)d^k log(k+1)/2.
