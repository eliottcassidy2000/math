# The full rank-eleven clique complex is a bouquet of 2,512 circles
2026-12-22. From [Hadamard's exact rank10 downset/fan census](https://github.com/eliottcassidy2000/math/blob/988cd77ccfd1917f042898149c13bbd8b5dcaa34/research/hadamard-star-rank10-exact-rank11-downset-incidence-fiber-census.md) and our independently replayed [rank11 marked-lift graph](riemann-complete-rank11-metagraph-four-folded-64-cubes.md). Distinguish the full intrinsic marked-space clique complex from Erdős's 56-loop *projection* order complex.

**Theorem.** The complete 4,979-node rank11 distance-one graph has 1,460 maximal cliques: the internal K4095, 1,322 exterior-touching K3's, and 137 K7's (35 meet the internal core in a triangle and 102 are wholly external). Its entire flag/clique complex has the homotopy type of a connected graph of cycle rank 2,512; fundamental group free of rank 2,512, beta_1=2512, all higher reduced homology zero. This does not concern an embedding or complement topology, nor the ordinary A000568 class metagraph.

## Why every outside triangle is a single lower-face star

In any collection of common-null 11-spaces for the actual eleven (not necessarily symmetric) bilinear forms, suppose A,B,C are pairwise adjacent, with I=A intersect B dimension10. If C contains I, this is the lower-face star. Otherwise C∩A and C∩B are distinct 10-spaces and span C, hence C⊂A+B. Write A=I+<a>, B=I+<b>. Since C does not contain I, its image in (A+B)/I has dimension two; it contains lifts a+i, b+j. Because A,B are common-null, all the cross terms with I vanish in both directions. The isotropy of C then implies F(a,b)=F(b,a)=0 for every named form F. Thus A+B is a common-null 12-space. By the proved uniqueness of the rank12 space, A+B=W and all three vertices are internal. This proves the assertion for *every outside triangle*, including the nonsymmetric cyclotomic bit; no symmetrization.

For any clique containing an outside vertex and at least one neighbor, fix their intersection I. Every further vertex forms an outside triangle with these two and therefore contains I. Hence every maximal outside clique is exactly a rank10 extension star. Distinct stars share at most one rank11 vertex, because two distinct adjacent 11-spaces determine their unique intersection. There are no maximal two-vertex stars, since the exact extension frequencies are 1,3,7.

Inside W all hyperplanes are mutually adjacent. An inner rank10 face has three extensions within W, and either no other extensions or four exterior extensions. Exactly 35 faces containing D (two-planes in W/D) have the latter behavior: these are the rank-two Klein kernels; every other inner face has three. The known all-face frequencies are 1,804,728 / 2,795,442 / 137 at 1,3,7 extensions. The internal faces number [12 2]_2=2,794,155. Thus exterior-touching K3 count =2,795,442-(2,794,155-35)=1,322, each wholly exterior (a star reaching even one core vertex has all three inner extensions). K7 count=137, with 35 attached to a core triangle,102 disjoint from core. These are all maximal cliques, with the single internal K4095.

## Elementary collapse and Betti number

Each exterior K3/K7 clique contributes its full simplex to the flag complex, not just its graph. Distinct exterior simplexes meet only at vertices, and their intersection with the core simplex is either empty or a full triangle. In each exterior simplex choose a vertex r, choosing it in the core triangle if attached. Collapse to the star tree on its vertices, retaining the full core triangle where applicable. Explicit elementary pairing: for faces F not containing r, not contained in the protected triangle, and with at least two vertices, remove pairs (F,F∪{r}) in decreasing size. Each is free at its removal because larger faces have already been removed and no other exterior simplex shares it. This preserves all attachment vertices and the protected core.

The result consists of the core simplex, 1322 trees with two edges (one per exterior K3), 102 trees with six edges (unattached K7), and 35 attached K7 each with four edges outside the triangle. After these collapses no exterior simplex attaches along core edges or faces, only vertices. Collapse the core simplex to a star tree while retaining its 4095 marked vertices by the same pairing. Connectivity remains, as the starting graph is connected. The remaining graph has exactly
```
V=4979,
E=4094+1322*2+102*6+35*4=7490,
beta1=7490-4979+1=2512.
```
Thus this is an actual homotopy equivalence to a graph, not merely an Euler characteristic computation. The Euler characteristic is -2511.

Independent direct triangle scan on the 899-node radical-quotient induced graph gives 6537 triangles, of which 6082 are exterior-touching (subtract the 455 all-inner triangles in K15). Formula agrees: 1322 +102*35 +35*(35-1)=6082. The actual full graph has binom(4095,3)+6082 triangles. The earlier projection complex's free rank56 is therefore a much smaller, different observable; projecting to an escape subspace forgets affine lift loops.

## Three historic mechanisms freshly read
- [March merged tournament metagraph clique-complex invariants](../07-reflections/merged-metagraph-invariants.md): at order6 it records different higher Betti numbers before/after converse merging. Here all higher homology vanishes by an explicit collapse using actual maximal cliques, not from a numerical comparison of graphs.
- [Alexander horned sphere and tournament cut-blind loop](alexander-horned-sphere-tournament-cut-blind-loop.md): the existence of geometric-looking triangular cycles cannot say which loops are filled. Here we establish the filling law directly with both orientations of each form. The free group is intrinsic to this finite complex, not the complement of a wild sphere.
- [Riesel torus/topology/Mondrian nerves](cauchy-riesel-torus-tournament-topology-mondrian-nerve.md): same named data can have different reachability, overlap and geometric topologies. The known 56-loop projection order complex versus 2512-loop full clique complex is the corresponding exact arithmetic example.

The next comparison could preserve affine lift transport as a local system over the 56-loop order complex, but no claim is made that it induces the 2512-loop complex as a covering space. The count of maximal rank10 objects outside P is still open.
