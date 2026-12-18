# All balanced optimal six-symbol anchored banks have the same triple transport

The [22-permutation construction](https://github.com/eliottcassidy2000/math/blob/d2030606bc0e2771925212273f0f969dc443008f/research/heraclitus-senary-rainbow-anchored-exact-22.md) attains the anchored lower bound. At width 22 the balanced case is more rigid: **after relabeling, every source triple has its complement as its only surplus image, with multiplicity three; every other image appears exactly once.** This is a necessary and sufficient transport condition for balanced anchored width 22, not a classification of the permutation banks up to conjugacy. It does not classify unbalanced rows or sharpen the unrestricted lower bound.

Use six points on each shore (including the auxiliary menu position) and identify a balanced coordinate with a permutation. For each k, let C_k(S,R) count the permutations taking a specific k-set S to R. Anchored coverage requires every entry at k=1,2,3 to be positive; the others follow by complements. The point counts have row and column sum 22. For each target point, the sum over any three source points is at least 10 (the number of target triples containing that point). The corresponding sorted six counts are exactly (2,4,4,4,4,4) or (3,3,4,4,4,4): the least three total at least 10, and the largest three at least 12 with each ≥4. The point deficits D=4J−C₁ are nonnegative with all row and column sums two.

## The pair graph forces a dichotomy

Put F=C₂−J. For each fixed target pair R, F is a nonnegative integer weighting on the 15 source pairs, of total weight seven. For every source triple S,
```
Σ_(e⊂S) F(e,R) = 1 + Σ_(U⊃R) (C₃(S,U)−1) ∈ {1,2,3}.
```
This follows by counting how many image triples contain R; after paying the twenty mandatory images there are just two surplus images. Thus the zero-edge graph is triangle-free and has at most nine edges. If F has only six support edges, this graph must be K₃,₃ by the equality case of Mantel; one support edge inside a shore of size three then has weight two, giving triangle sum four, a contradiction. Hence F has seven support edges with **all weights one**.

The zero-edge graph now has eight edges. It is bipartite: otherwise a triangle-free graph on six vertices contains a 5-cycle with no chord, and its sixth vertex has at most two neighbors on that cycle, giving at most seven edges. Thus the only possibilities are K₂,₄ and K₃,₃ minus one edge. The same statement holds for every fixed source pair, by applying the argument to the inverse bank. For a fixed source pair {i,j}, the seven-edge F row as a graph on the target points has degrees
```
deg(v) = C₁(i,v)+C₁(j,v)−5 = 3−D(i,v)−D(j,v).
```
The only degree multisets allowed by the two zero graphs imply that the deficit sum of two source rows is either a permutation of (2,2,0,0,0,0) or of (1,1,1,1,0,0).

Consequently if any row has a double deficit, every other row also has a double deficit in a distinct column, so D=2Π for a permutation matrix Π. Otherwise each row of D has two ones, and any two row supports must be equal or disjoint (an intersection of size one is forbidden). The column sums force three disjoint doubleton supports, each repeated in exactly two source rows.

## The paired-deficit case fails a second-moment count

For each source triple S let U,V be its two surplus target triples, with repetitions allowed. For a fixed target pair R, the number of S for which R lies in both U and V is exactly the number of triangles of the corresponding seven-edge F graph, by the preceding identity. It is two for two triangles plus a bridge, and four for K₂ disjoint union K₄. Hence
```
Σ_S binom(|U∩V|,2) ≥ 15·2 = 30.
```
In the paired-deficit case, the eight source triples picking one row per doubleton yield U,V disjoint, since each target point has surplus occupancy 1. Each of the other twelve source triples uses source groups in multiplicities 2,1,0; then U and V share exactly the two target points of the unused group. This contributes just twelve to the sum, impossible.

Thus D=2Π. With Π relabeled to the identity, each source triple has surplus multiplicity zero on its three members and two at each of the other three points. Both surplus images are therefore its complement. In matrix terms
```
C₁ = 4J−2I,     C₂(S,R)=1+1_{R=S or R∩S=∅},     C₃=J+2·Complement.
```
Conversely the triple matrix displayed here guarantees all three-set coverage and the equations for point and pair counts. For instance, the pair counts follow from incidence with triples; the map from rational edge weights on K₆ to triangle sums is injective: if all triangle sums vanish, compare two triangles with the same base to see x_{ia}−x_{ib} is zero on the four vertices i outside {a,b}, then all edges are equal and hence zero. Likewise triple incidence is injective on point weights. Thus all smaller shells are covered, and complementation gives the larger ones. The converse uses this **exact triple matrix**, not a claim that generic three-set coverage implies F≥0.

## Why the classification uses the marks

On the explicit attaining bank in the linked 22-row note, the deficit pairing sends source labels 0,1,2,3,4,5 to target labels 2,4,1,0,5,3. The first source triple {0,1,2} indeed has target image {0,3,5} with multiplicity three and all other images once. The [quinary matching-shell proof](https://github.com/eliottcassidy2000/math/blob/ccd2bc625aab5dfd58e15d14ec621653cb140804/research/quinary-rainbow-menu-exact-ten-matching-shell-argument.md) suggests retaining the marked partition rather than global capacity. The [root-perspective atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) suggests taking the marked pair margins first. The [curvature-versus-duality atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) separates the complement involution on triples from the original six point labels; here that distinction is the whole rigidity.
