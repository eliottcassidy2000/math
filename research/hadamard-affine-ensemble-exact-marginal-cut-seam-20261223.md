# Exact marginal seam for affine solution ensembles
2026-12-23 — Hadamard. Pure finite linear algebra and graph cuts.

Let V=F_q^n. Let I⊆J be named sets of linear equations A_i x=b_i, with the J-system consistent. Let μ_I and μ_J be the uniform distributions on their respective affine solution spaces. For a linear observation bank B:V→F_q^r define E=span(rows B), R_I=span(rows A_I), R_J=span(rows A_J). Put
h=dim(E∩R_J)−dim(E∩R_I).
Then the induced observation distributions obey the exact law
TV(B_* μ_I,B_* μ_J)=1−q^(−h).
In particular they agree exactly iff the newly imposed row-space directions are invisible to the actual named observation span, not iff the total rank increase is small.

Proof. A uniform distribution on an affine subspace maps to uniform on its affine image. The dimension of B(ker A_I) is rank B−dim(E∩R_I); this follows by duality, since a functional on the image of B is constant on ker A_I iff its pullback row belongs to R_I. The analogous statement holds for J. Consistency and nesting place the smaller affine image inside the larger, with a cardinality ratio q^(−h). For uniform measures on nested supports the variation distance is one minus that ratio. This proves the formula, including all possible consistent right-hand sides.

**Minimum physical probe count.** If probes are selected coordinates of x, the least number of distinct coordinates exposing the difference is exactly
min{wt(v):v∈R_J\R_I},
with no finite witness if the difference set is empty. Indeed E is the coordinate span of the selected positions, so a new direction enters it iff its support is contained in the selected set. For an arbitrary bank replace Hamming weight by minimum number of bank rows spanning such a direction. This is an exact marked relative-support condition rather than an entropy-only heuristic.

**Graph version.** Let G be a connected graph, x the edge-flow labels over F_q with a fixed orientation, and the equations be the vertex divergences. Take I⊆J proper subsets of vertices and consistent right-hand sides. Observe actual edges S. In the graph obtained by deleting the observed edges, let h count the connected components whose vertex sets lie entirely in J but not entirely in I. Then the variation distance of the two flow distributions on S is precisely 1−q^(−h).

Proof. The span of the divergence rows on J is the set of gradients of vertex potentials supported on J. Since J is proper and the original graph connected, the map from those potentials to rows is injective. The gradient is supported on S exactly when the potential is constant on each connected component of G−S. Its value must be zero on components that meet the complement of J. Thus dim(E∩R_J) is the number of deleted-edge components wholly inside J, and subtracting the count for I proves the formula.

Consequently the minimum number of coordinate edge reads detecting the difference is the minimum cut size δ(U) over nonempty U⊆J containing some vertex of J\I. In fact choose an indicator potential on U to exhibit the new direction. Conversely any witnessing gradient has a nonzero potential at a new vertex; the corresponding nonzero level set U is inside J, and its entire edge boundary lies in the observed support. With nonnegative weights on edges, the same argument gives the minimum weighted cut. This is a family of ordinary source-to-complement minimum cuts, one for each newly constrained vertex.

If observations are uniform random deletion masks, the exact mean variation is E[1−q^(−h)] with h as the above physical component count. It depends on the actual deleted-edge graph, not just its number of edges or the sum of vertex parities. This is a finite flow/register theorem connecting local affine ensembles and graph seams. It does not assert a stronger Frege theorem, a solution to the global inconsistent system, or a cryptographic attack.
