# Exact cap-two page mask with a two-site fiber

On the three parts A,B,C of sizes 2,B,C with B≥C≥1 and (B,C)≠(1,1), require every retained edge to lie in one or two triangles. Then the maximum local edge count is
```
min(2B+4C, B+6C, 10C).
```
At (1,1) the maximum is 5 (two triangles sharing the one B–C edge). This computes all two-site masks in the [unequal Schläfli lift](https://github.com/eliottcassidy2000/math/blob/a1ce39b2230d089c33d0362d560f27487200c716/research/erdos600_unequal_page_lift_969_edges_at_order_81_20261214.md) without a rectangle search, including 2×4×5=26 and 2×5×5=30. It is a local template theorem, not a bound on unrestricted Erdős #600.

## Upper bounds

Write k_u=|N_A(u)| for an outer vertex. For every retained B–C edge uv, let m_uv be its number of A-neighbors, in {1,2}. Let B₁,C₁ be the vertices with exactly one A-neighbor. Counting at the A–C edges shows Σ m_uv≤2e(A,C)≤4C. Counting at A–B and using the lower page condition shows e(A,B)≤Σ m_uv. Also e(B,C)≤Σ m_uv, hence E≤10C.

A C-vertex with k=1 has degree at most two into B, and one with k=2 has at most four incidence credits from the two spokes. A B-neighbor with two A-neighbors costs two credits, one with one costs one. Therefore e(B,C)≤2C+|B₁|: sum d_B(v)≤2+t_v/2 over active C-vertices, where t_v counts its B₁-neighbors, and each B₁-vertex has at most two C-neighbors. Since e(A,B)≤2B−|B₁| and e(A,C)≤2C, this proves E≤2B+4C.

For the middle bound, a B-vertex normally has k_u+d_C(u)≤1+Σ_v m_uv. The only failure is when k_u=2 and all its C-neighbors belong to C₁. Such a vertex must use at least two C₁-neighbors to give both spokes a page. Since every C₁-vertex has at most two B-neighbors, there are at most |C₁| failures, each by one. Thus e(A,B)+e(B,C)≤B+Σ m_uv+|C₁|. Add e(A,C) and use e(A,C)≤2C−|C₁| to get E≤B+6C.

## Attainment in all three ranges

Make each C-vertex adjacent to both A-vertices.
- C≤B≤2C: make each B-vertex adjacent to both A-vertices, and use a B–C graph of C-side degree two, B-side degree one or two. For C≥2 begin with the bipartite 2C-cycle and split B−C of its B-vertices into two leaves. If C=1 the case B=2 is the two-leaf star. Every B–C edge has two pages; the total is 2B+4C.
- 2C≤B≤4C: give each B-vertex one C-neighbor. Use 4C−B B-vertices shared by both A-vertices; the rest are exclusive. For each C choose zero, one, or two shared B-neighbors, and fill the remaining page slots with separate exclusive B-neighbors of each A color. This spends exactly two slots of each color per C, producing B+6C edges.
- B≥4C: use the middle construction at B=4C and leave the additional outer vertices isolated, giving 10C.

The 1×1 outer exception has exactly five available possible edges altogether and all can be used. In the 27-line fiber setting, the one-page base property makes every one of these masks compose independently; a separate optimization chooses shared fiber sizes, and the established [order-62 zero-through-four ceiling](https://github.com/eliottcassidy2000/math/blob/17c603b9384bd928b11354e82981dd4ed7591553/research/hardy_erdos600_order62_zero_through_four_fiber_ceiling_20261214.md) is not weakened by the additional large-aspect-ratio masks.
