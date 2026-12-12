# Erdős #151: 49 sites suffice for the triangle-plus-edge clone obstruction

[Kaczynski's 70-site concrete bound](https://github.com/eliottcassidy2000/math/blob/b88c63cd27fe2012937bd229be503a01e9ca345e/05-knowledge/results/kaczynski_erdos151_seventy_vertex_clone_boundary_obstruction_20261212.md) counts named witnesses for one tripartite plate at a time. Combine the three plates *before* charging each witness: two different plates using the same vertex still compete for its same row or column. The boundary
`K_(7,7,7) disjoint union K_(14,14)`
already fails the universal table. This gives 21+28=49 boundary vertices, not a counterexample to the numerical Erdős #151 conjecture.

Let A be the tripartite component and D the bipartite component. Suppose a universal table exists in the sense of the [finite-table theorem](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/kaczynski_erdos151_universal_triangle_boundary_finite_table_20261212.md). Write x for the red fraction among *all* 147 edges of A, and y for the blue fraction among the 196 edges of D. Each triangle in A has one or two red edges and each A edge occurs in seven triangles; hence 1/3 <= x <= 2/3.

For every opposite-colored pair (red edge in A, blue edge in D), its four-site type is an induced 2K2. The spoke pattern has a blue witness u on the A edge and red witness v on the D edge. Assign the pair to one such named (u,v). For a fixed (u,v), the unused endpoints (u',v') lie in the grid of *all* red neighbors of u in A times all blue neighbors of v in D. If two cells differ in both coordinates, their four-site types intersect precisely in {u,v}, on which both patterns give the same blue/red disagreement. These exterior types are compatible but neither color can be assigned to their exterior edge. Thus all occupied cells of a named witness group lie in a single row or column. This is true even if the two u' positions come from different sides of A.

The total red degree of u in A and total blue degree of v in D each have a common cap 14. Normalize them by 14, giving s_u,t_v in [0,1] with exact means x,y by regularity of both uncoloured components. The capacity of the named group is at most 14 max(s_u,t_v) <= 14(s_u+t_v-s_ut_v). Summing over all 21*28 named ordered witnesses factors the last term exactly. Counting demands (147*196 xy) gives
`xy <= (2/7)(x+y-xy),`
and reversal of the colours gives the same bound for (1-x,1-y). Rearranging:
`y <= f(x),   1-y <= f(1-x),   f(t)=2t/(9t-2).`
The denominators are positive throughout [1/3,2/3]. Strict convexity gives f(x)+f(1-x) <= f(1/3)+f(2/3)=1, with equality only at x=1/3 or 2/3. Therefore the two inequalities force y=2/3 or 1/3, impossible for an integer multiple of 1/196. This concludes the contradiction. Only the types given by an edge of each component are used (147*196 types).

The degree cap is the useful coordinate: balancing the numbers of clones across the two components was not necessary, but balancing their degrees (2*7=14) lets the three A plates spend from one shared budget. The final obstruction is still an exact third-of-a-grid integrality test. No claim of optimality, edge-Folkman minimality, or failure of the #151 vertex bound is made.
