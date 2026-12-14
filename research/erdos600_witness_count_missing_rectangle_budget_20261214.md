# Erdős #600: a sharp missing-rectangle budget for exterior witnesses

This refines the [coefficient-three stability chart](https://github.com/eliottcassidy2000/math/blob/ab8d1c0cb910e928e1f5d544b3e252e7860757a3/research/erdos600_maximum_packing_coefficient_three_20261214.md#stability-at-coefficient-3) without imposing a bound on exterior witness degree.

Let every edge of G have a unique triangle, let A,B,W be disjoint, and let H be a set of e edges across A,B whose unique witnesses are in W. Write u for the number of distinct witnesses actually used, s_w for the number of edges witnessed by w, d_H for H-degrees, and h(x) for the number of **G-nonneighbors** of x in the opposite shore. Then
```
sum_w s_w(s_w-1)
 ≤ min(sum_(a in A) d_H(a) h(a), sum_(b in B) d_H(b) h(b)).
```
Thus with h the number of true missing cross edges,
```
u ≥ e² / [ e + min(sum_A d_H h, sum_B d_H h) ]
  ≥ e² / [ e + min(|A|,|B|) h ].
```
In particular, on balanced shores of size L with h=O(L), a dense near-extremizer cannot recycle a subquadratic number of exterior witnesses. More locally, an edge ab using w satisfies s_w≤1+min(h(a),h(b)); an endpoint whose true cross row has no holes forces a singleton witness for every one of its named cross edges.

**Proof.** All edges with witness w form an induced matching across the shores in the full G cross matrix. Indeed equal endpoints or any additional cross edge between two matched pairs would form a second triangle on a spoke at w. Each named edge incident with a therefore uses s_w−1 different true holes in row a. Count with multiplicity over the named edges in that row, sum over rows, and repeat from the opposite shore. Cauchy–Schwarz gives u times sum_w s_w² ≥ e². The zero-hole singleton claim is the same argument on one row.

**Sharp with nonzero holes.** Use the crown graph on A={a_i}, B={b_i}, with every cross edge except a_i b_i. For every unordered pair {i,j} introduce an independent w_ij, adjacent to a_i,a_j,b_i,b_j. Its two triangles have named edges a_i b_j and a_j b_i; there are no others. Every graph edge belongs to exactly one triangle. All rows have one hole, every s_w is two, and the first lower bound is attained exactly: u=e/2. On the complete rectangle, subdividing the witnesses into one private witness per edge attains u=e.

The budget counts holes in the full host, not edges merely omitted from the named chart. It quantifies the price of reusing a witness, not the global Erdős #600 gap.
