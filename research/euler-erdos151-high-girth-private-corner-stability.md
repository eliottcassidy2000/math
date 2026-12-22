# Exact deficit ledger for the high-girth private-corner budgets

Use [Riemann's strengthened local theorem](https://github.com/eliottcassidy2000/math/commit/ff213e726d820965983acb34c42677aded8ee4dc). Let H3 be the graph induced on fully pinched (degree-three) modules, L the remaining modules, n_j the number of degree-j modules, N the total, and P=sum (3-j)n_j the private-corner count. Write e(L) for edges with both ends nonfull.

## Girth seven: exact stability

Let a_k count components of H3 that are paths on k vertices, k=1,2,3. Then
```
11P−5N = 28 n0 + 14 n1 + 6 e(L) + 4 a1 + 2 a2.
```
Proof: 11P−5N=28n0+17n1+6n2−5n3. The total degree available at the nonfull sites is n1+2n2=2e(L)+e(L,H3). Each k-vertex path in H3 exposes 3k−2(k−1)=k+2 attachment edges into L. In 3e(L,H3)−5n3 its charge is 3(k+2)−5k=6−2k. Substitution proves the identity.

In particular equality holds exactly when every cubic component is a P3 and every nonfull vertex subdivides an edge between two fully pinched modules. Suppressing those subdivision vertices and contracting the P3 components gives a loopless 5-regular multigraph on the equality blocks. To test whether it is simple, note that a loop would lift to a cycle of length at most four, and parallel edges to a cycle of length at most eight, so parallel edges are excluded **if H has girth at least nine**. At girth seven or eight the correct quotient is a multigraph subject to a named port-distance constraint. The identity works without this last restriction.

Quantitatively a deficit d permits at most d/2 short cubic components and at most d/6 edges entirely among nonfull modules. Removing the vertices of the short cubic paths and the nonfull sites that are not degree-two, or whose degree-two neighbor is nonfull, marks at most 2a2+a1+n0+n1+2e(L)≤d sites (before propagating any vertex deletion), so almost every original site belongs to the equality-block layout. No structural stability under global realization is claimed.

## Girth six

Because H3 merely has maximum degree two, the corresponding exact identity is
```
3P−N = 8 n0 + 4 n1 + 2 e(L) + Σ_(v in H3) (2−degree_H3(v)).
```
This follows by rewriting n1+2n2 as above and using e(L,H3)=3n3−2e(H3). At equality H3 is a disjoint union of cycles, with every nonfull module degree two and both of its neighbors cubic.

Three archive analogues: [maximal-appending excess identity](https://github.com/eliottcassidy2000/math/commit/9c4490521172fdb320bf70bc8770a7053bf7d241), [Moore-57 defect ledger](https://github.com/eliottcassidy2000/math/commit/a31bcbf1c17d77c641249d040ba8102f27304ced), and [finite odd subdivisions](https://github.com/eliottcassidy2000/math/commit/66740967bd673e4eb73807ada91134a2799f0576). This prices the global structure of near-equality pinch graphs, not arbitrary full host colorability.