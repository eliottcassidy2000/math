# The static Gram chart can freeze individual Moore trade ports

The [global hidden-mode budget](https://github.com/eliottcassidy2000/math/blob/89792b91a3568394b7936193b3539a82faed7b9d/research/moore57-grid-trade-static-frobenius-projector-certificate.md) has a local version. It uses the actual fixed columns and their labels, not a proposed set of gained edges. The two axis tilings still matter: common projector data is taken after removing the row and column functions of the full grid. This addresses uniqueness conditional on a chart, not existence.

Write E+ and E− for the projectors in the cited note. For any static set S define
```
Γ± = E±[:,S] · (E±[S,S])^+ · E±[S,:],
V = I − R/56 − C/56 + J/56² − Γ+ − Γ−,
F = 7Γ+ − 8Γ− − (R+C)/56 + 57J/56².
```
The superscript + on the middle Gram denotes the Moore–Penrose inverse, computed over the rationals here. Γ± are the orthogonal projectors onto the visible positive/negative eigenspace components. Everything displayed is determined by the fixed adjacency columns. V is the orthogonal projector onto the hidden space, and F is the part of H on its fixed complement.

Every symmetric real candidate is therefore
`H'=F−8V+15Q`, where Q is the orthogonal projector onto a chosen subspace of the range of V of the prescribed rank. Every actual grid completion moreover has diagonal zero. Define
`p_i=(8V_ii−F_ii)/15`, `r_i=V_ii−p_i`.
These known numbers are the diagonal masses of Q and V−Q, which must be nonnegative.

## Two nonnegative Gram tests for a single port

Cauchy–Schwarz in Q and V−Q gives the simultaneous interval
```
Q_ij ∈ [−√(p_i p_j), √(p_i p_j)]
       ∩ [V_ij−√(r_i r_j), V_ij+√(r_i r_j)].
```
Map this interval by x↦F_ij−8V_ij+15x. If it contains at most one of 0,1, the port cannot change between two grid completions. If it contains neither, the candidate fixed chart cannot have even a first completion. Squared rational comparisons suffice, so one does not need numerical tolerance at an endpoint.

## Local replacement cap

For two completions let P,Q be their hidden 7-projectors. Their diagonals both equal p. For x=V e_i, each of P e_i and Q e_i has squared norm p_i and has inner product p_i with x. If t_i=V_ii>0, subtracting their common projection onto x leaves two vectors of squared norm p_i r_i/t_i. Hence
`q_i ≤ 450 p_i r_i/t_i`,
where q_i is the number of gained neighbors at i, equal to the number lost: the signed difference row has squared norm 2q_i and is 15(P−Q)e_i. If t_i=0, the row is fixed. Thus a proposed minimum-gain threshold eliminates any candidate cell whose bound is smaller than that threshold, even if the global projection ranks were large enough.

These interval and row tests are a marked analogue of the [octavic joint conductor](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b0bdc8910870c1943fdcbd3f82d3892b94f0a3e0/sources/octavic-height-to-joint-order-exact-conductor-20261216.md): retain both local components, not just the dimension of the information loss. No specific unresolved 79-line profile is excluded without its actual static column data.
