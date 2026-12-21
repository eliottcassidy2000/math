# Frattini and split central factors of the acyclic relay group

Use the finite acyclic relay group U=1+J with cyclic slots C_(p^h_v), [lower-path filtration](https://github.com/eliottcassidy2000/math/blob/3e63219b42aefd0270f97024058103b91a8f0569/research/hardy-directed-relay-lower-central-all-path-length-filtration.md), and [center-by-extension test](./cauchy-acyclic-relay-exact-center-by-local-extensions.md). Write d_st for the cheapest path's cost, e_st for the cheapest path with at least two edges, and c_st for the local center threshold. Truncate all cutoffs at h_t.

The exact abelianization is
\[
 U_{\rm ab}=\bigoplus_{s\ne t} C_{p^{\,e_{st}-d_{st}}}.
\]
One generator is necessary for every block with e_st>d_st, and precisely one for each such block suffices. The central characters visible modulo p occur exactly on those blocks with c_st≤d_st<e_st. More sharply, the maximal abelian direct factor of U has one cyclic summand of length h_t−d_st **exactly** for each block satisfying
\[
 c_{st}\le d_{st}<h_t=e_{st}.
\]
Thus visibility as a generator, visibility in the full abelianization, and separation as an abelian direct factor are three different tests.

The lower-path theorem gives [U,U]=1+J², with the products of two edge-ideal blocks accounting for exactly the ≥2-path costs. Passing modulo J² makes multiplication additive. The Frattini group is 1+(pJ+J²): in the abelianization it is the inverse image of p times that abelian group. This proves the generator count by the finite p-group basis theorem (or by eliminating longer-path products and using the cyclic generators of the displayed coordinates).

The center module is additive. Indeed, for a central A the center-by-extension argument gives AX=XA=0 for every single edge matrix, hence for all X∈J by the path construction. This also implies A A′=0 for any two central terms. In each block its generator has valuation k=max(c_st,d_st), so its natural map into the corresponding abelianization cyclic coordinate is multiplication by p^(k−d_st), possibly followed by a truncation of length h_t−e_st. Reducing mod p proves the central-character count. When neither shift nor truncation is present, that central block maps isomorphically onto a named direct summand of U_ab. Its projection supplies a retraction of U that splits off the whole cyclic block. Distinct such retractions split simultaneously.

For maximality, remove all the fully split blocks. For j≥1 and any finite abelian p-group X, the quotient
\[
 X[p^j]/(X[p^{j-1}]+pX[p^{j+1}])
\]
is a functorial F_p-vector space with one coordinate for each cyclic summand of exact length j. A shift or a truncation on the diagonal center-to-abelianization map induces zero on all these quotients: either the source and target lengths differ, or the map between equal lengths is divisible by p. A central cyclic direct factor of order p^j would induce a nonzero map on this quotient (its retraction in U factors through U_ab). So the remainder has no abelian direct factor. This proves the exact criterion and multiplicities, not merely a sufficient split condition.

For the transitive triangle with heights (3,1,3) and the direct long arrow, the long block is central and fully reaches its three digits. One of those digits is derived, so the block contributes a central generator modulo p, but **does not split off**. This recovers the hidden fourth-reading distinction in an actual group: the central address and the generated address agree at the surface but differ at depth.
