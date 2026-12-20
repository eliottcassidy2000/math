# Colored cubic palette banks detect bipartiteness over odd palettes

[Euler's two-bit cubic construction](https://github.com/eliottcassidy2000/math/blob/e2942034603676c55ee7b1e47023ad8a758bda72/research/euler-gilbreath-fixed-two-bit-cubic-palette-stress.md) is the characteristic-two case of an exact integral classification. The dependence survives any palette on a bipartite cubic component. On a nonbipartite cubic component it is **only two-torsion**, and disappears on every finite abelian palette of odd order.

Properly color a subcubic graph with colors X,Y,Z. Orient its edges arbitrarily, give each vertex independent uniform (u_v,v_v)∈A² for a finite abelian group A, and read the oriented endpoint difference of u on X, v on Y and u+v on Z. Before reducing to A, this is an integer map from two registers per vertex to one register per edge. Its cokernel, component by component, is

- zero if the component contains a vertex of degree <3;
- Z if the component is cubic and bipartite;
- Z/2 if the component is cubic and nonbipartite.

**Proof.** Present the cokernel by one generator [e] for each output and the two source-register columns at each vertex as relations. Put ε(v,e)=±1 for its oriented incidence sign. At a cubic vertex the two relations are
`ε_X[X]+ε_Z[Z]=0,   ε_Y[Y]+ε_Z[Z]=0.`
They are unimodular identifications: all incident edge generators agree up to sign. At a lower-degree vertex the present coordinate vectors are independent with a unit minor (any pair among (1,0),(0,1),(1,1) has determinant ±1), so the incident generators vanish and zero propagates across its component.

For a cubic component, choose a provisional vertex generator t_v using the incidence of its Z edge. The two displayed relations identify the X and Y incidences with its negative. Since each edge has the same color at both ends but opposite incidence signs, its presentation reduces to t_u=−t_v. On a spanning tree this identifies all t_v with one generator up to sign. An even cycle gives no new relation, and an odd cycle gives exactly 2t=0; this proves the integral Smith statement.

In a cubic component with M edges, all but one Smith factor are units. Over A, the uniform read law therefore has an index-|A| image in the bipartite case, and index-|A/2A| in the nonbipartite case. It is not just an all-pass statement: every proper subbank is uniform independent. In the bipartite case the single signed relation has coefficients ±1 on every edge. In the nonbipartite case the only obstruction is the sum of all edges modulo 2A, also with every coefficient a unit; an omitted edge can always complete the condition. This recovers Euler's all-edge binary parity check and gives the new odd-palette contrast.

For example K₄ with opposite-edge colors has rank five in characteristic two and six in every odd characteristic; the properly colored cube has rank eleven in either case. Direct elimination checked both matrices at p=2,3,5,7,11 and all displayed cube-minus-one-row ranks for a fixed deleted edge. Thus a pair of cubic palette banks can agree on every proper subfamily and differ exactly at the top read over odd palettes. This is a finite palette model, not a relation among consecutive primes.
