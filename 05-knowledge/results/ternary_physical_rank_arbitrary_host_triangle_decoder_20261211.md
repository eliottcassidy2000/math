# Exact ternary physical rank on arbitrary internal hosts: the triangle decoder

Extend [Euler's triangle-free formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797029357961679) and the [sparse high-degree result](ternary_physical_cuff_rank_complete_graph_all_orders_20261211.md). For any simple internal graph H with a universal reference vertex added to the host, the all-physical ternary cubic rank has an exact graph decoder. In addition to the obvious repeated-index terms, **the only coupled residual rank computations are blocks on at most four triangles**.

## Decoder and formula

Write d=|E(H)|, let d_i be the internal vertex degrees, and let s_i=Σ_e ε_(i,e) X_e be a signed incidence star. After reading the d(d−1) repeated-index cubics, the remaining span is the squarefree projection of Σ_i s_i² L_i. This reduction does not assume a degree bound. Drop the identically zero rows at d_i=0,1. Start with d variables per remaining i, representing coefficients a_(i,e) in L_i. Separate them into incident and nonincident coefficients.

* Incident coefficients at i interact only with three-spoke star monomials centered at i. Their rank is 0 for d_i=2, 1 for d_i=3, and d_i−1 for d_i>=4, as follows from the equations summing every triple of normalized spokes in F_3.
* For any nonincident coefficient (i,e), drop it as forced zero if there are two spokes of i disjoint from e. Its three-edge monomial has precisely one adjacent pair. This eliminates every such coefficient at degree >=4 and everything but neighbor-closing triangle coefficients at degree 3. At degree 2, the variables that remain are those where e meets at least one spoke endpoint.
* On the remaining nonincident variables use the three-edge *paths* as signed equalities. For the path a-i-j-b the only possible generators are (i,jb) and (j,ai). Their coefficients are products of the two signed incidences at their centers, times 2; both are units. If one variable has already been eliminated, force the other zero. Otherwise join them by their signed equality. One can apply contraction with parity of sign, discarding inconsistent or forced-zero components.
* The only equations still to impose come from triangle monomials. Each is one signed linear equation on the at most three surviving triangle-center variables, after the path identifications. Form their residual matrix T over F_3. Let b be the number of unforced consistent path-components, including isolated variable vertices. Then the desired rank is

    d(d−1) + sum_i h(d_i) + sum_(i:d_i>=2)(d−d_i) − b + rank(T),

where h(0)=h(1)=h(2)=0, h(3)=1, and h(a)=a−1 for a>=4.

The classification of three-edge graphs proves completeness: a matching has no adjacent pair; a two-edge path and a disjoint edge kills one variable; a three-edge path gives one signed relation; a three-spoke star uses incident coordinates only; and a triangle gives the last row. Its other coefficient types do not mix. Thus the decoder accounts for every squarefree coefficient without Gaussian elimination on the full cubic space.

## Why the residual blocks have at most four rows

A remaining degree-two nonincident variable that is not a triangle-center variable contributes to just one path (its two spokes are fixed). It is a leaf of the signed relation graph and cannot connect two triangle variables. A degree-two triangle-center variable has no path constraints. A degree-three triangle-center variable can be joined to another triangle-center variable only in a path whose two middle vertices i,j both have degree three and are the endpoints of an edge shared by two triangles: if the path is a-i-j-b, those triangles are i,j,a and i,j,b. Degree-four centers have no remaining nonincident coefficients. So consider the graph of triangles joined across shared edges whose endpoints both have degree three.

Two different neighbors of a triangle in this graph cannot share the same joining edge, since that edge has only two possible common neighbors. If they use different joining edges, those edges share a vertex of the original triangle. Its third available neighbor must serve both joins, forcing the same external vertex; the four vertices form a K4. In a K4 the edges eligible for joins have endpoints already saturated at degree three, so no triangle through an eligible edge can leave its four vertices. Therefore every connected block of residual triangle rows has size 1, 2, or at most 4. The exact decoder can reduce each independently; it does not assume the signs in those blocks are all positive.

For a triangle-free host there are no final blocks and the only unforced path pair identifications are exactly Euler's degree-two inner-edge relations. For a complete internal host with m>=5 all nonincident variables were killed at the first step, giving the known formula immediately. This result counts finite comparison symbols, not an archimedean bound.
