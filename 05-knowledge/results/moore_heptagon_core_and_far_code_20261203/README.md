# Split a Moore graph at an induced heptagon

The [pentagon array](../moore_mobius_prime_packets_20261124/PENTAGON.md) already gives a five-column address system and a residual spectral test. Here is a different unconditional *type of cut* for any hypothetical degree-57 graph: a heptagon gives a forced 14-vertex core, followed by **five** possible boundary-incidence templates up to dihedral symmetry. The remaining matrix constraints are explicit. We do not complete any of them at degree 57.

## 1. The 14-vertex core and the 21 obligations

Let the cycle be \(v_0,\ldots,v_6\), with subscripts modulo seven. A seven-cycle in a graph of girth five has no chord, since a chord would give a triangle or a square. For each \(i\), the pair \(v_i,v_{i+3}\) has a unique common neighbor \(u_i\) off the cycle. These seven connectors are different: an external vertex can contact at most two rim sites, because all its cyclic gaps between rim contacts must be at least three. The connectors form an independent set. Two with a shared rim neighbor cannot be adjacent, by girth. In the other four offsets they have adjacent rim neighbors, so joining the connectors would close a square.

Let \(K\) be the induced core on these 14 sites. It has exactly 21 edges: seven rim edges and fourteen connector edges. Define the *uncovered-pair graph* on \(K\) by joining a pair if it is nonadjacent and has no common neighbor inside \(K\). It has no rim–rim edges. The unique uncovered partner of \(v_i\) among the connectors is \(u_{i+2}\). The uncovered connector–connector edges are the pairs \(u_i,u_j\) with \(i-j\equiv\pm1,\pm2\bmod7\), the square of a heptagon. This is **another 21**, made up of seven pendant pairs and fourteen connector pairs. The only cliques of size three in it are consecutive connector triples, and there are no larger cliques.

Any outside vertex with at least two core contacts covers an edge or a triangle of the uncovered-pair graph. Every uncovered pair is covered exactly once by diameter two and girth five. The seven pendant pairs therefore each force one two-contact boundary vertex. Choose \(r\) pairwise edge-disjoint connector triangles; their start indices are nonadjacent on a 7-cycle, so \(0\le r\le3\). The remaining uncovered edges each force a two-contact vertex. Up to rotation and reflection, the \(r\)-families number \(1,1,2,1\), respectively: two starts may have distance 2 or 3, and three starts have gaps \(2,2,3\). Thus there are five templates for the multisite footprints.

## 2. Exact footprints and a large remainder

Let \(Y\) be the exterior vertices touching \(K\), and let \(Z\) comprise the ones with no contact into \(K\). At degree \(d\), the total number of incidences from core to outside is \(14d-42\). The number of two-contact sites is \(21-3r\), and the number of three-contact sites is \(r\). Thus
\[
|Y_1|=14d-84+3r,\quad |Y_2|=21-3r,\quad |Y_3|=r,\quad
|Y|=14d-63+r,\quad |Z|=(d-7)^2+1-r .
\]
Each rim vertex has \(d-5\) singleton contacts. If \(u_i\) participates in \(t_i\) selected triangles, its singleton pool has size \(d-7+t_i\): each selected triangle collapses two of its pair obligations to one contact. At degree 57 this gives **14 core sites, \(735+r\) boundary sites, \(2501-r\) far sites**. The fourteen types of singleton pool have sizes 52 (rim) or \(50+t_i\) (connector).

For \(x\in Z\), its neighbors' core footprints must partition the 14 core sites, because each pair \(x,c\) has exactly one common neighbor. In particular the seven rim sites demand seven distinct neighbors in \(Y\); each boundary vertex covers at most one rim. There are also at most 14 of these \(Y\)-neighbors. Hence \(43\le d_Z(x)\le50\) at degree 57. Equality \(d_Z(x)=50\) means exactly seven \(Y\)-neighbors, and they must be **the seven pendant-pair vertices**: all seven have to cover their rim site and a connector. At most one \(x\) can attain this, because two such vertices would share seven neighbors.

There is a larger quantitative restriction. Each two-contact boundary site can have at most \(d-2\) neighbors in \(Z\), and each three-contact site at most \(d-3\). Each \(x\in Z\) has
\[
d_Z(x)=d-14+\#(\text{its two-contact neighbors})+2\#(\text{its three-contact neighbors}).
\]
Consequently at degree 57 the sum of all excess degrees over 43 in \(Z\) is at most
\[
(21-3r)\cdot55+2r\cdot54=1155-57r.
\]
At least **\(1346+56r\)** vertices of \(Z\) therefore have degree exactly 43. Each has one singleton neighbor in each of the 14 pools. Reading those neighbors as a word of length 14 gives an injective projection onto any chosen two coordinates, since two far vertices cannot share two neighbors. For \(r=0\) the connector coordinates are literally 50-symbol alphabets: any pair gives a partial **50-by-50** address board. These are new far-vertex addresses, not the 50 Petersen-packet quotient from the preceding work.

Even when \(r=0\), the number \(2501=50^2+1\) does **not** make \(Z\) a smaller Moore graph. Most of its degree is 43, and at a degree-43 vertex its internal radius-two ball has at most \(1+43\cdot50=2151\) sites. The subdivision retains exact information about missing paths rather than assuming the induced remainder is another Moore graph.

## 3. How to glue the cut back together

Use the core adjacency \(K\) (now also the matrix name), its footprint matrix \(P\) of size \(14\times |Y|\), the boundary adjacency \(B\), the \(Y\)-to-\(Z\) contact matrix \(N\), and the far adjacency \(C\):
\[
A=\begin{pmatrix}K&P&0\\P^\top&B&N\\0&N^\top&C\end{pmatrix}.
\]
First choose one of the five boundary templates. Its singleton multiplicities make \(K^2+K+PP^\top=56I+J\) exact. The equations still to solve, with the same Boolean \(B,N,C\), are
\[
\begin{aligned}
PN&=J, & KP+PB+P&=J,\\
C^2+C+N^\top N&=56I+J, & BN+NC+N&=J,\\
B^2+B+P^\top P+NN^\top&=56I+J.
\end{aligned}
\]
They are necessary and sufficient for the Moore equation with simple diagonal and symmetric adjacency blocks; the diagonal of the equation then enforces degree 57. This suggests solving first for the many 14-coordinate singleton words, but a word table alone cannot guarantee the boundary or far adjacency equations.

There is also a concrete spectral constraint on the far piece. \(P\) has rank 14 since every singleton pool is nonempty. Thus \(PN=J\) implies \(\operatorname{rank}N\le |Y|-13\), and the row span of \(N\) contains the constant vector on \(Z\). The far equation and the cross equation show that \(\ker N\) is a \(C\)-invariant subspace on which \(C^2+C=56I\). In particular at least **\(1779-2r\)** far directions have actual eigenvalue 7 or \(-8\). This is a direct check on a proposed \(C\); it does not assert the existence of such a graph.

## 4. Known control and why the cut would be available at degree 57

The certificate builds the standard Hoffman–Singleton graph using [Hafner's pentagon–pentagram construction](https://doi.org/10.37236/1830), checks every degree and common-neighbor count, and enumerates all **18,000** heptagons without labelling duplication. All have \(r=0\): the decomposition is \(14+35+1\). The unique far vertex is adjacent to all seven pendant-pair boundary vertices, as the degree bound already forces once there is a far vertex. Thus the rigid center of the smaller graph becomes a family of up to 2501 code addresses in the hypothetical larger graph, while the 14-site core is unchanged.

In the degree-57 case there would be heptagons on which to run the test. For a regular graph the [Ihara–Bass trace equation](https://epubs.siam.org/doi/full/10.1137/25M1805862) gives the odd nonbacktracking seventh trace from the recurrence \(U_0=2,U_1=x,U_j=xU_{j-1}-(d-1)U_{j-2}\), summed over adjacency eigenvalues. In girth five every cyclically nonbacktracking closed walk of length seven is a simple cycle: a repetition would split it into two closed nonbacktracking portions of lengths at least five. Using \(57^1,7^{1729},(-8)^{1520}\) and dividing by fourteen gives exactly **123,243,120,000** heptagons conditionally. The construction attempt is to take one of the five templates and solve its joint matrices, not to assume that positive heptagon counts alone imply existence.

Run **node audit.js** for the core dictionary, the Hoffman–Singleton controls and the conditional count.
