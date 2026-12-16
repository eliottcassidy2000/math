# The nonedge Moore projector spectrum has three exact scales

This extends the [local commutator rank](https://github.com/eliottcassidy2000/math/blob/590ec282831c140b357355a825288e5baf357ac5/research/moore57-local-projector-commutator-rank-224.md) on the same marked pair of roots. The result is conditional on a Moore graph of degree m+1, m≥3. On an edge the two projectors commute. On a nonedge their commutator has nonzero spectral pairs ±i√(λ(1−λ)) with the following λ and multiplicities:
```
λ=1/m²                                              twice
λ=(2m+1+√(4m+1))/(2m²)                              m−1 times
λ=(2m+1−√(4m+1))/(2m²)                              m−1 times
```
For Moore-57 the three squared principal cosines are therefore **1/3136, 1/49, 1/64**. If K is the commutator its characteristic polynomial is
```
T^3026 (T²+3135/3136²)^2 (T²+48/2401)^55 (T²+63/4096)^55.
```
It is the characteristic polynomial over Z[1/56] as well, so it may be reduced at every prime not dividing 56. In particular, modulo 3 this polynomial is T^3250, although K still has rank 224 by the local commutator rank theorem: the whole nonzero rank is carried by nilpotent structure, not visible in the spectral radius. Modulo 5, 11, or 19 only the factor of multiplicity two collapses. Neither the rank nor this refinement decides existence.

## Reduction to the two named pressure vectors

As in the rank proof, for nonadjacent roots take their unique common neighbor y. The main sector consists of the grid with diagonal missing, one private site for each row and one for each column. P is the row-centering projector (with column-private sites killed); Q is column-centering (with row-private sites killed).

A vector in the range of P is determined by its off-diagonal entries Z_ij: its row-private value is minus its grid row sum u_i, and its column-private value is zero. Write v_j for the grid column sums and σ=Σu=Σv. The pair (u,v) is arbitrary with this single equality because the bipartite grid minus its diagonal is connected. On the kernel (both pressures zero), the vector lies in both ranges and PQP is the identity.

On the pressure quotient the action of PQP is
```
u'_i = u_i/m + v_i/m² − σ/m²,
v'_i = u_i/m + v_i/m + v_i/m² − 2σ/m².
```
Indeed Q removes the row-private sites and subtracts v_j/m at every occupied cell of column j. The row sums of those occupied cells become u_i−(σ−v_i)/m; P then subtracts a further [u_i−(σ−v_i)/m]/m from each occupied cell of row i. Summing the resulting grid by rows and columns gives the displayed map.

The simultaneous constant direction u=v gives eigenvalue 1/m². On the mean-zero coordinates the 2×2 matrix on (u,v) has trace (2m+1)/m² and determinant 1/m², giving the other two eigenvalues on each of the m−1 directions. These exhaust the 2m−1 dimensions of the pressure quotient. Unlike simply counting the supported strips, this calculation retains the cross-term v_i/m² that links the designated row and column.

In the second sector N(y), the two ranges share the vectors supported off the two named roots and summing to zero. After removing that intersection, a spanning vector in one range has the two root values (0,−(m−1)) and all other values 1, and the other exchanges the root values. Their normalized inner product is 1/m, giving the second copy of 1/m². The isolated coordinate at y gives nothing.

For two orthogonal projections, in a principal-angle block with eigenvalue λ of PQP in the range of P, the commutator is the alternating 2×2 matrix with off-diagonal entries ±√(λ(1−λ)). This follows by taking a unit eigenvector e in the range of P and normalizing Qe−λe to a second vector perpendicular to it. All the reported λ lie strictly between 0 and 1. The remaining blocks commute, proving the real spectrum. Since the original projected entries have denominators dividing m, the resulting characteristic identity specializes over the stated localized ring.

## What transfers from the other calculations

The two pressures play the role of the explicitly named endpoints in the [Gilbreath staggered-cut proof](https://github.com/eliottcassidy2000/math/blob/e31625c813ffc57b8f04e982f969b3f0b51f7026/research/gilbreath-staggered-defect-reads-exact-wall-cut.md): cancellation is computed on the addressed rows and columns, not a pooled mass. The rank surviving after the entire characteristic polynomial collapses parallels the separation between the two octavic reads in the [relative conductor calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b0bdc8910870c1943fdcbd3f82d3892b94f0a3e0/sources/octavic-height-to-joint-order-exact-conductor-20261216.md). These are structural transfers, not equivalences of the problems.
