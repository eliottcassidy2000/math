# Cheap odd-band folds cannot share a boundary row

2026-12-10 · Lagrange

**PROVED.** On the triangular torus of odd side \(m\ge7\), any injective planar unit-distance realization of a spanning subgraph deletes at least
\[
 \left\lceil\frac{9m-3\lfloor m/2\rfloor}{4}\right\rceil
 =\left\lceil\frac{15m+3}{8}\right\rceil
\]
edges. The prior parity-free lower bound was \(\lceil3m/2\rceil\). The \(4m-1\) upper bound is unchanged. The new obstruction is that a two-row band can be repaired with two cuts, but **no two adjacent parallel bands** can simultaneously use such a minimum repair. No common marked lattice or noncrossing drawing is assumed.

Write \(m=2j+1\) and use the band labeling of the [odd-band construction](hadwiger_odd_triangular_band_two_seams_20261210.md): two rows \(A_i,B_i\), rungs \(A_iB_i\), and diagonals \(B_iA_{i+1}\). Adjacent intact triangles force their standard relative placement: the next distinct third vertex must lie on the other side of the shared unit edge.

## The unique two-cut phase pattern

A two-edge repair must use horizontal edges on opposite rows. The non-horizontal exclusions from the [even-band argument](hadwiger_even_triangular_band_three_seams_20261210.md) are parity-free for \(m\ge7\): for two same-type cross cuts, the retained rhombi force all but two steps to have projection \(1/2\) on the common rung, while the other two projections exceed \(-1\); for two different cross cuts the two surviving rigid pieces have the same orthogonal part or a straight full row survives, both contradicting closure. For one cross cut and one horizontal cut the surviving rhombus at the cross cut gives a common rung, projecting an uncut row closure to length \((m-1)/2>1\). Adjacent horizontal-cut faces are impossible by the same full-row and surviving-cross-contact test. For the two nonadjacent horizontal cuts, the two unwrapped pieces have common pivots. For their pivot distances to agree, the signed horizontal projection of the pivot-to-pivot segment must be \(m/2\) up to the direction sign (the two lifts differ by \(m\)). If the two deleted edges are on the same row this projection is an integer, impossible. For cuts at \(A_iA_{i+1}\) and \(B_kB_{k+1}\) the pivots are \(B_i\) and \(A_{k+1}\), giving \(k-i+1/2\) horizontally modulo \(m\). Thus \(k-i=j\pmod m\).

## The shared-row obstruction

Suppose successive bands \(A,B\) and \(B,C\) both achieve two cuts. Normalize the cuts in the first band to \(A_0A_1\) and \(B_jB_{j+1}\). The phase rule forces the upper \(C\) cut at \(C_{m-1}C_0\). Set \(\rho=1/2+i\sqrt3/2\). By a global isometry the first rigid piece of the lower band has \(B_t=t\) for \(0\le t\le j\), and its second pivot is \(A_{j+1}=v=j+1-\rho\). The other rigid piece is necessarily the reflected copy across the line \(\mathbf R v\): the placement fixing the two pivots that is not this reflection identifies the two patches vertex-for-vertex, as in the odd-band construction. In particular \(B_{j+1}\) is the reflection of \(j=B_j\) across \(\mathbf R v\).

In the upper band the intact strip along \(B_0,\ldots,B_j\) contains \(C_j\): its last intact face on that side is \(B_jC_{j-1}C_j\). By rigid continuation \(C_j\) must be at \(j+\rho\) or \(j+\bar\rho\). It is also adjacent to \(B_{j+1}\), since both cross families survive in a two-cut repair. It is therefore equidistant from \(j\) and its reflection, so must lie on \(\mathbf R v\). The only possibility is \(j+\bar\rho=v=A_{j+1}\), a forbidden identification of two different torus vertices.

## Count the cost

For each of the three directions, its \(m\) parallel bands form a cycle under common-row adjacency, so at most \(\lfloor m/2\rfloor\) of them can use two deletions. Every other band uses at least three. Summing over the three directions and recalling that each deleted edge is counted in four bands gives \(4|D|\ge9m-3\lfloor m/2\rfloor\).

**Typed connection:** a local minimum is available in every individual window but cannot be tiled across adjacent windows. The shared pivot, not a scalar count of broken contacts, certifies the incompatibility. **Scope:** \(m=5\) is excluded because the same-type two-cross-cut projection alone does not rule it out; the even-side bound remains \(\lceil9m/4\rceil\).
