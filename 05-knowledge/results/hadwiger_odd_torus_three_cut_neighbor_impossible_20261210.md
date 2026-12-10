# A two-cut triangular band needs four cuts in either neighboring band

2026-12-10 · Lagrange

**PROVED.** In an injective planar unit-distance realization of a spanning subgraph of the odd side-\(m\) triangular torus, \(m\ge5\), either band neighboring a two-cut band needs at least **four** deletions among its own edges. In particular the torus requires at least \(\lceil9m/4\rceil\) deletions. This matches the [even-side lower bound](hadwiger_even_triangular_band_three_seams_20261210.md); it is not an exact torus answer. The construction with \(4m-1\) cuts remains the upper bound. This argument allows arbitrary injective planar placements, not just triangles placed in one common lattice.

## One crack, two cuts

Let \(m=2j+1\), \(\rho=(1+i\sqrt3)/2\). In the [forced two-cut configuration](hadwiger_odd_torus_incompatible_minimal_bands_20261210.md) normalize its rows \(A,B\) so that their missing horizontal edges have indices \(0,j\), and \(B_i=i\) for \(0\le i\le j\). Set \(v=j+1-\rho=A_{j+1}\) and let \(R\) reflect across \(\mathbb Rv\). Then \(B_{m-i}=R(i)\) for \(1\le i\le j\). Consider the next row \(C\), using \(r_i=B_iC_i,\ d_i=B_{i+1}C_i\), and write \(c_i=C_iC_{i+1}\).

The [two crack packets](hadwiger_odd_torus_no_232_band_pattern_20261210.md) require one deletion in each of
\[
 \{c_{j-1},r_{j-1},d_{j-1},r_j,d_j\},
 \qquad
 \{c_j,r_j,d_j,r_{j+1},d_{j+1}\}.
\]
If just one edge is deleted in their union it must be \(r_j\) or \(d_j\). We show the single deletion is impossible. Take \(r_j\) absent. The two right-side faces \(B_{j+1}B_{j+2}C_{j+1}\) and \(B_{j+1}C_jC_{j+1}\) are intact. Since equilateral completions along a common edge must occupy distinct points, they force \(C_j\) to be \(R(j+\rho)\) or \(R(j+\bar\rho)\). The latter is \(v=A_{j+1}\), excluded by injectivity. The intact face \(B_{j-1}B_j C_{j-1}\) pins \(C_{j-1}\) to \(j-1+\rho\) or \(j-1+\bar\rho\). The edge \(c_{j-1}\) is retained, so one of those candidates must be at distance one from \(R(j+\rho)\).

Put \(w=i\sqrt3\). The forced position is \(v+R(w)\), and the left candidates are \(v-1+w\) and \(v-1\). Directly from \(R(z)=(v/\bar v)\bar z\) one gets
\[
 \Re R(w)=-\frac{6m}{m^2+3},\qquad |R(w)-w|^2=\frac{12m^2}{m^2+3}.
\]
The squared distances in the two tests, minus one, are respectively
\[
 |1+R(w)-w|^2-1=\frac{12m(m-1)}{m^2+3},
 \qquad
 |1+R(w)|^2-1=\frac{3(m-1)(m-3)}{m^2+3}.
\]
They are both positive. The option with only \(d_j\) deleted is the mirror argument: reflection interchanges \(B_j,B_{j+1}\) and \(B_{j-1},B_{j+2}\), and the roles of \(C_{j-1}\) and \(C_{j+1}\). So the crack-packet union demands two deletions even when a single edge hits both packets.

## A disjoint kink and a cyclic charge

The kink packet \(\{c_{-1},r_{-1},d_{-1},r_0,d_0\}\) also demands a deletion: otherwise the three intact equilateral faces along \(B_{-1},B_0,B_1\) straighten that noncollinear triple. It is disjoint from the crack-packet union for \(j\ge2\). Adding the already-missing \(B_jB_{j+1}\) gives four deletions in band \(B,C\). Reversing the three rows and indices proves the same for the other neighbor of a two-cut band.

In each direction its parallel bands form a cycle of length \(m\). Each cost-two letter sends a charge of \(1/2\) to each neighboring letter; those neighbors all cost at least four, so their excess over three covers the charge. Thus total cost is at least \(3m\) in each direction. Counting each torus edge four times gives \(4|D|\ge9m\). Furthermore, on an odd cycle a direction with a two-cut band has total at least \(3m+1\): equality in charging and the presence of a two would force alternating two and four around the whole cycle.

## Closing the five-column exception

The only exclusion in the inherited two-cut classification that used \(m\ge7\) was the case of two cuts of the same cross type. For \(m=5\) interchange rungs and diagonals if necessary, so the cuts are diagonals. The five intact rungs and both complete horizontal rows force a common unit rung vector \(u\) by the equilateral-rhombus argument. In coordinates with \(u=(1,0)\), the three steps having an intact diagonal are \((1/2,\pm\sqrt3/2)\). Their sum is \((3/2,\ell\sqrt3/2)\), where \(\ell\in\{-3,-1,1,3\}\). If \(|\ell|=3\), its length exceeds two, so the two remaining unit steps cannot close the row. If \(|\ell|=1\), the two unit vectors that sum to its negative are uniquely the unordered pair
\[
 (-1,0),\qquad (-1/2,-\ell\sqrt3/2).
\]
The step \(-u\) identifies its destination with an opposite-row rung neighbor: for example, if the steps are read on \(B\) and \(u=B_i-A_i\), then \(B_{i+1}=B_i-u=A_i\). This contradicts injectivity. All other parts of the odd classification apply: a same-row double horizontal cut requires an integer horizontal projection equal to the half-integer \(m/2\); the adjacent, mixed, and distinct cross-type cases are excluded as in the [even-band argument](hadwiger_even_triangular_band_three_seams_20261210.md).

With \(j=2\), the kink indices are \(4,0\) and the crack indices are \(1,2,3\), still disjoint. Thus the four-cut neighbor theorem includes \(m=5\), giving a lower bound of 12 there.

**Hostile boundary.** A shared deleted cross edge hits both old crack packets, so a set-cover argument using only their supports does not prove the new result. The retained horizontal edge measures the relative phase of the two remaining equilateral patches and rules out exactly that alias. Neither the directional equality word (all threes) nor the lower bound is asserted to be geometrically attainable.
