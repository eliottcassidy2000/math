# At a locked band edge, the first two jets recover the marked energy circle

The [mixed-jet gap product](https://github.com/eliottcassidy2000/math/blob/92555c053a7d3be0991c9d31f36474a33e7d699a/research/tournament-clock-hidden-mass-mixed-jet-order.md) distinguishes sides from diagonals on the uniform eight-clock. Here the same read recovers a whole labeled circle with nonuniform positive weights, even when all pole values are blind, and works at a closed or open band edge.

Let x be a real locked solution at λ₀>0 with band-edge multiplier μ=±1 and a nonempty set of marked zeros. Use normalized unit off-diagonal, positive masses m_j, and x_(j+p)=μx_j. Put A_i=x_(i+1) at marked zero i. Give the space between consecutive marks weight equal to the sum of m_j x_j² there. Each interval weight is positive, and squares are periodic. Let E be the total circle weight and E_ij the directed arc weight from i to j, so E_ij+E_ji=E.

For an open Dirichlet gap from i to j, differentiate the solution started with x_i=0 and fixed x_(i+1)=A_i. If y is the derivative, subtraction of the two recurrences gives
```
(x_k y_(k+1)−x_(k+1)y_k) − (x_(k−1)y_k−x_k y_(k−1)) = −m_k x_k².
```
Sum to j−1, use x_j=0 and x_(j−1)=−x_(j+1), and divide by A_i. Thus the gap continuant derivative is E_ij/(A_i A_j), using the actual continued amplitude A_j if the gap wraps.

Let J_i be the first Taylor coefficient of the trace response per unit mass switch at i, and J_ij the second coefficient of the mixed trace response for unit switches at i,j. The gap product gives
```
J_i  = −λ₀ E/(μ A_i²),
J_ij = λ₀² E_ij E_ji/(μ A_i² A_j²),
μ J_ij/(J_i J_j) = d_ij(1−d_ij),     d_ij = E_ij/E.
```
The first responses never vanish. The last expression is strictly increasing on 0≤d≤1/2, so it gives the unoriented normalized arc distance. Equivalently it is the effective resistance of the weighted circle after its circumferential resistance is normalized to one: the two arcs are parallel paths. The marks recover normalized gap energies, not the individual masses or the original geometric lengths.

## Recover the physical order with one anchor and one pivot

Choose one mark as origin. The n−1 pair readings from it give every radius r_i in (0,1/2]. The antipodal mark, if present, needs no side bit. For all other marks the unknown choice is ±r_i. A pair between two nonantipodal marks supplies exactly their relative side: on the same side their distance is |r_i−r_j|, on opposite sides it is min(r_i+r_j,1−r_i−r_j), which is strictly larger. Thus a pivot compared with every other nonantipodal mark determines the cyclic order and all gaps up to reflection, using at most 2n−3 pair readings for n≥2. In the abstract distance model after the anchor reads, the extra comparisons must connect the side-bit graph, so n−2 extra readings are necessary when there is no antipode and no additional information. This is a reconstruction from exact responses, not a claim that anonymous scalar trace measurements provide the named switches.

The [gap-closure budget](https://github.com/eliottcassidy2000/math/blob/921870560e4318fc72baf6dfe18e332a7595c2dc/research/cauchy-dark-clock-band-edge-closure-positive-mass-budget.md) keeps the transverse shear of the same marked line. This keeps another register, the cyclic energy arrangement, which survives the shear ambiguity. Neither identifies arithmetic Frobenius.
