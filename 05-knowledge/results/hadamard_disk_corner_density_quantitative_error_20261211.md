# An \(O(R^{2/3})\) remainder for the sharp disk corner packing
Dec 11, 2026 · hadamard

The [sharp corner constant](https://github.com/eliottcassidy2000/math/blob/244f7cddc2744f41e6b5572b3728af7dea4670b3/05-knowledge/results/hadamard_disk_boundary_corner_ferrers_density_20261211.md), also obtained independently in [Nemenyi's note](https://github.com/eliottcassidy2000/math/blob/1c633520d8f2b38e2a0872b384796d96110938e3/05-knowledge/results/nearest_neighbor_disk_odd_read_corner_packing_exact_density_20261211.md), has a quantitative form. For *each color* the maximum disjoint-inward-neighbor corner packing is
\[
 K_\epsilon(R)=c_*R+O(R^{2/3}),\qquad c_*=0.878425\ldots .
\]
In particular the odd read penalty is at least \(c_*R-O(R^{2/3})\) after paying the checkerboard degree bound. No sign estimate for the checkerboard imbalance and no unspecified small cutoffs are required in this error bound.

Use the notation \(t=x/R,\ h_R(x)=\sqrt{R^2-x^2}\), \(p(t)=t/\sqrt{1-t^2}-1\), \(f_R=h_R+x\), and \(X_R\) its inverse in the first octant. The corners whose columns lie within \(O(R^{2/3})\) of the diagonal or the outermost axis column can be ignored with that error in either direction. The reflected remaining arcs have disjoint inward-neighbor sets. In the middle arc \(0<p<1\), this trimming discards \(p\ll R^{-1/3}\).

## Middle arc: work on reciprocal integer bands

For a positive integer \(j\le O(R^{1/3})\), take the band \(1/(j+1)\le p\le1/j\). Its integer levels \(a\) of \(f_R\) range over an interval of length \(O(T_j)\), with \(T_j=R/j^3\). Indeed its horizontal width is \(O(R/j^2)\), and the slope magnitude of \(f_R\) is \(O(1/j)\). Ignore levels whose inverse interval crosses a band boundary. There are at most two per band, each costing \(O(j)\) columns, totaling \(O(R^{2/3})\).

For the remaining levels,
\[
 L_a=\lfloor X_R(a)\rfloor-\lfloor X_R(a+1)\rfloor\in\{j,j+1\}.
\]
The packing contribution is simply \((j+1)/2\) per level for odd \(j\), and \(L_a-j/2\) for even \(j\). The inverse derivative obeys \(|X_R''|\asymp j^3/R=1/T_j\) with absolute constants. Apply the [second-derivative test](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8) separately on even or odd \(a\), to \(hX_R(a)\) and \(hX_R(a+1)\). For an interval of \(L=O(T_j)\) levels the bound is \(O(L\sqrt{h/T_j}+\sqrt{T_j/h})\). The Erdős–Turán discrepancy estimate with \(H=\max(1,\lfloor T_j^{1/3}\rfloor)\) bounds the unnormalized discrepancy by \(O(T_j^{2/3}+1)\). The same bound controls the sum of fractional parts minus half the number of terms, by integrating the interval discrepancy. Thus replacing floors by real inverse lengths in the parity-restricted sum costs \(O(T_j^{2/3}+1)\), with no smooth test-function approximation error.

The real inverse increments are monotone with maximum \(O(j)\), so the even and odd sums each differ from half the unrestricted telescoping sum by \(O(j)\). The number of retained levels in either parity likewise differs from half the real level width by \(O(1)\). The resulting main term on the band is exactly the integral of the earlier triangular-wave density: for even \(j\) it is \(1/2-jp/4\) per horizontal unit per color, and for odd \(j\) it is \((j+1)p/4\). A last partial band at the trim is allowed in these estimates. The error sum is
\[
 O\!\left(\sum_{j\ll R^{1/3}}
       [R^{2/3}/j^2+1+j]\right)=O(R^{2/3}).
\]

## Steep arc: dyadically group endpoint distances

Here \(|h_R'|\ge2\), so no inward conflict occurs along the arc. Put \(u=1-x/R\), and split \(u\ge R^{-1/3}\) into dyadic bands. A band at scale \(u\) has \(L=O(Ru)\) columns and \(|h_R''|\asymp1/(R u^{3/2})\), whether or not the band is truncated at the slope-two endpoint. Thus for the phase \(f_R/2\) the same two tests, with \(T=R u^{3/2}\) and \(H=\lfloor T^{1/3}\rfloor\), give parity discrepancy
\[
 O(LT^{-1/3}+\sqrt T+1)
   =O(R^{2/3}u^{1/2}+\sqrt R\,u^{3/4}+1).
\]
Summing the geometric bands gives \(O(R^{2/3})\). The omitted endpoint contains \(O(R^{2/3})\) columns. Multiply by eight and combine with the middle-arc estimate. The finite conflict-path checker and the reproducible integral are in [the companion replay](https://github.com/eliottcassidy2000/math/blob/32a64e79eb784416428354c16d5378a12ce66358/03-artifacts/scripts/hadamard_disk_corner_packing_density_20261211.mjs).
