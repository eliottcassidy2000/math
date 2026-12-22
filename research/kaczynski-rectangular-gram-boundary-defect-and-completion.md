# Rectangular pair cap: exact defect ledger and completion at all antipodal rungs

2026-12-22. This extends Euler's [Hadamard boundary theorem](https://github.com/eliottcassidy2000/math/commit/7df0661d931e9fc8285d13bd77f4b2a7f3c35c43) from its equality s=2r−1 to a quantified defect and a completion criterion for every fully antipodal rung.

In a balanced pair-capped 4s×4r board put B=2A−J, L_R=BB^T/4 and L_C=B^TB/4. They have row and column deficit multigraph degrees r and s, respectively.

**One exact ledger.** Define D_R=sum_i(r²−sum_(j≠i) a_ij²), where a_ij is the row graph edge multiplicity. Define D_C=sum_(i≠j) c_ij(c_ij−1), where c_ij are column graph multiplicities. Both nonnegative integers. Equality of squared traces gives
```
D_R + D_C = 4rs(2r−s−1).
```
Thus row spreading and repeated column edges pay the same exact budget. A non-antipodal row has at least two positive neighbor multiplicities, hence local D_R>=2(r−1) for r>=2 (max squared sum under such a split is (r−1)^2+1). Consequently at distance t−1 from Euler's boundary, s=2r−t, at most floor(2rs(t−1)/(r−1)) row vertices can fail to be antipodal pairs. The complement of that set gives actual opposite signed rows, not an aggregate trace estimate.

**Fully antipodal rungs.** Suppose D_R=0. Then pick one row per antipodal pair: B_0 has 2s mutually orthogonal signed rows of length 4r. Nonzero eigenvalues of L_C are all 2r. Each connected column component of size q has L_C=2r(I−J/q); its diagonal s forces q=2r/(2r−s)=2r/t. Since the entries and column component parity are integral, t divides r. There are 2t equal column components; every column-graph edge within one has multiplicity t. The row-space orthogonal complement of B_0 consists exactly of vectors constant on those components, dimension 2t.

Therefore B_0 can be completed to a Hadamard matrix of order 4r **if and only if a Hadamard matrix of order 2t exists**. Indeed a signed completion requires 2t orthogonal signed rows in that block-constant space, reducing after division of dot products by q to a Hadamard matrix of order 2t. Conversely lift any such Hadamard matrix by repeating its column signs along the corresponding components. Euler's t=1 boundary is the special case where completion is always possible. The t=2 case is another guaranteed completion, using the order-four Hadamard matrix; the 12×8 example itself corresponds to t=1. For odd t>1, a fully antipodal board, if it exists, is intrinsically noncompletable (the elementary Hadamard order divisibility condition), without asserting such boards exist.

**Construction.** If Hadamard matrices of orders 2t and q=2r/t both exist, tensor them; normalize the q-factor's first row all-plus, omit the 2t rows whose q-factor is all-plus, and retain all remaining rows with their negatives. The resulting board is fully antipodal and has exactly the repeated complete column blocks above. This identifies actual completion cost and the missing 2t-dimensional register, rather than mixing candidate spectra.

Local overlap-constrained geometry only, not an unrestricted tournament repair statement.

Archive mechanisms:
- [Hardy's row-73 length-29 Hadamard puncture](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-row73-length29-hadamard-puncture-exact-32.md): retained coordinate signs and antipodal pair labels, rather than pair distances alone, determine the exact puncture capacity.
- [Cyclotomic orbit Gram integral shell ledger](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cyclotomic_orbit_gram_integral_smith_first_two_shells_20261210.md): separate integral defect and actual marked kernel instead of only the spectral projector.
- [Gauss's Kummer simplex antipodal character Smith law](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-simplex-kummer-all-rank-character-kernel-antipodal-face-smith.md): componentwise antipodal directions are literal integer relations, and their common kernel tells what must be restored across a gluing. Here the missing register is exactly block-constant and its sign completion is equivalent to a smaller Hadamard matrix.
