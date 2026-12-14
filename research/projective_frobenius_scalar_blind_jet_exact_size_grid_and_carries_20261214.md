# Partial scalar blindness has two distinct precision thresholds

In the [normal-frame jet ladder](https://github.com/eliottcassidy2000/math/blob/62560822b99a794a166e7c31348e8c0bbd5aab1c/research/projective_frobenius_partial_normal_basis_jet_exact_edit_budget_20261214.md), retain a jet modulo \(t^k\) only up to a scalar subgroup of order \(c\mid(q-1)\). Here \(D=p^a\), \(q=p^f\). This adds the scalar subgroup to \(\langle z\rangle(1+t^k R)\). It is a coprime additional factor and acts freely on the orbit set of nonzero vectors: a nonidentity scalar cannot equal a principal unit on any nonzero height. Thus it multiplies every atom by \(c\), dividing each height's stock by \(c\). This extends the [precision-one scalar calculation](https://github.com/eliottcassidy2000/math/blob/4d1eceeb00b24b8460ed611f698f35b85999ebe4/research/projective_frobenius_normal_frame_precision_grid_jump_20261214.md) to every precision.

* **Precision one.** The weights are \(h q^i\), \(i=0,\ldots,D-2\), with \(h=cq\) and common digit cap \(M=(q-1)/c\). The full \(h\)-grid exists exactly when \(c=1\), except that one height alone is always full.
* **Precision two.** The weights are \(h q^i\) on the same range, now with \(h=cp\) and \(M=(q-1)q/(cp)\). The full \(h\)-grid exists exactly when \(c\le q/p\) (again one height is automatic). An extra coefficient changes the size unit to \(cp\) but may leave holes within this grid.
* **Precision at least three.** The full \(cp\)-grid is restored for every scalar subgroup.

For the last assertion, \(j=2\) supplies the first unit \(cp\). At any height \(j\ge3\), write \(m=\min(j,k)\ge3\). If \(q\ge3\), then \(p^{\lceil\log_p m\rceil}\le q^{m-2}\): for \(p\ge3\) use \(p^{m-2}\ge m\); for \(p=2,q\ge4\) use \(4^{m-2}\ge m\). The physical denomination \(cq^{j-m}p^{\lceil\log_p m\rceil}\) is therefore at most \(cq^{j-2}\). The preceding mass \(q^{j-1}-q\) is at least \(cq^{j-2}-cp\): the difference is \((q-c)q^{j-2}-q+cp\ge0\). This is the complete-stock condition. The \(q=2\) case has \(c=1\) and is already covered by the binary jet theorem.

## Exact moves even when the grid has holes

In either of the first two cases when \(M<q-1\), the support is exactly the bounded radix set with digits from 0 through \(M\), and the digit profile at each attained size is unique. A step with \(t\) trailing saturated digits has size increment and least physical edit, respectively,
\[
 h\left(q^t-M\frac{q^t-1}{q-1}\right),\qquad
 h\left(q^t+M\frac{q^t-1}{q-1}\right).
\]
The carry adds one atom of size \(hq^t\) and drops all lower saturated digits; taking prefixes of the named atoms attains the forced lower bound at every step. The maxima occur at \(t=D-2\). When \(M\ge q-1\) the standard bounded-stock criterion gives the complete grid instead, and the sharp prefix/minimax walk applies. In every complete-grid case the full-range worst edit is twice the largest atom minus the unit.

For \(\mathbb F_4\) in relative degree four with all scalars forgotten (\(c=3\)), the exact worst edits across the sorted attainable sizes at precisions one through four are **252, 156, 90, 18**. At precision two, size 18 is still forbidden even though the size unit is six (the radix-four digit 3 exceeds cap 2). Precision three restores that size and the entire multiple-of-six grid. The separate [cumulative-edit example](https://github.com/eliottcassidy2000/math/blob/bf69d002253aa25a0189477d16f6ccd1a1ca3a3a/research/projective_frobenius_partial_normal_basis_jet_exact_edit_budget_20261214.md) shows why worst edits and whole-itinerary costs should not be identified even after fixing the size support.

The three archive comparisons from the jet ladder still distinguish the three parts of this calculation: a marked Collatz clock retains the action, the integral comparison jets retain local precision, and the reconstruction ledger insists on deciding which data were actually kept before interpreting a finite toy. Here the new independent choice is which scalar subgroup remains unobserved.
