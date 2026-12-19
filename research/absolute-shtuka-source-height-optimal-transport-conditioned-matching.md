# The optimal ordered-height transport is an independent sampler conditioned on a matching

In [Hadamard’s ordered-height source comparison](./absolute-shtuka-source-height-transport-determinant-entropy.md), hold the one marked square matrix B fixed, and let W_* maximize the supported doubly stochastic cost
```
F(W)=Σ_ij W_ij log|B_ij| − Σ_ij W_ij log W_ij .
```
Assume the support has a perfect matching. The exact optimizer yields a simpler interpretation of the gap than choosing Gibbs marginals as a feasible, possibly nonoptimal transport. Independently sample one column per row with law W_*. Conditional on getting a permutation, the resulting law is **exactly** the weighted Gibbs matching law for |B|. Hence
```
F(W_*)−log|det B|
 = −log Pr_{W_*}(no column collision)
   −log |E_{Gibbs}(signed determinant parity)|
```
when det B≠0. A singular determinant has zero net signed matching probability. In particular even before sign cancellation, the optimized entropy budget accounts precisely for a collision probability, not just an unspecified upper error.

## Remove positions that cannot participate

Let E be the union of supported perfect matchings. Every doubly stochastic transport is supported on E: use the decomposition into permutations, obtained by Hall's condition on the positive support and subtracting a maximal weighted matching repeatedly. Conversely the average of all supported permutation matrices is positive at every position in E. Strict concavity of row entropy gives uniqueness of W_*. If an eligible entry were zero at the maximizer, mixing in a small part of that positive average would gain order −ε log ε at zero and change existing positive entries by only O(ε). So W_* is positive throughout E.

At an interior optimum the derivative is in the span of the row and column constraints. This is ordinary annihilator linear algebra, valid even when the coefficient constraints are redundant or the support has several components. Thus on E there exist positive r_i,c_j with
```
W_*ij = r_i |B_ij| c_j.
```
Outside E, both W_* and the effective matrix obtained by deleting unusable entries are zero. Deleting those entries does not change either determinant or permanent because they occur in no supported term.

## Exact probabilities and the gap against Gibbs marginals

Let Z be the matrix W_* with the original entry signs of B. Since all row and column sums are one,
```
F(W_*)=−Σ log r_i−Σ log c_j,
det Z = exp(−F(W_*)) det B.
```
Each supported permutation has independent-row probability exp(−F(W_*))∏_i |B_(i,π(i))|. Summing gives the collision-free probability per W_*, and conditioning gives Gibbs. Signed parity means sgn(π)∏_i sgn(B_(i,π(i))), so the signed success difference is precisely det Z.

There is also an exact refinement of the earlier feasible Gibbs bound. Write A for the row marginals of the Gibbs matching law Π, and H for Shannon entropy. For any feasible W, cancellation of the row and column scaling terms shows
```
F(W_*)−F(W)=Σ_i KL(W_i || W_*i).
```
The event cost also obeys the information decomposition
```
−log Pr_{W_*}(no collision)
 = D(Π || ⊗_i W_*i)
 = [Σ_i H(Π(i))−H(Π)] + Σ_i KL(A_i || W_*i).
```
Thus the exact slack beyond the Gibbs-marginal certificate is a sum of row divergences to the optimizing transport. Neither fitting row marginals alone nor dropping the actual entry signs recovers the determinant bill.

## Equality and the sign register

For a nonsingular B, equality between the optimized budget and the marked determinant is possible **exactly when the supported perfect matching is unique**. In that case the effective transport is a single permutation and there is no sign mixing. Conversely collision-free probability one requires every column to have at most one positive row (two positive rows would choose it together with positive probability). Column and row sums then force a permutation support.

The sign loss alone vanishes iff every supported permutation has identical signed determinant parity. Relative to a fixed matching it suffices to check every accessible alternating cycle: changing the matching along a cycle with k rows contributes the permutation factor (−1)^(k−1) times the product of its old and new edge signs. Every second matching differs by disjoint such cycles, so equality on individual cycles is necessary and sufficient. This retains a circuit read distinct from the doubly stochastic scaling.

The [rank-two Plücker obstruction](./absolute-shtuka-rank-two-synchronized-quota-plucker-obstruction.md) likewise needs signs of terms, not just valuations. The [joint-image moment rule](./absolute-shtuka-affine-branching-quotient-joint-image-moments.md) illustrates why a joint event cannot in general be priced by independent marginals. The [source’s ordered original-column defect](./absolute-shtuka-source-step-defect-order-and-marked-global-gap.md) is why B is fixed here. This calculation reconstructs the ordinary square determinant sector only; it does not prove the arithmetic height axiom.
