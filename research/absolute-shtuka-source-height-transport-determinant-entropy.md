# The source height budget is constrained transport entropy

This follows the [ordered defect source ledger](./absolute-shtuka-source-step-defect-order-and-marked-global-gap.md) into the actual formal definitions. Source checked at [Lean M64137, lines 138–181](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M64137.lean#L138-L181), [M32461, lines 46–54](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M32461.lean#L46-L54), and [M60324, lines 39–57](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M60324.lean#L39-L57).

## What the Lean statements say

For the **one named integer matrix** v, `w492976 v sh w` says w≥0, w is supported where v is nonzero, every row of w sums to 1, and the column sums are the prescribed sh. The cost `w082968 v w` is Σ w_ji log|v_ji| − Σ w_ji log w_ji. Thus a row is a probability distribution, not a matching selected independently at each prime.

In `M32461.w626813`, v is actually the augmented matrix [I|v], and sh consists of the dimensions of the initial coordinate slices and the **successive increments of the specific ordered join chain**. The height field bounds the sum of the prime-priced successive defects by one feasible transport's cost. In `M64137.w988133.star`, the prescribed sh instead comes from a subgradient of the real functional `J` in the shift coordinates, and the left side is a finite prime sum of gaps between J and local Δ. The earlier `M60324.w233922` passage to the limit keeps the matrix and the support fixed. It extracts w in the compact cube [0,1]^(rows×columns), retains the column sums, passes the pointwise subgradient inequalities to the limit, and uses continuity of the cost to remove the additive error. It does not manufacture a feasible starting transport or prove the arithmetic height axiom from compactness.

## Classical exact model

Take rational subspaces of Q^r with their saturated Z^r lattices, and let every initial coordinate slice be zero or its entire coordinate line. If the join reaches full rank, the retained columns B are the initially present identity columns followed by the original rank-increasing marked columns. All other sh are zero, and the retained sh are one. Thus nonzero entries of w reduce exactly to a doubly stochastic matrix on the support of B. As proved in the ordered ledger, the prime-priced saturation budget is log|det B|. The following is an independent proof that the right-side budget covers it in this classical model.

On supported permutations π give probability proportional to ∏_i |B_i,π(i)|. Its row-by-column marginals form a feasible w. The finite Gibbs identity gives
```
log per |B| = Σ w_ij log |B_ij| + H(π).
```
The permutation entropy is at most the sum of its row entropies by entropy subadditivity. Hence
```
log |det B| ≤ log per |B| ≤ Σ w_ij log |B_ij| − Σ w_ij log w_ij .
```
For this w the difference on the right splits **exactly** into the sign-cancellation loss log(per|B|/|det B|) and the total dependence among the row choices, Σ H(π(i))−H(π). A signed perfect-matching board therefore needs both the actual matrix signs and the joint matching law. The feasible transport alone has forgotten both. There is no need to switch determinant bases, prime frames or original columns to make this inequality work.

In the 2-by-2 all-supported case, let x=|B_11B_22| and y=|B_12B_21|. Optimizing the source right side over its only degree of freedom gives 2 log(√x+√y), while the actual marked lattice bill is log|det B|. The two matching products have absolute values x,y, but the determinant is x+y or |x−y| depending on the signs. For example [ [2,1],[1,1] ] and [ [2,1],[−1,1] ] have identical supports, absolute entries, and entropy ceilings, yet have index 1 and 3 respectively. This gives a literal switch in the marked rank-two board. It is a reconstruction of the ordinary lattice sector, not a deduction of the measured mixed-characteristic case or a proof of the headline claims.
