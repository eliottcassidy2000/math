# When the source height optimizer really survives a limit

The [pinned Lean limit comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/18238a88ef1c1bee3bcf6d22d488a688757b8d82/sources/heraclitus-project-zeros-canonical-height-transport-and-limit-gap.md) preserves feasibility, not optimality, at a nonsmooth limit. Here is a positive criterion specific to the same supported entropy objective. **If the limiting real shift functional is differentiable at the marked shift, the optimal transport and its optimal value do survive.** There is a quantitative version using only a small neighborhood of the marked shift.

## Repairing the column masses without changing the board

Write W(s) for the row-stochastic matrices supported on the same integer board, with column-mass vector s, and H(w) for the actual Lean objective (entry log plus row entropy). For any feasible s,t and any w∈W(s) there is w'∈W(t) satisfying
```
||w−w'||₁ ≤ (m−1)||s−t||₁
```
where m is the number of columns. To construct it, choose any feasible target board and, separately in each row, route the differences from donor columns to recipient columns. This gives a directed flow on columns with arcs labeled by their original row. Remove cycles, then decompose the remaining flow into simple paths from excess to deficient columns. Run only these moves on the original board. Each donor in each row sends no more than its original difference, so every entry remains nonnegative; each move preserves its row sum and stays within the support. The total path mass is half the column error in ℓ¹; each path has at most m−1 arcs and each move alters two entries.

The max H(w) over W(s) is therefore continuous in all feasible s, including boundary points where some supported moves become impossible. More quantitatively, let L be the largest absolute entry log on the support, M the number of allowed entries, and δ=(m−1)||s−t||₁. For δ≤1, the value difference is at most
```
δ [ L + 1 + log(M/δ) ].
```
Indeed perturbing a [0,1] coordinate by d changes −x log x by at most d log(1/d)+d, and Jensen sums this error across entries. Apply the repair in both directions. The optimizer is unique by strict concavity of entropy on a nonempty fiber; compactness and this value continuity force optimizer convergence too.

## Apply this to actual shift subgradients

Let the shift functions J_j converge pointwise near β₀ to J, with J differentiable there. For each j use any feasible column mass s_j that is also a subgradient of J_j at β₀, as in the [source height crosswalk](./absolute-shtuka-source-height-transport-determinant-entropy.md). The feasible mass vectors lie in a fixed compact polytope. Every cluster point is a subgradient of J at β₀ by passage to the pointwise inequalities. Differentiability forces all cluster points to be ∇J(β₀), so the convergence above applies. This works even if each J_j has a range of admissible subgradients: *every* choice has the same limit, and the maximizing transports converge as well.

If the pointwise approximation is bounded by ε uniformly on the coordinate segments of radius h through β₀, and ∇J is L_J-Lipschitz along those segments, compare the subgradient inequality on β₀±h e_i. It gives ||s_j−∇J(β₀)||∞ ≤ 2ε/h + L_J h/2. In particular with h comparable to √ε and fixed board, the optimal value converges at O(√ε log(1/ε)). This removes the compactness-versus-optimality gap at smooth marked shifts; it does not prove smoothness for the actual source path, nor the mixed-characteristic height inequality.
