# An incidence forest decodes Hall leakage at arbitrary row arity

The [two-parent forest decoder](https://github.com/eliottcassidy2000/math/blob/f5fcaf3506286b0147572a2ac37b4b90c175a98e/research/erdos600_hall_width_one_forest_exact_two_state_20261214.md) keeps one signed boundary price and one negative-direction flag. Here this extends to arbitrarily high-valence rows, provided the **bipartite row–parent incidence graph is a forest**. The primal graph can contain cliques of unbounded order. No balance gauge, bounded row size, global alphabet, or rank enumeration is needed in the solver. One trial makes a linear number of rational-arithmetic operations in the incidence size.

Let (E(x)=sum_e|sum_v a_{ev}x_v|+sum_v d_v|x_v|) and (M(x)=sum_v m_v|x_v|), where data are rational, (d_vge0) and (m_v>0). Edges of the incidence graph are exactly the nonzero coefficients. Fix a rational trial λ and test for a vector with (E-lambda M<0). Root each incidence component at a parent vertex. Every directed boundary message is either a negative direction when its boundary parent is pinned to zero, or an attained scalar cost γ|t| at any given boundary value t. A negative zero-boundary direction extends by zero outside the relevant subtree.

## The row-of-any-arity rule

Suppose a row receives parent value t with coefficient a, and has child parents v_i with coefficient b_i≠0. Assume the child branches have no negative zero-boundary flag and report costs γ_i|x_i|. Put z_i=b_i x_i and ρ_i=γ_i/|b_i|. The row message is the infimum of
```
|a t+Σ_i z_i|+Σ_i ρ_i |z_i|.
```
If there are no children, this is |a t|. Otherwise write ρ for the smallest ρ_i and σ for the second smallest, taking σ=+∞ for one child. If either ρ<−1 or ρ+σ<0, the row gives a strict negative direction at t=0. In the first case use only a cheapest child. In the second use equal and opposite amounts at the two cheapest children. In each case take the descendants that attain the child messages.

If neither inequality holds, fixing (z=sum_i z_i) gives **exactly** the minimum ρ|z| for the child sum. Paying at a cheapest child attains it. For the lower bound, if ρ≥0 use the triangle inequality. If ρ<0, only the cheapest child can have negative cost and all others have penalty at least −ρ. Thus the total cost is at least ρ(|z_1|−Σ_(i>1)|z_i|)≥ρ|z|, using the reverse triangle inequality and the negative sign of ρ. Consequently the row message is
```
γ|t|,    γ=|a| min(1,ρ).
```
If ρ≤1, set z=−at and use a cheapest child; otherwise set z=0. This remains valid at ρ=−1 and ρ+σ=0: no unbounded negative direction is created at equality and the stated finite minimizer works.

Only the two smallest adjusted child prices matter. For example with ρ_i=−1/2,3/4,5/4 and a=2 the row sends slope −1. Replacing 3/4 by 1/4 gives a negative direction at zero boundary even though each child tested alone is bounded. This is the new multi-parent failure mode: cancellation between two costly subtrees matters and the cheapest *individual* price alone misses it.

## Variable and component rules; exact bit complexity

At a parent vertex v, add ((d_v-lambda m_v)|x_v|) and all child row messages. With no flag this gives one scalar price (alpha_v=d_v-lambda m_v+sumgamma_e); no minimization at that boundary is performed yet. Any descendant zero-boundary flag is conclusive, since the resulting negative witness can be extended by zero. At a root, (alpha_v<0) is a negative trial witness obtained by taking x_v=1, and absent any flag and negative root the trial cannot win.

Store child indices and routing choices to reconstruct the trial witness. Products of ratios along tree paths have polynomial bit length. For a fixed trial, the scalar recurrences only add, scale by input rational numbers, and select branches; expansion into the subtree's disjoint terms bounds the total rational bit length polynomially in the input and trial bits. The exact optimum is a rational number with polynomial bit length by the [general active-minor certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md): in a sign chamber an extremal point has a linear system with rational coefficient height bounded by the input, so Cramer's rule bounds its coordinates and derived ratio. Use strict trial bisection with a feasible upper witness to below rational separation, then evaluate that witness exactly. This is exact polynomial bit time. For each trial, the number of arithmetic operations is linear in the incidences, since each row requires only finding two minimum prices.

The result is about the **incidence** graph, not the primal clique graph; it includes a single row of arbitrary arity as the simplest case. The [width-two hardness example](https://github.com/eliottcassidy2000/math/blob/b2392a4308eaa421ed19e14b2008b1bfd543e616/research/erdos600_hall_width_two_strong_np_complete_integer_coefficients_20261214.md) also yields incidence width at most two by subdividing its two-parent edges. Thus the exact width-one versus width-two threshold also holds on the incidence representation. The separate two-parent forest algorithm handles bundles of parallel exits which would be cycles in the incidence graph and are not assumed here. No implication for unrestricted Erdős #600 is asserted.
