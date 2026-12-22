# Repair odd Ferrers extremal weights by one threshold

Keep n and n+1 named rows on the respective shores and total mass 1/2 on each. For nonnegative magnitudes a_i,b_j put P={u_i≥v_j≥0, Σu=Σv=1/2}, the [odd equality polytope](https://github.com/eliottcassidy2000/math/commit/243056da5ed72978e4cf376fce6c487af56e038b). Then
    dist_1((a,b),P) = 2 min_{1/(2(n+1))≤c≤1/(2n)} [Σ_i(c−a_i)_+ + Σ_j(b_j−c)_+].
Indeed any point in P has a separating threshold in the displayed interval: max v≤min u and the two means bracket the feasible intersection. For a fixed threshold c, raising the low a entries requires at least their total deficit, and preserving the sum requires equal downward movement. This bound is attained by raising to c and withdrawing that amount from the entries above c, whose spare capacity suffices since nc≤1/2. On the other shore lower entries above c and redistribute the same amount to entries below c; the capacity suffices since (n+1)c≥1/2. Every such repair stays nonnegative. The minimization clips a median of the 2n+1 joined magnitudes to the interval, because the slope off breakpoints is the number of a entries below c minus the number of b entries above c. This supplies exact L1 repair rather than radial rescaling.

A stability inequality also follows directly from the weighted subset formula. If F_* is the minimum functional at this row count, then
    F(a,−b)−F_* ≥ [Σ_{i,j}(b_j−a_i)_+]/binom(2n+1,2).
In fact the Jensen gap relative to the averaged optimum decomposes into twice the total absolute sign-violation weight across all subsets. The mixed two-element subsets alone give the displayed bound. Neither formula asserts that local optimum can be glued on the graph.

Archive connections: [phase-marked convex extension](https://github.com/eliottcassidy2000/math/commit/904460cf22dd768d83c29c7cd94e7d2979edbff2), [weighted Spitzer ballot](https://github.com/eliottcassidy2000/math/commit/d72161a941a5192bad9791a694edefc3f214036b), and [clamped grid ports](https://github.com/eliottcassidy2000/math/commit/f9b8e9bdac2739b5fbafea9287fa45eb1ef7bd2c).
