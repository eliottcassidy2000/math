# Nonlinear Rule 126 minimax tracks the exact local benchmark to exponential relative error

In the [nonlinear outlier envelope](https://github.com/eliottcassidy2000/math/blob/b937840fc39e04c96f2821c6941f44eeb3e39817/research/euler-rule126-uniform-nonlinear-outlier-envelope.md), put M=N−2e and let b₊ be the top allowed pole shift. Define

    B_M = ε ∑_(a∈{0,1,6}) r^(−M+a) (M−a+b₊)² / ∏_(j∈{0,1,6}, j≠a)|j−a|.

The nonlinear minimax error E_M at any feasible budget ≥2e+4 satisfies, uniformly in the number of outliers and spare reads as M→∞,

    (1−O(M⁴r^(−M))) B_M ≤ E_M ≤ B_M.

Thus the exact finite-depth local benchmark, with the *top* pole shift, supplies every algebraic order of the nonlinear error rather than only the leading term. This bound does not assert equality or classify exact nonlinear optimizers.

The upper bound is the same feasible-diameter argument: two laws share the requisite good depths, and the product of their denominators is bounded by the square of the b₊ denominator. One local-optimal bank then gives B_M.

For a universal lower bound, delete the deepest 2e reads as before and allow all legal depths ≤M for the overlapping fit. In the quadratic numerator linear program use the interior shift b*=b₊−C M⁴r^(−M), with fixed d strictly inside its interval. All interpolation bounds in the earlier nonlinear proof are uniform over b in a fixed closed neighborhood of b₊. In particular the exact pole displacement required to realize the quadratic numerator has magnitude ≤C₀M⁴r^(−M); choose C>C₀+1 so both poles are allowed. Shrink the numerator by 1−O(M⁴r^(−M)) to preserve the envelope uniformly down to the minimum legal shifted depth. Its leading coefficient is now at least twice that fraction of the local cost at b*. The local cost is exactly the same three-depth sum with b* substituted for b₊, since the strict suffix comparison holds uniformly. Each weight changes by relative O(M³r^(−M)), which is smaller than the shrink loss. The two-profile transcript construction proves the result.

This is an adversarial envelope for fixed public Rule 126 contact measurements. It is distinct from exact recovery using structured errors and does not address Rule 30.