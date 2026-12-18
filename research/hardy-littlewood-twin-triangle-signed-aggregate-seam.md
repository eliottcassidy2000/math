# A signed aggregate replaces uniform late-window errors in the twin-triangle route

The [nested-prefix ratio test](https://github.com/eliottcassidy2000/math/blob/5f76d28751ff140d22e8ba32d2abf80f328b0b66/research/hardy-littlewood-nested-prefix-ratio-power-width.md) first produces a calibrated product A(X)(A(X)−A(S(X))), where A counts twin starts. Once this product is available, one need not control its relative error at every knot, nor even control the sum of absolute errors. A **signed sum** suffices and is equivalent to the target.

Let V(x)=2 C₂∫₂ˣ dt/log²t. Fix 0<β<1 and partition the interval from fixed x_0≥3 to X into knots x_0<…<x_m=X, with every interval of length at most 1+X^β. One choice is the backward power-width recursion x↦x−x^β, clipped at x_0. Write ΔA_i=A(x_i)−A(x_(i−1)), and similarly for V. Set

    E(X)= Σ_i [ A(x_i) ΔA_i − V(x_i) ΔV_i ].

There is an exact identity, with the fixed starting value subtracted:

    2 E(X) = A(X)^2−V(X)^2 − [A(x_0)^2−V(x_0)^2]
               + Σ_i [(ΔA_i)^2−(ΔV_i)^2].

The proof is the right-endpoint identity 2a(a−b)=a²−b²+(a−b)². The squared increments are negligible: for A, every increment is at most 2+X^β and the total is at most X; for V the analogous bound follows from its bounded derivative on [x_0,∞). Thus the correction is O(X^(1+β)), uniformly across partitions. Since V(X)^2 is of order X²/log⁴X, we have

    A(X) ∼ V(X)  iff  E(X)=o(V(X)^2).

In particular one may discard a collection of local product errors if its **signed** contribution is negligible, even when individual errors are large. If |E|≤ηV², then since A,V≥0,

    |A/V−1| ≤ 2η + O(X^(β−1) log⁴X).

This yields an upper bound for the normalized triangular deficit by squaring this relative discrepancy and retaining the one lower-order linear term. The formula also distinguishes an exact signed cancellation from replacing each term by its absolute value.

## A ratio-free finite statistic

The summand A(x_i)ΔA_i counts ordered pairs of twin starts with the second start in the marked late window and both at most x_i. There is no division by a possibly empty window. A pair in different windows contributes once, and a pair with both starts in the same window contributes twice in the symmetrized picture. The latter is precisely the squared-increment correction. This makes the route usable when late windows may be empty, unlike a pointwise ratio. It also states the real difficulty: proving the signed aggregate directly is still equivalent to the twin-prime asymptotic; the identity is not a prime cancellation theorem.

The analogy with the [paired-checkpoint overlap](https://github.com/eliottcassidy2000/math/blob/b4b30049393d1179961232851dd07b340db2b7ba/research/gilbreath-wheel-hole-path-matching-density-transfer.md) is structural: glue first, and account exactly for the diagonal that is read twice. The [full reverse Armstrong atlas](https://github.com/eliottcassidy2000/numerology/blob/ab06040cd0f8c280c7d94a458d8e9d0e3ba64195/narcissistic-radix-counts/full-reverse-atlas-2-to-16.md) is a separate finite invariant, not evidence for the required signed prime estimate.
