# Repeating the compensated Roth derivative p times exposes one vertical mark

This extends the [length-two compensated derivative](https://github.com/eliottcassidy2000/math/blob/40d6f39b85cbbfa7464b50313a4ae4c0375a58b1/research/absolute_shtuka_roth_compensated_axis_derivation_exact_weight_toll_20261215.md) and compares it with the [bounded all-depth transport](https://github.com/eliottcassidy2000/math/blob/9cea62b27c13ba40dd456decc56ee6eb65b2ef1d/research/absolute_shtuka_roth_all_depth_graph_derivative_bounded_membership_transport_20261215.md). Work in characteristic p on the same named ambient ring, not on a zero-donor slice. There is an exact identity:

    D_x^p − D_x = x^p ∂_u + (x f_x)^p ∂_w.

Here z and w are the first two output Witt coordinates, u the first X tail, and f the reduced form. This p-curvature fixes both heads and the full graph relation. It changes exactly one input-tail direction and the corresponding output tail.

**Proof.** Set q=z−f and g=x f_x. By definition D_x q=0 and on polynomials in x,y,q it acts as x∂_x. For the output tail there is an integral carry polynomial for F+q, with reduction C_{F+q}; differentiation of the ghost formula gives

    D_x w = −g(f+q)^(p−1) = x ∂_x C_{F+q} − g^p.

The operator (x∂_x)^(p−1)−1 is minus projection to x-exponents divisible by p. It kills the first term and sends −g^p to g^p. On u the same repeated operator sends −x^p to x^p. The other coordinates contribute zero: on x and on z their derivatives are in the fixed Euler chart, and on y,v the derivative vanishes. In characteristic p the pth composition of a derivation is still a derivation (all middle binomial coefficients vanish). Hence these generator values determine the asserted identity.

**Exact bounded toll.** With the weights from the original compensated construction, x^p has weight 1 and g^p has weight d. Thus the vertical move costs exactly κ in the discounted weights, even though the one-step move costs κ/p. It is not necessary to compute p iterates to read that jump. On polynomials in powered heads and the two tails it is precisely the marked constant-coefficient shift above; it does not act as the identity or as a residual head rotation.

**A way to use it before clearing denominators.** The vertical operators for the two input axes are V_x=x^p ∂_u+g^p ∂_w and V_y=y^p ∂_v+(y f_y)^p ∂_w. Their coefficients depend only on the heads, so they commute; any order of the two marked tail corrections agrees. This is useful for the source test because the compensated derivative may transport bounded multiplier spaces with extra budget, whereas its pth return reads only this vertical obstruction. The return alone does not certify the unshifted cap or give a terminal witness.

The [missed-interaction atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) and [staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) prompted separating an invisible head return from its named tail change. The [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) separates same-prime control from common cross-prime transport. The [16 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/16) is an archive cross-reference only.
