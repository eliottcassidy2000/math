# The entire last-budget tier of the truncated Pascal frontier

The [first post-plateau calculation](https://github.com/eliottcassidy2000/math/blob/7ff8d99316d0e36c3d950055d2e484a5d91454e6/research/gilbreath-coordinate-product-gap-sharp-factor-two.md) gives one exact point. At the **last budget in a dyadic tier**, the same construction matches a full-cube extension lower bound on the entire remaining width range.

Let the lower full cube have width N, let the coefficient budget be `2d−1` for a power of two d≤N, and put u=N/d. At widths n=N+t, 0≤t≤N, the exact minimum unpunctured output support is
`max(u, 2u−(N−t))`.
The plateau of u outputs lasts through t=(d−1)u, then the support increases by **one per added address** up to 2u at n=2N. The statement holds over every field in the normalized apex-one subset-zeta model.

## Lower bound: both ends of the same transform

The lower sheet has full width N; the marked dyadic staircase gives at least u outputs at budget 2d−1. For a second bound, extend the coefficients by zero to the full width 2N. The coefficient count does not grow, and the subset-zeta output on the first n addresses does not change, since this prefix is a downset. At full width 2N the same coefficient budget forces at least 2u outputs. At most N−t of those lie outside the prefix, so the truncated support is at least 2u−(N−t).

## Upper bound: censor only the final monomial

Take the lower coordinate product P on the highest log₂d bits. Its d coefficient addresses are exactly 0,u,…,(d−1)u; its lower output occupies the first u addresses. In the upper sheet, take the negatives of the coefficients of P at the first d−1 addresses, omitting any outside the retained upper prefix. Thus there are at most 2d−1 coefficients. The merged upper coefficient vector is zero until address (d−1)u enters. When it enters, only that one monomial remains. Its address has every high bit selected, so its upper output is nonzero at **every** remaining address from (d−1)u through t−1 and nowhere earlier. This gives precisely the displayed bound.

For N=64, d=8 (budget 15), widths 64 through 120 need 8 outputs, and widths 121 through 128 need 9 through 16. The coordinate-product cost is 16 on that entire final ramp; its worst ratio therefore occurs at the first increment, not farther along the ramp. This generalizes the one-hole budget example by tracking how many omitted output sites the full-cube extension can actually hide.

The proof only concerns signed subset-zeta support at a marked local collar. It does not assert that the minimizing masks arise from consecutive prime gaps or imply a bound for the actual prime wall.
