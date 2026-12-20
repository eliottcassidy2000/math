# The sign around an elliptic Chebyshev cycle is an exact ±1

[Gauss's marked elliptic probe](https://github.com/eliottcassidy2000/math/blob/1ddc99bb10ff05046f2ce30c649fd2245a8250eb/research/gauss-elliptic-double-edge-chebyshev-twist.md) identifies the quartic companion at a with the quadratic twist of the cubic at τ(a)=a(a+3)² by edge multiplier −(a+3). [Hardy's split and nonsplit readings](https://github.com/eliottcassidy2000/math/blob/58b2332fa80bab0d1fe86888c6f694862ff68350/research/hardy-elliptic-tournament-split-and-nonsplit-anchor-traces.md) measure the two traces separately. The twist multipliers along any smooth periodic circuit of marked parameters telescope to ±1 *in the field itself*. This is a statement about comparing these families, not identifying their local traces with a global rank.

Work in characteristic at least five, excluding a=0,−1,−4 and the exceptional a=−3 wherever the twist step is used. Let a_0,…,a_(j−1) be a periodic circuit under τ and a_j=a_0. Choose w≠0 with a_0+2=w+w^(−1) over the quadratic extension if necessary; a_0≠0,−4 ensures w≠±1. Write M=3^j. Closure means w^M=w or w^M=w^(−1), irrespective of which square-root chart we use.

The exact path product is
```
Π_(i=0)^(j−1) (−a_i−3) =
  (−1)^j w^(-(M−1)/2) (w^M−1)/(w−1).
```
Indeed, writing w_i=w^(3^i), the unnegated factor a_i+3=(w_i²+w_i+1)/w_i; the ratios (w_i³−1)/(w_i−1) telescope. Along a smooth circuit there are no zero denominators. In the direct closure the product is (−1)^j w^(-(M−1)/2), and in the reversed closure it is (−1)^(j+1)w^(-(M+1)/2). The remaining power squares to one in either case. Both readings are invariant under w↦w^(−1), which is why the auxiliary root does not add a choice to the final sign.

Thus for q≡1 mod 4 the product of the quadratic twist signs is always +1, even on circuits whose field-valued product is −1. For q≡3 mod 4 the actual field sign remains: for instance in F₇ the cycle 1→2→1 has multipliers 3 and 2, whose product is −1. This extends the fixed-parameter example to circuits without treating the individual edge twists as independent. Equivalently, the sign labels on the entire circuit can be removed by changing vertex signs exactly when their product is +1: choose the first vertex sign and propagate, and the product is the closure condition. The labels here relate *quartic at source* to *cubic at target*; this is not an assertion that transport identifies all cubic factors around the loop.

## Archive translations

- [Charged Collatz terminal families](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/05-knowledge/results/collatz_charged_terminal_family_20261012a.md) distinguish the recurrence point from its parameter. Here w is the auxiliary recurrence point; a is the observable parameter, and the quotient identifies w with its inverse.
- [Reciprocal-quartic Möbius fold](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/05-knowledge/results/rh_prime_area_mobius_quartic_20261208.md) suggested treating reciprocal coordinates as a change of chart rather than dropping them. The direct and reversed closures are genuinely different before taking the final sign.
- [Marked integral Frobenius card](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/05-knowledge/results/hadamard_paley_quadratic_eight_torsion_and_two_adic_tower_20261212.md) motivates retaining the torsion-point mark in the source dictionary. The present twist-product theorem only compares the named local factors; it uses no higher-torsion information.

Direct finite checking over 5,7,11,13,17,19,23,31,43 verified all smooth cycles have product ±1. The argument above proves it over every stated field without a finite census.
