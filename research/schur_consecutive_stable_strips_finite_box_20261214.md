# Stable Schur strips need no extra height spacing

The [mixed strip theorem](https://github.com/eliottcassidy2000/math/commit/65338dc8fb711e5d4be4e2e502106f2bf8d331ec) proves stable p-levels tile in triples at spacing T_p. The sign register below replaces that separation by spacing **one**. For a fixed odd-order prime support, universal attainment of the rounded maximum is equivalent to checking the box **0≤a_p≤T_p+1** for all p, where T_p=s_p+max_{q≠p} v_p(ord_q(2)) with empty max zero. At all a_p≥T_p−1 the optimal Schur defect is nonincreasing under a +3 exponent increment, uniformly in all other exponents. This sharpens the old box 0≤a_p≤4T_p−2 and the [eventual period-three argument](https://github.com/eliottcassidy2000/abstract-structures/commit/25efc80cf6390e15aeeb59ca8e61f6d6414f0b23).

## Consecutive strip proof

Fix the other additive-order coordinates of modulus D coprime to p. A lower p-level J≥T_p and J+1,J+2 have mutually bijective orbit quotients by reduction, preserving the shared phase at D: the kernel of each reduction in the doubling group is the full p-primary unit kernel, as in the cited strip theorem. In the upper CRT chart the lower term has its p-coordinate multiplied by p^r and its D-coordinate unchanged.

Color the local unit doubling quotient modulo p by assigning opposite colors to each pair {[w],[-w]}; it is free of fixed pairs because the local order is odd. Read this color on the mixed levels. For each lower orbit of color zero use upper level J+1, and for color one use J+2. Choose its representative (w_p,w_D), then lift w_p as a unit in that upper ring. At height difference r use upper inputs
    (w_p,w_D/2) and ((p^r−1)w_p,w_D/2).
Their sum is the embedded lower term (p^r w_p,w_D). Both input maps, if defined for the whole lower quotient, are bijections onto the upper quotient: reduce back and they are multiplication by the fixed CRT units (1,1/2) and (p^r−1,1/2). The first preserves color and the second switches it because p^r−1≡−1 mod p. Consequently on the assigned half of the lower orbits their images are disjoint and together exhaust the assigned upper level. Neither relative phase nor delayed principal-unit coordinates are discarded. This tiles every orbit in the three consecutive levels.

## Exact box implication

Remove consecutive blocks of three stable levels, leaving at most two levels above T_p−1. Do this for each p and for every fixed D-stratum. The remaining board is the smaller embedded modulus, and the omitted orbit count is a multiple of three. A certificate on the smaller board extends to the original; the converse is claimed only for the universal assertion (outside strips can sometimes enable more exchanges). At 3511, s=2 with no other primes, so only powers 0 through 3 are needed, not powers 0 through 6. For 7 with 127 the protected 7-depth is also two, accounting for the mixed-order dependency. No prime-density input is assumed.
