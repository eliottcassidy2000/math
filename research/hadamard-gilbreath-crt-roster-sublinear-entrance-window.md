# A sublinear effective entrance window for the CRT optimizer roster

Combine [Gauss's linear entrance window](https://github.com/eliottcassidy2000/math/blob/0ba46905132bb2c8639b6d8bfc86c09e2d5dbd09/research/gauss-gilbreath-crt-roster-linear-entrance-window.md) with the [exact greedy cap telescope](https://github.com/eliottcassidy2000/abstract-structures/blob/7181167fdc021058a04d8da337adfca119731322/abstract-concepts/gilbreath-greedy-crt-certified-cap-tail-rate.md). At the effective scale-separation cutoff Q of the [finite roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md), either the prefix cap t is below 1/Q and the greedy rule already applies, or the first shifted prime P=p−27 after Q in an exact optimizer satisfies the stronger bound

    Q < P ≤ Q + C Q^(2/3)

for an effective absolute constant C. The non-greedy scale Q is still astronomical; this is a narrower finite entrance interval, not a tie decision.

## Buy a larger first weight and price the completion

Fix the optimizer through Q. Let x=1/P be its first further weight, and m be its total further mass. Scale separation gives x≤m≤4x/3. Its exact score is zero. Let a be the largest available weight above the cutoff in shifted-prime coordinates, i.e. a=1/P₀ where P₀ is the smallest shifted prime strictly greater than Q. If t≥1/Q then a<t strictly. Also a≥x. If a≥m, the strictly winning prefix extended by a is already at or past the optimizer mass and can still be extended, a contradiction. Thus x≤a<m.

Hold mass fixed at m. By the [pair-transfer bound](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md), replacing all later optimal weights by the single fractional slot m−x cannot lower the score. This remains true for the infinite tail by finite truncation, a fractional final remainder, and continuity. Replace this two-slot pair (x,m−x) by (a,m−a). Its pair-product decreases by

    (a−x)(a−(m−x)) ≥ (2/3)x(a−x).

Therefore the score at the latter fractional state is at least x(a−x)/12. It is affine in the residual slot after a, with slope magnitude at most 16. If B_a is the fractional total-mass cap after adding a to the fixed prefix, this proves

    B_a − X ≥ x(a−x)/192,

where X is the exact optimizer mass.

On the other hand, we can spend the remaining cap by strict greed after a. To check the entrance hypothesis, the quadratic score bound and V≥0.4 give t≤m+45m². The subsequent cap is t_a=(t−a)V/(V−Wa), with W<0; hence 0<t_a≤x/3+80x² < x/2 at the stated scale. At the same scale, 1/t_a>2P≥2P₀, so all primes eligible beyond the new cutoff are still unused. The other range and slope requirements of the explicit cube regime are unchanged. The exact greedy mass X_a extending this branch is a limit of winning banks and is at most X. Its cap deficit satisfies B_a−X_a ≪ t_a^(7/3) ≪ x^(7/3) by the telescope. Combining the inequalities gives

    a−x ≪ x^(4/3),   P−P₀=(a−x)/(ax) ≪ P^(2/3).

Gauss's linear window gives P≪Q, and the explicit cube interval puts P₀−Q≪Q^(2/3). Both constants are effective. It is enough to enumerate primes in the new sublinear window whenever the greedy rule has not begun at Q itself. These are statements about the fixed-carrier CRT optimization, not about consecutive primes or uniqueness of its optimizer.
