# A common five-point support diagram behind all four elliptic frontiers

Use [the exact joint frontiers](https://github.com/eliottcassidy2000/math/blob/3b331db60419ce360c04c72466f61718e339bb0b/research/elliptic-level11-all-translation-subgroup-joint-frontiers.md). Let λ>0, and minimize λ D₂ + D₃, the price of a doubling reversal relative to a tripling reversal. The four translation subgroups produce **exactly the same critical prices** 9, 1, 1/9 despite different Pareto frontiers. More precisely, normalize defects by |H|. If V_G(λ) is the optimal weighted cost for full translations, then

    V_H(λ) = V_G(λ)
           + 60 · 1[C5 not contained in H] min(λ,1)
           + 6 · 1[C31 not contained in H] (λ+1).

Indeed the two surviving disjoint midpoint sectors have respectively the linear frontier (6j,60−6j), 0≤j≤10, and the single corner (6,6). Weighted optimization separates over the sectors. The base frontier has slopes −9, −1, −1, −1/9 between adjacent points, proving the critical price set; the extra linear sector introduces only the already existing breakpoint at 1.

In physical-pair units there is a second exact consequence: among proper translation subgroups, preserving C31 is always more expensive than preserving C5 at every positive joint price **except** in the sufficiently doubling-heavy range, where the inequality reverses. Their weighted cost difference is

    31 V_C31(λ) − 5 V_C5(λ)
      = 26 V_G(λ) + 1860 min(λ,1) − 30(λ+1).

For 0<λ≤9 this is positive: at λ≤1/9, V_G=73λ+4; at 1/9≤λ≤1, V_G=19λ+10; at 1≤λ≤9, V_G=7λ+22. In each interval substitution gives positivity. For λ≥9 the difference is 3806−4λ, since V_G=λ+76. Thus the exact inversion is at λ=951.5. At a doubling price just above that point, the larger translation subgroup once again allows fewer expensive reversals, despite a much larger tripling baseline. This is a support-function comparison for local point tournaments, not an elliptic rank statement.
