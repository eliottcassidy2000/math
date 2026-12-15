# The shared gap moves the two inner heights together, but leaves a sharp companion chamber

The study concerns the right-hand depth-161 cone first entering at prime count 5,418,143, from 93,685,357 to 93,688,303. Its distinguished actual raw gap 180 lies between 93,685,439 and 93,685,619. Each reported height in this note is **divided by two**; write x for the replacement half-gap (actual x=90), freezing all other input gaps. Parameter variation is synthetic, not a claim of prime realization. [Hardy's ancestry](https://github.com/eliottcassidy2000/math/blob/7cf6edc130f22916372da286f76cdc5c93357744/research/gilbreath_depth161_first_cap_breaks_share_one_gap_20261215.md), [Lagrange's depth-153 companion chamber](https://github.com/eliottcassidy2000/math/blob/35a6f004fc92e5d44eac33eaaddc3f50b56c8552/research/gilbreath_first_depth161_breaker_companion_controls_reverse_response.md), [Riemann's independent magnitudes and synthetic tail](https://github.com/eliottcassidy2000/math/blob/c4a74b5def1f94fa01cb290239014ac914b07e/research/gilbreath_sparse_cap_six_materialization_and_first_breaking_cones.md#exact-single-gap-sensitivity-on-both-breaking-cones), and [Shannon's wheel veto](https://github.com/eliottcassidy2000/math/blob/3bdb4e26171017b45d65e4bec8f2cb6b1220171f/research/gilbreath_shared_depth161_gap_exact_saturation_and_prime_wheel_20261215.md) solve different portions of this problem. Here the frozen-source family is traced as a **coherent real-parameter curve** through the seven-site window.

At depth 155, for all real x≥80 the exact seven heights are
```
(w(x), 0, x−80, 1, x−80, 0, 0).
```
The two marked large slots are the **same function** x−80, not two independent allowed choices, even for x where they are much larger than the original {8,10,12} box. The two trailing slots have no support from the changed gap; the second and fourth slots are already constant once x≥79. Set a=x−80. When a≥2 and 0≤w≤a−2, the last six folds of (w,0,a,1,a,0,0) are
```
(w,a,a−1,a−1,a,0)
(a−w,1,0,1,a)
(a−w−1,1,1,a−1)
(a−w−2,0,a−2)
(a−w−2,a−2)
(w).
```
Thus the apex equals w. Without assuming the order inequality, for a≥2 write z=|w−a| and b=|z−1|. Then the exact two final arms are |b−1| and |a−2|, and the apex is the absolute difference of those arms. The simplified branch is what lets one reuse the paired large slots without reading either separately.

## Sharp final entrance into the companion chamber

The comparison w(x)≤x−82 holds for **every real x≥1100/13**, and fails at real x arbitrarily close below 1100/13. The apex is exactly w throughout that tail; equality also fails just below the threshold. The last crossing lies in the affine w(x)=1018−12x piece around 1100/13. Just below the crossing, a−2<w<a−1, so the final value becomes 2a−w−4 rather than w (the two values agree at the crossing). At actual x=90 the exact two adjacent companion pieces are
```
w(x) = 24x−2156    for 2159/24 ≤ x ≤ 90;
w(x) = 1084−12x    for 90 ≤ x ≤ 1531/17.
```
This is a strict local maximum at the actual raw gap 180 on the continuous model, even though dropping it to the more distant 178 raises, rather than lowers, the apex. The large inner heights both have derivative 1 on this entire range; their derivative contributes nothing to the observed apex. The steep, opposite one-sided derivatives come from the companion.

## Exact replay method

For terminal affine pieces, at each comparison subtract the two affine forms and choose the sign making the slope nonnegative, with intercept deciding zero slopes. Slopes start in {0,1} and their absolute differences stay in {0,1}. A comparison with slope 1 has just one candidate large-x boundary; take the maximum of these over the dependency triangle. Above that maximum every affine label is valid by simultaneous induction. This yields x≥80 for the inner pair and x≥121 for w(x)=20.

For the finite interval [82,121], merge the piecewise-linear lists of the two parents in each fold, subtract and split at any interior affine zero, using exact rational endpoint arithmetic. For w there are 274 pieces on this interval. The inequality w≤x−82 needs checking only at their endpoints and at the proposed cut 1100/13; it also holds in the separately certified tail x≥121. The [replay](../04-computation/gilbreath_shared_gap_companion_rational_chambers_20261215.js) checks the last affine crossing, the two local slopes, integer sweep, and the actual 162 consecutive primes in the support. This does not build an arithmetic upper bound for other cap-breaking cones.
