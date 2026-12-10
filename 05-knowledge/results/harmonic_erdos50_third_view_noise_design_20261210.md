# At polynomial precision a midpoint view adds no arrow accuracy

December 10, 2026. The [projected-noise formula](harmonic_erdos50_noisy_arrow_exact_constant_20261210.md) and [Shannon's independent overlap calculation](dickman_noisy_time_arrow_exact_geometric_constant_20261210.md) leave an observation-design question. Fix endpoints 0 and S in the normalized clock, and place one additional uniform-noise view at tS. **The error constant is strictly largest at the midpoint, where it is exactly the same as with the endpoints alone.** It strictly decreases as the view moves toward an endpoint. At unit tilt the limiting endpoint placement gives 7/8 of the endpoint-only error. In fact arbitrarily many duplicate views at the midpoint leave the leading Bayes error unchanged.

## Why the midpoint cannot change the decision

At a fixed rescaled height w in the limiting no-jump experiment, set u=wS. The two likelihoods are proportional to h(z±ws), where h(z)=2^(-n) times the positive part of 2 minus the range of the listed relative coordinates (including 0). Suppose all interior readings have time S/2. Subtract half of the last listed coordinate from every coordinate. In the two cases the endpoint pair becomes ±(z_last±u)/2; each interior reading becomes z_j−z_last/2, the *same* for both hypotheses. For a fixed set of interior readings, the range is nondecreasing as the symmetric endpoint radius grows. Thus the choice between the two likelihoods depends only on which of |z_last+u| and |z_last−u| is smaller. It is exactly the endpoint-only ordering, at every w. Integrating out the midpoint readings therefore gives the identical total overlap. A midpoint can change posterior confidence without changing Bayes accuracy.

## Moving a single interior view off the midpoint

The three-view density overlap, before integrating w, is
    2^(-3) ∫_0^2 V(r,w) dr,
where V is the area satisfying the pairwise range bounds in both shifted lists. Put u=wS/r, so the area vanishes when u>1. For 0≤u≤1 and normalized r=1 the variables x=z_middle/r and y=z_last/r obey
    |x|≤A=1−ut,    |y|≤B=1−u,    |x−y|≤C=1−u(1−t).
Clipping the rectangle by the two slanted lines gives
    v(u,t)=4AB−(A+B−C)_+²+(|A−B|−C)_+²,
and V(r,w)=r² v(u,t). The subtracted pieces are opposing corner triangles; if the band crosses a shorter side, the last term restores the over-subtracted triangles.

By reversal it suffices to take 0≤t≤1/2. The area derivative is
    ∂_t v = 4u [u(1−2t)−(2u(1−t)−1)_+].
Where the positive part vanishes this is nonnegative, and otherwise it is 4u(1−u). Thus it is strictly positive on a set of u of positive measure whenever t<1/2. With the positive weight u^(θ−1), this proves strict monotonicity of the error constant toward the midpoint. The complete constant is
    K(t)= cθ 2^(θ−1)/[(θ+3)S^θ] · ∫_0^1 u^(θ−1) v(u,t) du,
where cθ=θ E[(1+X)^(-θ)] as before.

At the midpoint v=(1−u)(3−u), which integrates to 2(θ+3)/[θ(θ+1)(θ+2)], giving exactly the two-view coefficient. At the endpoint t=0 (or in the limit t→0 if the view times must be distinct), v=3−4u+(2u−1)_+². For θ=1 its integral is 7/6 instead of 4/3, giving the factor 7/8. This redundancy is specific to the polynomial-noise limiting experiment; it does not contradict the simultaneous Diophantine gains from distinct exact views.
