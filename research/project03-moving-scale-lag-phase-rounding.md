# Moving-scale translated lags: round the moving angle, not the fixed one

The [fixed-block third-order expansion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/02cbefe50d0ca5659026fc147ed88b097047dd86/sources/heraclitus_project03_translated_lag_third_order_phase_quantization.md) and [independent localization](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ad95e5c82c6a0bf3bf0476e2a23977ca55fafe98/sources/project03-three-lag-quarter-turn-house-correction.md) do not give a uniform error when the block scale varies with the lag. The same fixture admits an exact moving-center remedy, including scales exponential in N.

Let F(y)=(1+2y−y²)/4 and consider y^N F(y)=2^q, with q a nonnegative integer. This comes from the integer recurrence of the [original fixture](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fcff0c67b38c16b73a52927e878ba5e8c5cb889c/sources/project03-three-lag-root-interference.md) by dividing its three coefficients by 2^q. They remain integral when q≤N−2. Fix any U in (0,arsinh(1)) and restrict q so that u_* below belongs to [0,U]. The logarithm of the least root modulus is

    u_min = u_* + α(u_*) dist(Ψ,2π Z)² / [2 (N+1+tanh u_*)³] + O_U(N^−4),

where all of the following are explicit:

    (N+1) u_* + log cosh(u_*) = q log 2 + (log 2)/2,
    θ_* = arccos(−sinh u_*),
    Ψ = N θ_* + arg F(exp(u_*+iθ_*)),
    α(u) = (1−sinh²u)/(2 cosh²u).

The estimate is uniform for q up to N U/log 2 +O(1) in the indicated range. Thus the discrete correction is carried by the *moving* angle; applying the fixed ±i phase class to this entire range would not preserve it.

## Proof

For r=e^u, set a=1/4,b=r/2,c=r²/4. The squared circle maximum is the vertex of (a+c)^2+b²+2b(a−c)cos θ−4ac cos²θ when |sinh u|<1. Completing the square gives

    |F(r exp(iθ))|² = (1+r²)²/8 − (r²/4)(cos θ+sinh u)².

Hence on [0,U] the maximum is M(u)=(1+r²)/(2√2), with exactly two conjugate maximizers and uniformly nonzero angular curvature α=−∂_θ² log|F| as above. The maximum modulus principle makes e^(Nu)M(u) globally strictly increasing (here M(u) outside the displayed range means the actual circle maximum). Thus the continuous envelope root u_* is a global lower bound for u_min, and substituting M(u_*) yields its equation.

Set y_*=exp(u_*+i θ_*). A complex logarithm of F(y_* e^w)/F(y_*) is uniformly analytic in a fixed disk about w=0: the compact arc stays away from F's zeros. Its linear coefficient d is real because the angular derivative of the log modulus vanishes, and d=1+tanh u_* by the envelope derivative. Write D for its quadratic derivative, with Re D=α. Near y_* the root equation is

    (N+d)w+D w²/2+O_U(w³)=i b,   b∈−Ψ+2π Z.

For bounded b, uniform contraction gives w=i b/(N+d)+D b²/[2(N+d)³]+O_U(N^−4). Selecting |b|≤π gives a candidate root within O_U(N^−3) of the continuous log-radius. Any minimizing root lies between these log-radii. Its angular deficit on its own circle is O_U(N^−2), since the derivative of Nu+log M is N+O_U(1). The exact square formula on a slightly extended compact u interval places its angle within O_U(1/N) of one of that circle's two maximizers. Their angle moves Lipschitzly in u, so the same bound holds relative to ±θ_* at u_*. Conjugation reduces to y_*. The corresponding b is bounded, and comparing all local branches gives the formula; near a tie the formula does not pretend to select a unique phase.

## An integer fixture where nearest to zero picks the wrong fixed branch

Take q=4 and N≥6. In the fixed parametrization near i, the phase lattice is unchanged but the drift center becomes a=(9/2)log 2. This satisfies 3π/4<a<5π/4. Consequently the winning b in the four residue classes of N is (7π/4,5π/4,3π/4,π/4). The nearest-to-zero rule instead picks (−π/4,−3π/4,3π/4,π/4), so it fails in two classes for every sufficiently large N. The integral coefficients are 2^(N−6), 2^(N−4), −2^(N−4). This is an explicit wrong-branch obstruction, not just different notation for the same branch.

The result sharpens only a root estimate. It does not yield a Skolem zero-set bound.
