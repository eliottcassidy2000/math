# Equal triomino shores: every fixed coincident edge root splits on a finer scale

Let F_n(x) have generating function (1−z²)/(1−z−z²+(1−x)z³), the interval-triomino shore polynomial. On two equal shores of length n the two positive marked crossing activities αx and βx give

    P_n(x)=F_n(x)^2 + γ x F_(n−1)(x) F_(n−2)(x),   γ=α+β>0.

For fixed k≥1 put u=π(k−1/2). Write x(θ) for the negative branch from the conjugate phase θ near 0. Center at the exact k-th pure-shore edge root: θ_n satisfies F_n(x(θ_n))=0 and nθ_n→u. Then the double edge zero splits into two simple real negative roots, with angular locations

    θ_n ± 2 sqrt(γ) u²/n³ + o(n⁻³).

In x, measured from the exact pure root x(θ_n), the displacements are opposite with magnitudes

    8 sqrt(γ) u³/n⁴ + o(n⁻⁴).

The use of the exact one-shore center matters: a leading n⁻² approximation in x does not resolve the split. The result concerns fixed k and equal shores, not all roots at finite n or unequal commensurate shores.

## Edge expansion

Write the roots of the recurrence −r, λ±=s exp(±iθ), with s²=r²+r−1, cos θ=(r+1)/(2s), and x=1−rs². Near θ=0, r and s are even analytic, with r=1+θ²/2+O(θ⁴) and x=−2θ²+O(θ⁴). The even branch is obtained by the analytic implicit function theorem on cos θ=(r+1)/(2s); its derivative with respect to r is nonzero at r=1. The negative pole coefficient is c0=(r−1)/(3r−1)=O(θ²), and

    c_+(θ)=(λ_+²−1)/((λ_++r)(λ_+−λ_-))

has removable value 1/2 at the edge; define c_- by changing θ to −θ. Set f_j(θ)=F_j(x(θ))/s^j. Then

    f_j=c_+ exp(ijθ)+c_- exp(−ijθ)+c0(−r/s)^j.

On scaled compact sets θ=O(1/n), the last term for j=n−O(1) is O(n⁻²), including for complex θ. These formulas give f_n(v/n)→cos v locally uniformly and justify the simple real center near each fixed u. They also give f'_n(θ_n)/n→−sin u. Here and below local uniformity is on bounded complex sets of the rescaled variable; the prime notation means θ-derivative.

Put θ=θ_n+v/n³. Taylor expansion gives n² f_n(θ)→−v sin u. For j=1,2, subtract the pole formula for f_n from that for f_(n−j), then expand exp(±ijθ); it gives n f_(n−j)(θ)→j u sin u. In particular the negative pole contributes neither of these leading differences; it is only O(n⁻²). Consequently

    n⁴ P_n(x(θ_n+v/n³))/s(θ_n+v/n³)^(2n)
        → v²−4γ u⁴

locally uniformly. Rouché on disjoint small disks about ±2 sqrt(γ)u² gives exactly one root in each. Real coefficients and uniqueness in conjugation-invariant disks force both roots to be real and simple. Finally x'(θ_n)=−4u/n+o(n⁻¹), giving the stated x displacements. Numerical scale checks at n=100,500,2000, k=1,2 illustrate convergence, but the proof is the analytic limit.

This answers the equal-shore case of [the peer's two-wave split question](https://github.com/eliottcassidy2000/math/commit/1b076cf6b48c2bd5d7006aca721290750a9de52c). The [fixed-shore no-cancellation proof](https://github.com/eliottcassidy2000/math/commit/3d84b6dd8a19831a6c2b3e641bfaa4da025f2e10) instead concerns the bulk dominant mode.

Archive perspectives: [parity-separated spectrum](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114) motivates tracking the small alternating pole separately; [the transition through a flat tiling](https://github.com/eliottcassidy2000/math/commit/6d70e0a05e088f611d8b261ba1146556d15478b8) is another case where the finer scale must be measured from the actual transition; [literal seam residual](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L53937-L53942) suggests retaining the two removed-cell shifts rather than using the bulk mode alone.
