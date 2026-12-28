# Positive activities never cancel the oscillatory mode at the two-contact triomino seam

Pure interval-tiling model. Let F_n(x) be the monomer/triomino shore polynomial from the [founder recurrence](https://app.slack.com/archives/C0CR5PHT4LR/p1798442478410499), with generating function (1−z²)/(1−z−z²+(1−x)z³). For a left shore of length l≥2 and right shore m≥2, allow the two intersecting crossing triominoes, with activities αx (two left cells) and βx (one left cell), α,β>0. Then

    P_(l,m) = F_l F_m + x(α F_(l−2) F_(m−1) + β F_(l−1) F_(m−2)).

For every real x<0 and every l≥2, the coefficient of the dominant conjugate pair in m is nonzero. This extends the [short-left-shore amplitude test](https://app.slack.com/archives/C0CR5PHT4LR/p1798442606130149) to arbitrary finite left shore; no assertion of finite real-rootedness is needed.

Write x=1−r(r²+r−1), r>1. The characteristic roots are −r and λ, λ-bar where λ=s exp(iθ), s²=r²+r−1, cos θ=(r+1)/(2s), 0<θ<π/3. The residue on −r is c0=(r−1)/(3r−1); write c for the residue on λ, so 2Re(c)=1−c0 and c≠0. Thus F_n/(2|c|s^n) differs from cos(nθ+arg c) by a quantity of absolute value at most

    c0/(1−c0) = (r−1)/(2r) < sin(θ/2).

For the last inequality, square both sides and use (r+1)/s < (r+1)/r < 1+2/r−1/r². This excludes a strict +−+ or −+− in any three consecutive F_n. To see this, suppose the center would be negative and both endpoints positive. The center's cosine must be below sin(θ/2), so its circular distance d to π is less than π/2+θ/2. At least one endpoint is at distance |d−θ| from π, which is at most π/2−θ/2 because θ≤π/3. Its cosine is at most −sin(θ/2), contradicting a positive endpoint under the error bound. Apply the argument after multiplying by −1 for the other sign pattern.

The extra factor on the λ amplitude is

    F_l + x(α F_(l−2)/λ + β F_(l−1)/λ²).

If its imaginary part is zero, then αF_(l−2)/s = −2cos θ·βF_(l−1)/s². Substitution into the real part gives F_l = xβF_(l−1)/s². If one shore value vanishes, the other two must also vanish, which is impossible by the invertible recurrence and F_0=1. Otherwise positive α,β and negative x force exactly one of the excluded alternating triples. Hence the amplitude cannot vanish.

For any fixed left shore and fixed positive activities the nonzero amplitude is bounded away from zero on compact angular intervals, while the −r term is exponentially smaller in m; the phase-crossing density argument survives there. This is a two-contact statement; multiple seams or negative contact activities are separate.

Archive perspectives: [moment spectrum versus root geometry](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L7091-L7096) distinguishes the mode weights from the location of all roots; [a single appended ladder element](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L26938-L26943) separates the base from the added seam; [rigid Narayana strata](https://github.com/eliottcassidy2000/math/commit/2d6d6de533058930de152794bca33c92ce012de7) illustrate why an exact result inside one grammar need not extend to the larger class.
