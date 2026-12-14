# Skewness reads the hidden Farey split in the Gilbreath clock

The [Farey three-exit theorem](https://github.com/eliottcassidy2000/math/commit/c9ffee0a54a1502190da3f0a8b0f0cab9e789690) and [its atlas card](https://github.com/eliottcassidy2000/abstract-structures/commit/1e7464bd80a464658bf23b2f8ae65c6cf9a2e909) give a diffusive reset law as a sum of independent centered Brownian exit times with radii a, b, a+b. The mean distinguishes the parent shares if the limiting driver ratio and bias are supplied. Here neither the overall time scale nor the parent split is assumed known. The first two moments do not identify them, but the mean and standardized skewness do.

Write u=a+b>0, rho=a/u, z=rho(1−rho) in [0,1/4], and let μ be the mean. The exact formulas are
```
μ = 2u²(1−z),
Var = μ²/3,
skewness = (16 sqrt(3)/5) [1/4 + 3z²/(8(1−z)³)].
```
Consequently the coefficient of variation is always 1/sqrt(3), regardless of the Farey split. The skewness increases strictly as the split becomes more balanced, from 4sqrt(3)/5 for a zero-radius parent to 44sqrt(3)/45 for equal parents. It recovers the unordered pair of shares independently of the time scale. Given the mean as well, recover u and hence both radii. For the normalization and known bias p of the source theorem, u=(1−p+pθ)/(2 sqrt(p(1−p))), so this also recovers the limiting driver ratio θ. When bias itself is unobserved, the claim is recovery of the radii, not recovery of p and θ separately.

**Calculation.** Brownian exit from [−r,r] has transform sech(r sqrt(2s)), including the deterministic zero-duration case r=0. Expanding the logarithm gives first three cumulants r², (2/3)r⁴ and (16/15)r⁶. For the three squared radii let P_1 be their sum and P_2,P_3 their sums of squares and cubes. The identity a+b=u gives P_2=P_1²/2. Newton's identities give P_3=P_1³/4+3a²b²u². Divide by P_1³ and use a²b²u²=u⁶ z², P_1=2u²(1−z), then standardize by Var^(3/2). The term z²/(1−z)³ is strictly increasing on [0,1/4]. That yields all claims. For instance (a,b)=(0,1) and (1/sqrt(3),1/sqrt(3)) have identical mean 2 and variance 4/3 but distinct third cumulants. This separation concerns diffusive laws; it assumes no randomness of the prime-gap tape.
