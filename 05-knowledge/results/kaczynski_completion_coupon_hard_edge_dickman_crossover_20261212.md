# Endpoint coupon coverage: two hard-edge powers and a Dickman crossover

2026-12-12. Starts from [the exact short-orbit product](https://app.slack.com/archives/C0CR5PHT4LR/p1797057551241709), [its abundancy correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797057567011339), and [the squarefree primorial correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797057582640539). Both results below concern coverage of **all** twisted completion classes, not one random target.

Let N_d count primitive twisted classes of doubled period 2d. Divisor inversion gives 2d N_d=Σ_(e|d,d/e odd) μ(d/e)2^e; in particular N_d=2^d/(2d)+O(τ(d)2^(d/3)/d). At bit length m, the admissible periods are exactly d|m with m/d odd. In a Poisson bank of mean λ=2^(m−1)c a class of type d is missed with probability exp(−cd). The full coverage product is therefore the exact independent occupancy product.

## Different powers at the same threshold

Fix a dyadic core a=2^ν. Let the odd part of m run through odd primorials or through lcms of the initial odd integers. At coarse times c>log 2, the coverage limits are, respectively,

    P_E(c)=∏_(n∈E) (1−exp(−c a n))^N_(a n),
    E=all odd squarefree integers, or all odd integers.

At c≤log 2 the limit is zero on both sequences. At c>log2, convergence follows by summability and the eventual presence of each member of its own E; below log2 the full periods obstruct coverage. At equality c=log2 the short reciprocal sum diverges on each of these sequences. Put θ=c−log2>0. There are finite positive constants C_sf(a), C_all(a) such that

    P_sf(log2+θ) ~ C_sf(a) θ^(2/(aπ²)),
    P_all(log2+θ) ~ C_all(a) θ^(1/(4a)).

For exact constants put Δ_d=N_d log(1−2^(−d))+1/(2d), an absolutely summable correction. Then

    C_all(a)=(a/2)^(1/(4a)) exp(Σ_(n odd) Δ_(an)),
    C_sf(a)=(a/2)^(2/(aπ²)) exp(Σ_(n odd squarefree) Δ_(an)
                       +(1/(2a)) Σ_(k odd) μ(k)log(k)/k²).

Indeed the log product equals −(1/(2a))Σ_(n∈E)e^(−aθn)/n plus a summable correction tending to ΣΔ_(an), by the bound on N_d and the second-order log term. For all odd integers, Σ e^(−tn)/n=(1/2)log((1+e^(−t))/(1−e^(−t))). For odd squarefree integers, use μ²(n)=Σ_(k²|n)μ(k). This replaces the latter sum by Σ_(k odd) μ(k)/k² times its value at tk². Since Σ_(k odd) μ(k)/k²=8/π², the asymptotic is (4/π²)log(2/t)−Σ_(k odd) μ(k)log(k)/k²+o(1). Splitting at k=1/sqrt(t) bounds the error by O(sqrt(t)); below the split use O((tk²)²) in the logarithmic approximation, and above it bound the two tails separately. This distinguishes the two cutoff exponents, not only the sets supporting their products.

## Primorial boundary layer and Dickman

For an explicit interpolation take m=a∏_(3≤p≤y)p and θ=y^(−s), any fixed s>0. Then

    −log Pr(complete coverage at λ=2^(m−1)(log2+y^(−s)))
       ∼ [2 e^γ/(aπ²)] Pr(D≤s) log y,

where D has the standard Dickman distribution (sum of points of a Poisson process of intensity dx/x on (0,1]). Here the top-period coupons are already saturated because m y^(−s)→∞. Set P=∏_(3≤p≤y)p. Uniformly the short log product is

    −(1/(2a)) Σ_(n|P) exp(−a n/y^s)/n + O(1).

Normalize the reciprocal divisor weights by σ_(−1)(P). For a random divisor under these normalized weights the prime p is included independently with probability 1/(p+1). The [Bhattacharjee–Goldstein Dickman limit](https://arxiv.org/abs/1706.08192) gives log(n)/log y⇒D (omitting p=2 costs o(1)). The smooth cutoff exp(−a n/y^s) therefore tends in expectation to Pr(D≤s): sandwich it on either side of s with a fixed buffer, and let the buffer shrink. D has no atoms, also directly since jumps above ε have continuous locations apart from the event of no such jumps, which has probability ε. Mertens' product and Σp^(−2)<∞ give σ_(−1)(P)~(4 e^γ/π²)log y (multiply the Mertens product by ∏(1−p^(−2)) and remove the factor for p=2). This proves the claim. Since the Dickman law has probability e^(−γ)s for 0<s≤1, the small-s exponent agrees with the hard-edge power 2/(aπ²); the saturation as s→∞ recovers the full reciprocal-divisor loss.

The same asymptotics apply to fixed-size iid word banks at the displayed times. Squeeze their monotone coverage events between Poisson means differing from λ by ±2^(3m/4). Failure of the Poisson counts to bracket the fixed size is superexponentially small by Chernoff. This changes c by O(2^(−m/4)), which in the boundary layer is o(y^(−s)) and leaves the reciprocal-weight limit unchanged. The logarithmic coverage cost is only O(log y), so the count tails are negligible even relative to the coverage probability. For fixed c>log2 the same squeeze gives the coarse limiting products.
