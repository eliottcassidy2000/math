# Geometric fractional CRT appends preserve three-channel crossings exactly in one order

[Gauss's mixed zero-crossing bound](https://github.com/eliottcassidy2000/math/blob/d56629f60e2e06f8279ee048eb652759dca637ec/research/gauss-gilbreath-crt-mixed-zero-crossing-budget.md) linearly interpolates the product rows. Another natural convention is to apply a fractional *power* of the next factor. These agree at integer dates but have different crossing geometry. For three distinct ordered channels, the geometric convention preserves the strict three-row minor signs **if and only if the appended weights are nonincreasing**. An upward jump may give four strict crossings from only two coefficient sign changes.

Define P_i(n+θ)=P_i(n)(1−λ_i x_(n+1))^θ, 0≤θ≤1, with 0<x_j and all factors positive and λ₀<λ₁<λ₂. Normalize by P₀ and write U=P₁/P₀, V=P₂/P₀. Both U and V strictly decrease. On a single interval define

    A_i(x)=log[(1−λ₀ x)/(1−λ_i x)],
    ρ(x)=A₂(x)/A₁(x)>1.

The graph V as a function of U on that interval is a positive multiple of U^ρ. Its slope along increasing time is ρ(x)V/U, strictly decreasing inside the interval. At a knot U,V are continuous and positive, so the slope jumps upward precisely when ρ(x) jumps upward.

Now ρ is strictly increasing in x. To see it write A_i as the integral of x/(1−λ x) over [λ₀,λ_i]. The ratio ρ−1 is the integral on [λ₁,λ₂] divided by the integral on [λ₀,λ₁]. The logarithmic x-derivative of the integrand is 1/x+λ/(1−λx), strictly increasing in λ. Its average on the upper interval exceeds its average on the lower one, proving the ratio assertion even when some channel parameters are negative.

If weights are nonincreasing, slopes decrease along time throughout, including at every knot. Since U decreases along time, V(U) is strictly convex globally and all chronologically sampled three-row minors of (1,U,V) have the same strict negative sign. If a weight increases, the slope jumps upward along time, which produces an opposite-signed minor by taking one sample at the knot and the other two sufficiently close on either side. Two-row minors remain strictly signed because the ratios always decrease. Thus the condition is an exact order-three criterion, not just a sufficient approximation argument.

As a useful bound, split at the u weight increases. On each of the u+1 closed monotone pieces, a three-channel score after division by P₀ is a linear function of U plus a scalar multiple of a strictly convex V(U), and so has at most two zeros unless the score is identically zero. The line-only case has at most one. Counting shared endpoints once gives an upper bound 2(u+1) for distinct zero locations. This does not assert that all higher minors are strictly signed when u=0.

## A sharp two-step failure

Use channels (λ₀,λ₁,λ₂)=(0,1,2), weights (x₁,x₂)=(1/10,2/5), and score 1001/1000−2U+V. Its signs at integer times 0,1,2 are all positive: the scores are 1/1000, 1/1000, 81/1000. At the two midpoints the scores are

    1001/1000 − 2√(9/10) + √(4/5),
    1001/1000 − (9/5)√(3/5) + (4/5)√(1/5),

both strictly negative (bound the roots by squaring 0.9486,0.8945 and 0.7745,0.4473 respectively). Thus each interval has two strict crossings, four altogether. The same discrete endpoint scores under linear interpolation never vanish. This demonstrates that the sign budget is an interpolation theorem, not an invariant of the measured integer dates. In atlas terms the choice of lift between two cuts is part of the data: pointwise agreement at the cuts did not preserve the slope at the seam. The fractional powers here are formal, not proposed as fresh prime phases.

The same sharp failure holds for **genuine large-prime append factors**, though fractional geometric appends remain formal. Take `a=1/(1999−27)`, then `b=1/(389−27)`. These are distinct primes above the carrier diameter; trial division through 43 and 19, respectively, suffices. More generally take 4a≤b≤1/4. For the unshifted score 1−2U+V with channels (0,1,2), times 0 and 1 give zero, the first interval is strictly negative in its interior by strict convexity and the chord slope 2, and time 2 gives 2ab>0. At time 1 the new slope of V(U) is (1−2a)/(1−a) times `ρ(b)=−log(1−2b)/(−log(1−b))`. Expanding the logs and using `−log(1−b)≤b/(1−b)` gives `ρ(b)≥2+b(1−b)≥2+3a`. The new slope strictly exceeds 2 because `(2+3a)(1−2a)−2(1−a)=a−6a²>0`. Thus the score is strictly negative just after time 1 as well. Adding a sufficiently small positive constant gives four strict crossings while keeping all three integer scores positive. The order of the two primes is crucial.
