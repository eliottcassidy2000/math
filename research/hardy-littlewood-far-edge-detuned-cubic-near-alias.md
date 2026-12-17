# Detuning a log oscillation gives a cubic near-alias for irrational twin rectangles

The [locked-frequency near-alias](https://github.com/eliottcassidy2000/math/blob/ce3ea65b8570587563d94e8ca2d1616a0b02386d/research/hardy-littlewood-far-edge-irrational-near-aliases-with-gap-normality.md) fixes the near phase exactly and obtains a square-root stability obstruction. Allowing a slight **detuning** cancels the first-order phase errors from both delays. For every irrational cutoff ratio there are monotone integer models with count-error size r and rectangle error O(r³), as r→0. Thus no fixed irrational cutoff admits a uniform recovery exponent greater than **1/3** on these models. For badly approximable ratios this is sharp within the single-frequency log-cosine family, not a general inverse upper bound.

Let b=−log β, a=−log α, λ=1−β, θ=a/b, and write the normalized cumulative count as exp(u(t)). Its relative rectangle residual in the asymptotic log-scale normalization is
    F(t) = [exp(u(t-a)+u(t)) − β exp(u(t-a)+u(t-b))]/λ − 1.
Take a large n with signed distance d=n θ−(k+1/2) small. At ω_0=2πn/b the phases are 2πn and (2k+1)π+2πd. Change the frequency to
    ω = ω_0 − λ·2πd/(β b+λ a).
Now write bω=2πn+e and aω=(2k+1)π+f. Then |e|+|f|=O_(a,b)(|d|) and **β e+λ f=0**.

With u(t)=r cos(ωt), put U=u(t-a)+u(t), V=u(t-a)+u(t-b). Both are O(r|d|), because the far term almost flips the common near phase. Their linear combination is
    U−βV = u(t)−βu(t-b)+λu(t-a)
         = r Re[exp(iωt) (1−β exp(−ie)−λ exp(−if))].
The multiplier is only O(d²): its constant vanishes and its linear imaginary term is exactly zero by detuning. Taylor remainders in the *exact nonlinear* residual are O(U²+V²)=O(r² d²), not O(r²). Thus
    sup_t |F(t)| = O_(a,b)(r d²).
Keeping the logarithmic cosine, rather than perturbing the count directly, is what preserves that small nonlinear remainder.

For every irrational θ there are infinitely many n with |d|=O(1/n). Indeed approximants p/q with |θ−p/q|<=1/q² and gcd(p,q)=1 give a complete q-point grid of n p/q for 1<=n<=q. Choose its point nearest the half turn; replacing p/q by θ moves it by at most 1/q. These n tend to infinity along a subsequence, since no fixed n is an exact half turn. Then ω has order n. Choose r=1/(2ω). The model 2C_2 X exp(u(log X))/log²X is eventually increasing, with derivative less than one, because |u'|<=1/2 and the base log derivative tends to one. Integer flooring adds vanishing normalized error; for each fixed n the late limsup of the residual is unchanged, including the vanishing log-ratio normalization errors. This proves the cubic obstruction. The faster approximants in the cited near-alias note can be detuned as well to replace their residual O(r|d|) by O(r d²).

## Sharp single-frequency scale for badly approximable cuts

For any frequency, take phase errors e and f in [−π,π] from the near even and far odd phases. The real part of the multiplier is
    β (1−cos e)+λ(1−cos f) ≳_(a,b) e²+f².
The linear term has sup norm r times the modulus of the multiplier. The nonlinear subtraction is bounded by O_(a,b)(r²(e²+f²)), since U and V are O(r(|e|+|f|)). For small r the residual is therefore at least a constant times r(e²+f²). If θ is badly approximable, |nθ−k−1/2| ≳_θ 1/|n|, by applying its rational approximation bound to denominator 2|n|. Since 2π(nθ−k−1/2)=f−θ e, at high frequency e²+f² ≳ ω^(−2). Low frequencies are bounded away from a simultaneous exact lock by compactness and irrationality. Hence the single-frequency residual is ≳r/(1+ω)². Eventual monotonicity of the smooth cosine count forces rω<=1; consequently the residual is ≳r³ for small r.

This is a stability obstruction within synthetic count models, consistent with [qualitative identification for irrational cuts](https://github.com/eliottcassidy2000/math/blob/d1026fadce69616a19d90274e5b4e2a730a0c1be/research/hardy-littlewood-far-edge-irrational-delay-classification.md). It neither asserts this exponent for all monotone models nor estimates actual four-prime rectangles.
