# Explicit critical activity for nested marked towers

Insert this asymptotic into [Riemann's exact-leaf Poisson witness law](https://github.com/eliottcassidy2000/math/blob/f0b3aa0f67eca875bd1e69bb4b1a24ff749e3138/research/riemann-marked-tower-critical-height-poisson-witnesses.md). Use the same mean-size saddle t and integer witness height h in its critical window. Let ρ satisfy ζ(ρ)=2, D=−1/ζ′(ρ), and f(v)=(1−e^−v)/v, with f(0)=1. Define F(y)=Π_(j≥0) f(y/2^j). Then the exact witness activity has relative asymptotic
```
Λ(n,h) ~ D (ζ(ρ+1)−1) (t·2^(h−2))^(−ρ)
          · 2^(−(h−2)(h+1)/2) · Γ(h+ρ)/2^(h+ρ) · F(h/2).
```
This replaces the sum over all ordered types and first arities by a single dyadic product and a Gamma factor. One can also replace t by [(D Γ(ρ+1)ζ(ρ+1))/n]^(1/(ρ+1)) with relative error o(1) by partial summation for the mean size. If the displayed expression tends to λ<∞, the limiting probability of stopping before h is exp(−λ).

## Factor the witness exactly

For initial multiplicity a and source weight w, let y=ta2^(h−2)w. The exponent from the initial source and all parked sites adds up to 2y exactly. Extract the small-argument factors from each probability to get
```
p(w,a) = a^(−1) 2^(−(h−2)(h+1)/2) y^h e^(−2y)
         · f(y/(a2^(h−2))) · Π_(j=0)^(h−2) f(y/2^j).
```
Use [Hwang's quantitative Kalmár estimate, Corollary 2](https://citeseerx.ist.psu.edu/document?doi=236a53ef118a074c552d06910ed0fa1fc7de5c4b&repid=rep1&type=pdf#page=8): the type count up to w is (D/ρ)w^ρ with relative error O_A((log w)^−A) for every fixed A. For a≤t^−1/4 and |y−h/2|≤h^(2/3), log w≍log(1/t)≍h², uniformly. In that interval the source f and the omitted product tail both equal 1+o(1). For F itself, |d log F/d log y|=O(1+log(2+y)): for each factor |d log f(v)/d log v|≤min(v,1) and one sums geometrically below v=1. Hence uniformly on this interval F(y)=(1+o(1))F(h/2). Also F(h/2)≥exp(−O((log h)^2)), by f(v)≳1/v above one and geometric summability below one.

In the central interval partial summation therefore replaces the counting measure by D(ta2^(h−2))^−ρ y^(ρ−1)dy. For clarity, after extracting the uniformly constant f-factors, integrate the quantitative count error against the derivative of y^h e^−2y; its log derivative is O(1) in this interval, and boundary errors are exponentially small relative to the full Gamma integral. This gives a relative o(1) uniformly over the indicated a.

For y outside the central window use every f≤1 and the rough bound #types≤w=O(w^ρ). Partial summation separately on the two monotone tails of y^h e^−2y gives at most the corresponding incomplete Gamma integrals and endpoint terms. Relative to Γ(h+ρ)/2^(h+ρ), they are O(poly(h)exp(−c h^(1/3))) by the Gamma Chernoff bound; this is o(F(h/2)). For a>t^−1/4 use the same rough partial summation on the whole kernel, now gaining Σ_(a>t^−1/4) a^−(ρ+1)=O(t^(ρ/4)), again absorbing the dyadic product and polynomial factors. Thus all contributions outside the retained range are negligible uniformly. The full integral supplies Γ(h+ρ)/2^(h+ρ), and summing a^−(ρ+1) gives ζ(ρ+1)−1.

In the activity-weighted population of critical witnesses, the first arity converges to the discrete law proportional to a^−(ρ+1) on a≥2, independently of (2y−h−ρ)/√(h+ρ), which tends to standard normal. To see this, do the same central estimate with the Gamma integral truncated at fixed standardized quantiles. Boundary terms there grow at most polynomially relative to the integral, still negligible with Hwang's error. Thus using only binary first mergers would preserve the scale but miss a constant proportion of critical witnesses.
