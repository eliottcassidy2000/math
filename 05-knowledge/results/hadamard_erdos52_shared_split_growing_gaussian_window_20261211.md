# The moving Gaussian window below the shared-prime staircase

This fills the intermediate regime between the fixed shared-split alphabet and [Fermat's quadratic staircase](https://github.com/eliottcassidy2000/math/commit/5f9f741ee03a7d959f5767cf1639595cce604a66) in the Erdős #52 support-budget model. It is an exact asymptotic for the combinatorial product multiplicity, not a sum-product theorem without the other hypotheses.

A product uses t primes, each tagged left-only, right-only or shared, with L choices for each shared tag. Both factors use at most r primes. Let P(t) be the number of ordered splits. Suppose L→∞ but L=o(r²). Define
```
x = 1/(1+sqrt(1+L)),      κ = r x,      t₀ = r/(1−x).
```
The maximum is asymptotic to x^(−2r)/(2πκ). Every maximizing t satisfies t=t₀+o(sqrt(κ)). More precisely, uniformly for bounded real w and t=t₀+w sqrt(κ)+O(1),
```
P(t) / [x^(−2r)/(2πκ)] = exp(−w²)+o(1).
```
If |t−t₀|/sqrt(κ)→∞ the ratio tends to zero. At a maximizing t, a uniformly chosen valid split leaves both support caps exactly saturated with probability 1−o(1). The optimum thus uses ∼r/sqrt(L) excess primes, with a width of order sqrt(r/sqrt(L)), rather than the order-sqrt(r) width from a fixed alphabet. Keep t₀ exact when comparing within that window: its higher powers of x can be larger than the window.

## Proof

Under the exponential tilt each physical prime is independently left-only, right-only, or shared with probabilities x, x, Lx²=1−2x. Let A and B be the exclusive counts and j=t−r. The two caps are A,B≥j. Since the total number of supports occupied is 2t−A−B, the exact de-tilting formula is
```
x^(2r) P(t) = ∑_{k,l≥0} x^(k+l) Pr(A=j+k,B=j+l).
```
It holds for negative j too (impossible counts contribute zero). It suffices to maximize over r≤t≤2r, because below r there is no constraint and P(t)=(L+2)^t is increasing.

Uniformly over r≤t≤2r and every pair of counts, the joint mass is O(1/κ). Indeed A is Bin(t,x), whose maximum atom is O(1/sqrt(κ)). If A≤3t/4, the conditional B is Bin(t−A,x/(1−x)) and has the same atom bound. If A>3t/4, the binomial variance and its distance from the mean give tail O(κ/t²)=o(1/κ). These binomial bounds follow directly from the ratio of neighboring probabilities and Stirling at the mode. Hence the entire part with k+l≥1 is O(x/κ) uniformly. This is the quantitative reason slack drops out in the growing-alphabet regime.

At t=t₀+w sqrt(κ)+O(1), the two exclusive deviations at (A,B)=(j,j) are both j−tx=(1−x)(t−t₀)=w sqrt(κ)+o(sqrt(κ)). Factor the joint atom as a binomial at j times a conditional binomial at j. In the first factor, the variance is tx(1−x)∼κ. In the second, the conditional mean is x(t−j)/(1−x)=t₀x, so the deviation is j−t₀x=t−t₀ and the conditional variance is also ∼κ. Uniformly for deviations of O(sqrt(κ)), Stirling's formula for the binomial gives the standard local Gaussian 1/sqrt(2πκ) times exp(−w²/2) in each factor. This local estimate follows by Taylor expansion of the binomial relative entropy about its mean; the cubic remainder is O(κ^(−1/2)) for bounded w, and each factorial argument tends to infinity. This proves the window.

For distant t, let D=|j−tx|≫sqrt(κ). Split A into two independent counts from halves of the trials. In the convolution giving the exact atom at j, at least one half must depart its own mean by D/2. The tail of that half is O(κ/D²) by Chebyshev, and the other half has maximum atom O(κ^(−1/2)). Thus Pr(A=j)=o(κ^(−1/2)). Conditional on A=j, there are exactly t−j=r trials for B, so its pointwise bound is O(κ^(−1/2)). Combined with the slack estimate this gives the claimed distant o(1/κ). A nearest-integer t to t₀ attains the leading constant. A maximizing sequence cannot escape its sqrt(κ) window and cannot converge to a nonzero scaled offset inside it, by the strict Gaussian maximum at zero. Finally, at a maximizer the de-tilted slack probability is O(x).

## Matching the discrete boundary

In the quadratic regime L/r²→λ>0, the same tilt has κ→λ^(−1/2). The two exclusive counts converge to independent Poisson variables of mean κ rather than independent standard Gaussians. For each fixed j the standardized contribution tends to exp(−2κ) κ^(2j)/(j!)²; this follows immediately from the multinomial formula. Because x^(−2r)/L^r=(1−2x)^(−r)→exp(2κ), the factors exp(±2κ) cancel and leave exactly the staircase profile λ^(−j)/(j!)². Thus the moving normal and fixed Poisson regimes read the same two exclusive pockets; no new split rule is needed between them.
