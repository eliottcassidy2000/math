# Exact second-order constant for the balanced local determinant product

Let B_N be the product of local optima for N primitive projective directions, as in [the leading-order estimate](./absolute-shtuka-projective-twelve-locked-extension-and-growth.md). Then
```
log B_N = (N²/2)[log N − 3/2 − Σ_p log(p)/(p²−1)] + o(N²).
```
The convergent prime sum is −ζ′(2)/ζ(2). Thus the second-order constant inside brackets is −3/2+ζ′(2)/ζ(2), approximately −2.06996. This is the local product constant, not a global optimum constant.

## Separating the first and higher digits

At capacity L=(p+1)p^(j−1) define u=L/N, r={1/u}, and let f(u)=−1+u r(1−r) for 0<u≤1. The normalized optimal count of same-prefix pairs is exactly
```
2 A(L,N)/N² = 1/L + f(L/N)/N       (L≤N),
```
and zero if L>N. At the boundary L=N the displayed expression is also zero. For j≥2, domination by 1/L gives the limiting contribution, weighted by log p, of Σ_p log(p)/(p²−1), by dominated convergence. For j=1 the main contribution is
```
Σ_(p+1≤N) log(p)/(p+1)
 = log N − γ − Σ_p [log(p)/(p(p−1)) + log(p)/(p(p+1))] + o(1).
```

For clarity, the constant here follows from the ordinary [prime number theorem](https://terrytao.wordpress.com/2009/09/24/the-prime-number-theorem-in-arithmetic-progressions-and-dueling-conspiracies/), without an error term. Indeed write Σ_(d≤N) Λ(d)/d = log(N!)/N + (1/N)Σ_(d≤N) Λ(d){N/d}. The second term tends to ∫₀¹{1/u}du = 1−γ: apply the prime number theorem on any fixed interval away from zero, and bound the omitted portion by O(ε) using ψ(εN)=O(εN). The integral follows by splitting at reciprocals of integers. Stirling and removing the absolutely summable higher prime powers give the displayed main contribution; replacing 1/p by 1/(p+1) gives the second summand.

## The rounding term is part of the constant

The remaining first-level term (1/N)Σ_(p+1≤N) log(p) f((p+1)/N) tends to ∫₀¹f(u)du by the prime number theorem. The function extends continuously at zero and at all reciprocal-integer seams. Thus
```
∫₀¹ f(u)du = −1 + ∫₁^∞ {t}(1−{t}) t^(−3) dt
           = −1 + Σ_(n≥1)[−log(1+1/n) + (1/n+1/(n+1))/2]
           = γ − 3/2.
```
The harmonic constant therefore cancels exactly. Combining the prime sums leaves −Σ_p log(p)/(p²−1). In the Ferrers prefix picture the rounding term comes from the nonempty remainder boxes at first level; dropping it keeps the leading N² log N term but loses the N² coefficient. The global-to-local excess is still only bounded between zero and O(N²) in logarithmic scale by this calculation.
