# Summing the limiting critical-row profile over primes

[Hadamard's limiting row profile](https://github.com/eliottcassidy2000/math/blob/0a43dcaa0632809efb4fe3b97f8c204d1c8c0ed7/research/bsd-finite-degree-critical-prime-band-discrete-row-law.md) defines a clean *model* prime sum. This note computes the next constant for that model. It does not interchange the small-parameter and growing-prime limits of the full finite-degree arithmetic estimate.

Let F(t) be that profile, with c=.98, F(0)=A=5c²/4=1.2005, and F(t)=0 for t≥T=20c. For H→∞ set
```
        S(H) = Σ_p log(p)/(p+1) · F((p+1)/H).
```
Then
```
        S(H) = A log H + A[−γ+2 ζ'(2)/ζ(2)] + J + o(1),
        J = ∫₀^∞ [F(t)−A·1_(t≤1)] dt/t.
```
The row contribution is numerically J≈1.883832737, giving the sum's additive constant approximately −0.177591013. Removing a fixed set of bad primes subtracts A Σ_bad log(p)/(p+1) from the constant.

**Arithmetic part.** Subtract the constant profile A on p+1≤H. The [weighted Mertens identity](https://math.mit.edu/classes/18.785/2019fa/ProblemSet9.pdf) gives the constant for log(p)/p as −γ−Σ log(p)/(p(p−1)); it also follows from the constant term −γ of −ζ'/ζ near 1 after removing the higher powers. Switching to log(p)/(p+1) subtracts Σ log(p)/(p(p+1)). Their two sums combine to Σ 2 log(p)/(p²−1)=−2ζ'(2)/ζ(2). Using H−1 instead of H does not change the constant.

**Profile part.** On every compact interval away from t=0 the prime number theorem gives the limiting measure dt/t after the scaling p+1↦(p+1)/H. The subtracted profile has at most one jump and is bounded there. Near zero the [row expansion](https://github.com/eliottcassidy2000/math/blob/003a925c3710a16c5f8b25da4df80c7633e88263/research/euclid-bsd-critical-prime-row-rounding-sawtooth.md) gives F(t)−A=O(t). For p+1≤δH this contributes at most O(H^{−1}Σ log(p))=O(δ); the analogous integral tail has the same bound. This proves the constant without an illicit exchange at the infinite row accumulation point.

**Row integral.** If t_m is the switch from m to m+1, with t_0=T, set a_m=(m+1)/(40c). On [t_m,t_(m−1)] an antiderivative of F(t)/t is
```
   G_m(t)=(cm/2)[t−(4/3)√(a_m)t^(3/2)+(a_m/2)t²].
```
Sum G_m(t_(m−1))−G_m(t_m) through m=M, add A log t_M and the small-t tail −c t_M/8+O(t_M²). The exact switch in the linked row profile gives t_M~10c/M, so the tail estimate is quadratic in 1/M. A direct numerical sum through 100,000 rows gives the quoted digits (the calculation included the smooth quadratic tail; the error from its rounding ripple is O(t_M²)). The rationality and transfer steps do not enter this sum.

This separates the usual arithmetic Mertens term from the finite-row geometry. To claim this as a constant for the original manuscript one would still need bounds uniform enough to sum finite-height, block-rounding, and multiplier-height errors to o(1) in this normalization.
