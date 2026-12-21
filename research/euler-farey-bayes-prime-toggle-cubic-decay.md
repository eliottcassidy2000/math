# One missing prime changes the Farey observer risk by order p⁻³

Extend the [prime-versus-primorial risk law](paley-farey-root-observation-totient-bayes-prime-primorial-extrema.md). Let R(D) denote its limiting Bayes error when precisely the primes in D eventually divide the size. If all primes except p divide the size (for example, along primorials with p removed), the exact gap from the primorial maximum is
```
R(all) − R(all except p)
 = 2(1+c) / [3 ζ(2) p³ (1−p⁻²)(2c+1)(c+2)],
c=1−1/p.
```
In particular the leading constant as p→∞ is 4/(27 ζ(2)). Missing the prime 2 alone costs exactly 1/(30ζ(2))=1/(5π²), and the resulting limiting error is 21/(20π²).

## Exact toggle and uniform bound

Condition on the product coordinates U,V contributed by the other primes. The amount a toggle adds to the risk is the expectation of the rectangle difference
```
[F(U,V)+F(cU,cV)−F(cU,V)−F(U,cV)]/p,
```
where F is the integrated loss from the linked proof. It has continuous first partial derivatives in the positive quadrant. The mixed derivative is zero when V>2U and equals 4UV/(2U+V)^3 when V<2U; the first derivatives match on the boundary, so there is no extra boundary term. Consequently any prime toggle increases risk by at most **1/p³**, independently of the other prime choices. To see the bound, inside the toggle rectangle write its coordinates as u,v. We have UV≤uv/c² and
```
4u²v²/(2u+v)^3 ≤ uv/[2(2u+v)] ≤ v/4 ≤ 1/4.
```
Since c≥1/2, the rectangle area (UV)/p² times the supremum of the mixed derivative is at most 1/p². Divide by p for the CRT probability. Therefore changing any set of divisibility flags beyond P changes the limiting error by at most Σ_{p>P}1/p³, bounded by 1/(2 floor(P)^2). This tail is for toggling dependence while keeping both marginal products fixed; it is not a bound for dropping those marginal factors entirely.

If every other prime is comonotone, U=V=T with E[T]=1/[ζ(2)(1−p⁻²)]. By homogeneity the rectangle difference is T times its value at U=V=1. Since c≥1/2, the closed formula for F gives that value exactly as
```
2(1−c)²(1+c) / [3(2c+1)(c+2)].
```
This yields the displayed defect. At p=2 it is 1/(30ζ(2)); subtracting from the primorial risk 5/(24ζ(2)) gives 7/(40ζ(2))=21/(20π²).

This is a sharper dependence budget for the limiting root-length observer, not a prime-distribution estimate.
