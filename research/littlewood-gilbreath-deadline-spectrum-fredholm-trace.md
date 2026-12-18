# One determinant for all the deadline correlation modes

The [endpoint-mass string](https://github.com/eliottcassidy2000/math/blob/c5e639af32770880489c2a6ade8961ae117432d5/research/gilbreath-capacity-optimal-deadline-spectrum-endpoint-masses.md) gives individual frequencies at the optimal continuum deadline prior. Its whole nonconstant spectrum also has an explicit Fredholm determinant. Let σ_j be the nonconstant canonical correlations, T>0 the log span, and set
```
F(w)=(1+(e−1)w) sinh(T√w)/√w + e cosh(T√w),
F(0)=T+e.
```
Both terms are entire in w, so no square-root convention is needed in this definition. Then
```
∏_(j≥1) (1+z σ_j²) = F(1+z)/F(1).
```
In particular the total nonconstant squared correlation has the simple exact value
```
Σ_(j≥1) σ_j² = T/2 + (e−2)(1−exp(−2T))/(4e).
```
It grows linearly with log span, unlike the capacity log(1+T/e). This distinguishes an aggregate of correlation modes from mutual information.

## Factorization

Use the endpoint conditions of the cited string, with masses e−1 and 1. Start the equation u''=w u at u(0)=1, u'(0)=(e−1)w. The right endpoint residual u'(T)+w u(T) is w F(w). The prefactor w is the constant mode and is not wanted in the product. Nonzero residual zeros are precisely w=−ω_j², with σ_j²=1/(1+ω_j²). They are real and negative by the integration-by-parts identity on the string mass space. They are simple: at a zero, differentiate the initial-value solution in w. Its Wronskian identity makes u(T) times the derivative of the residual equal to ∫u²+(e−1)u(0)²+u(T)², strictly positive; u(T) cannot vanish as the boundary condition would also force u'(T)=0. The value F(0)=T+e is nonzero. Since F has entire order at most 1/2, its genus-zero Hadamard product is F(0)∏_j(1+w/ω_j²). Taking the ratio at 1+z and 1 proves the identity with no unknown exponential factor.

## Independent trace, then high moments

For an independent trace computation use the [censored exponential channel and its optimal prior](https://github.com/eliottcassidy2000/math/blob/8225c17ace1db4cf29759d24894fd959bbec239f/research/littlewood-gilbreath-continuum-deadline-prior-stability.md). Put Z=1+T/e. The squared norm of the row likelihood at u in L²(Q*) is
```
Z exp(−2u) + (eZ/2)(1−exp(−2u)).
```
The two terms come from the atom and integrating the continuous density squared. Under π*, Z·E exp(−2U)=1−(1−exp(−2T))/(2e). Averaging the row norm gives the squared Hilbert–Schmidt norm, including the constant singular value 1. Subtracting that value yields the stated trace. This also verifies differentiating the product at z=0.

For every fixed positive integer r, the determinant gives a further asymptotic without solving any roots:
```
Σ_j σ_j^(2r) = T·binom(2r−2,r−1)/2^(2r−1) + O_r(1)     (T→∞).
```
Indeed near z=0, writing s=√(1+z) gives log(F(1+z)/F(1))=T(s−1)+O(1) with the analytic remainder uniformly bounded on a sufficiently small fixed complex disk. The leading coefficient follows by extracting z^r in the square-root series and in log(1+z σ²). This is a spectrum of an optimized synthetic model, not evidence for a law of actual prime heights.
