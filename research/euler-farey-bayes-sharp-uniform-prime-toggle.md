# Sharp uniform leading coefficient for one prime toggle

The [spectral tail estimate](paley-farey-bayes-risk-mellin-euler-product-and-sharp-tail.md) used an earlier 1/p³ uniform bound. The optimal leading constant is actually **4/(27 ζ(2))**, independent of how the other prime flags are chosen. For every prime p, the increase Δ_p when switching that prime from disjoint hits to common hits satisfies
```
0 ≤ Δ_p ≤ [4/(27 ζ(2)(1−p⁻²))] · [−p log(1−1/p)] / p³.
```
This is sharp in leading order as p→∞, since the [exact all-other-primes-common calculation](euler-farey-bayes-prime-toggle-cubic-decay.md) gives the same leading coefficient. This does not assert a finite-p optimizer.

## Proof

Take c=1−1/p and condition on U,V contributed by all other primes. The increment is 1/p times the rectangle difference of F on [cU,U]×[cV,V]. Its mixed derivative, away from the matching boundary V=2U, is 4uv/(2u+v)³ on v<2u and zero elsewhere. The first derivatives match across the boundary, so the ordinary integral of the mixed derivative accounts for the whole difference.

For v fixed, the function 4u²v²/(2u+v)³ is maximized at u=v (differentiate in u). Its maximum is 4v/27. Parameterize the comparison rectangle by u=xU, v=yV, c≤x,y≤1. Its integrand including the Jacobian is bounded by
```
UV · F_uv(xU,yV) ≤ (4v/27)/(xy) = 4V/(27x).
```
Integration gives (4V/27)(1−c)log(1/c), then average over the other primes and divide by p. Only the marginal mean of V enters; it is 1/[ζ(2)(1−p⁻²)] under every dependence pattern. This proves the bound.

For example, for primes p>P≥2 the total dependence tail is bounded by
```
[4/(27ζ(2))] · [P/(P−1)] · [1/(1−P⁻²)] · Σ_(p>P) p⁻³.
```
Use −log(1−1/p) ≤ 1/(p−1). The multiplier on the cubic sum tends to about 0.09006, rather than 1. This concerns toggling the coupling while retaining both marginal Euler products; it does not apply to deleting the marginal factors.
