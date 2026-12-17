# A signed root mean square suffices for the Hardy–Littlewood triangle deficit

The [root-conditioned Chowla reduction](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) uses a maximal progression bound, distinguishing every root of n(n+2). Here that input can be **weakened**: sum the roots of each modulus with their signs intact *first*, and average in the endpoint by mean square instead of taking a maximum. This is a prime-free analogue of a Barban–Davenport–Halberstam estimate, not classical BDH applied to primes.

For odd q define the cumulative sequence
```
C_q(t) = Σ_(X<n≤t, n odd, q|n(n+2)) λ(n)λ(n+2),   X≤t≤2X.
```
Here the roots have no separate absolute values. Suppose for some θ>37/38 and every A>0 one has
```
Σ_(q≤X^θ,q odd) q · (1/X) ∫_X^(2X) |C_q(t)|² dt ≪_A X²/(log X)^A.   (RMS)
```
Then Dirichlet GRH implies, through the [paired-endpoint all-aspect cutoff](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md), that the full Hardy–Littlewood twin-prime asymptotic and hence the subquadratic triangle deficit hold. If instead the [unshifted Möbius progression levels approach one](https://github.com/eliottcassidy2000/abstract-structures/blob/f97f21520acdf6c7918439789bad11447157267c/research/twin-inverse-product-cutoff-from-mobius-distribution-level.md), θ>26/27 suffices with that alternative cutoff. Neither RMS nor its required power range is proved here.

## Keep the endpoint in a smooth window

Fix a compactly supported smooth test ψ(n/X) inside (1,2). Choose the exponent r for the cleared original divisor range with 2−r<θ, and r strictly below its available threshold (39/38 or 28/27 respectively). Replace the hard cutoff by a fixed smooth function η(d/X^r), zero for d/X^r≤1 and one for d/X^r≥2, in the *uncleared* part. The two transition endpoints are inside the previously cleared range with power slack. The established uniform divisor and endpoint partial summations therefore leave the same main term when replacing the hard cutoff and inserting ψ.

For n odd let P=n(n+2), l=P/d, and retain the squarefree test on P/l:
```
μ(P/l) = λ(n)λ(n+2) λ(l) Σ_(e²|P/l) μ(e).
```
As in the original reduction, discard e>z=(log X)^K for a sufficiently large fixed K, with any prescribed power-log error, by the divisor-moment squareful tail argument. On the remaining terms q=l e², and q≪X^(2−r)z²≤X^θ for large X. For fixed l,e the weight on C_q is
```
w_l(t)=ψ(t/X) η(t(t+2)/(l X^r)).
```
It is zero at both endpoints and |w_l'(t)|≪_ψ 1/X uniformly in l: where η changes, its argument is bounded and P'(t)/P(t)≪1/X. Thus integration by parts gives an upper bound (1/X)∫|C_q(t)|dt per term, with no maximal interval loss. The scalar λ(l)μ(e)log²l costs at most O(log²X).

## Pay for the nonlinear divisor multiplicity in square mean

At modulus q there are at most d(q)=Σ_(e²|q)1 pairs (l,e). Their average square is bounded independently of z:
```
Σ_(q≤Q) d(q)²
 ≤ Q Σ_(e,f≥1) lcm(e,f)^(-2)
 = Q ζ(2)^3/ζ(4).
```
For the last identity write e=g a, f=g b, (a,b)=1. In particular Σ_(q≤Q) d(q)²/q≪log(2Q). Cauchy–Schwarz, first in t and then over q, bounds the long-divisor contribution by
```
≪_ψ (log X)^(5/2) · ( Σ_(q≤X^θ,odd) q · (1/X)∫_X^(2X)|C_q|² )^(1/2).
```
This is o(X) under RMS. The determinant selector Λ₂(n(n+2))=2Λ(n)Λ(n+2) on odd n tags the correct positive prime-pair measure. Smooth estimates for every ψ supported in (1,2), applied at all positive rescalings of X, give weak convergence of that measure divided by X on every compact interval of positive heights. Cover such intervals by rescaled copies of (1,2); smooth upper and lower approximations of an interval then recover its unweighted mass, since Lebesgue measure has no atoms at the endpoints. This last removal of smoothing uses positivity of the *prime* measure, not hypothetical positivity of the signed Liouville sum.

## Comparison with the previous hypothesis

If M_q is the previous maximum over individual roots and cumulative endpoints, then |C_q(t)|≤τ(q)M_q. The occupancy bound is |C_q(t)|≪τ(q)X/q for q≤X^θ with θ<1. Thus the left side of RMS is ≪X Σ τ(q)²M_q, which follows from the previous log-saving level by the same divisor-moment Cauchy–Schwarz. The new test does not request any per-root estimates or endpoint maximum. In dyadic modulus blocks roughly at Q, its scale is a total time mean square o(X²/Q), with the stated log margins. A heuristic square-root cancellation level would instead produce total size about X times log factors in such a block. The gap is still arithmetic: [fixed-coefficient logarithmic Chowla](https://arxiv.org/abs/1509.05422) gives neither this power range in q nor the moving endpoint statistic. The weighting and the actual squarefree quotient test should not be conflated with an unsigned count at a single cutoff.
