# A wide logarithmic cutoff removes the five-squareful tail

The [one-octave pooled transfer](https://github.com/eliottcassidy2000/math/blob/0ed88a4a1c6eb259a8298b856bc1dd7082f15d74/research/hardy-littlewood-pooled-octave-chowla-with-single-log-saving.md) puts the cutoff on the complementary divisor. The [squareful interior cancellation](https://github.com/eliottcassidy2000/math/blob/a62be6e2a5a587e513b392e666a67910bb8cdc81/research/hardy-littlewood-chowla-squareful-interior-cancellation.md#combining-with-the-pooled-complementary-cutoff) then removes interior moduli with three or more distinct squared prime factors. The transition need not lose all of this cancellation: spend some of the existing exponent slack to smooth over **a fixed positive fraction of log X**, not over a factor of two. Each square gate then gains a logarithm everywhere.

## A refined sufficient criterion

Assume Dirichlet GRH and fix θ in (37/38,1). Write
```
s(q) = #{p : p² divides q},       C_q(X) = sum_{X<n≤2X, n odd, q|n(n+2)} λ(n)λ(n+2).
```
For any fixed η>0, it is sufficient to have the following five bounds, for j=0,1,2,3,4:
```
sum_{odd q≤X^θ, s(q)=j} |C_q(X)| ≪ X (log X)^(j−2−η).
```
For j=0 the displayed bound may be weakened to o(X/log² X), since the coefficient bound is pointwise with G(q)=1. The j=0 class is squarefree; at j=2 only a log^η saving from X is needed, and at j=4 the target can exceed X. **No bound on C_q beyond occupancy is needed for s(q)≥5, even in the transition.** This is an alternative sufficient collection of open estimates, not a proof of Chowla or the triangle bound. We do not assert that five is optimal.

## Product weight and the full squarefree expansion

Choose fixed r with 2−θ<r<39/38 and δ>0 small enough that 2−r+δ<θ. Set y₀=(2−r)log X and let a fixed smooth function χ be one on (−∞,0] and zero on [1,∞). Use
```
F_X(y) = y² χ((y−y₀)/(δ log X)).
```
In the second von Mangoldt selector the complementary part has weight F_X(log l). The short part is log²(P/d) times one minus the cutoff multiplier, where P=n(n+2) and l=P/d. Its support is d≤5X^r, it equals the full quadratic weight for d≤X^(r−δ)/3, and the two-variable summation-by-parts estimates in the [pooled proof](https://github.com/eliottcassidy2000/math/blob/0ed88a4a1c6eb259a8298b856bc1dd7082f15d74/research/hardy-littlewood-pooled-octave-chowla-with-single-log-saving.md) apply unchanged. In particular log-derivatives of the multiplier are O(1/log X), not larger than for the original cutoff. The signed CRT discrepancy is power-saving under the inherited GRH cutoff, and the tails of the CRT Euler-product log moments start at a fixed positive power of X. Thus the same main term results.

After the complete squarefree expansion, q=l e². All q>X^θ may be dropped at o(X): nonzero weights there require e>X^((θ−(2−r+δ))/2), since l≤X^(2−r+δ). Such starts have a square divisor of one of n or n+2 with root >X^((θ−(2−r+δ))/4). Count the starts as in the earlier proof, and use Cauchy–Schwarz with the same fixed divisor-moment bound; the polynomial saving beats every log factor. For the moduli that remain, **retain every squarefree e**, including those past any fixed logarithmic cutoff, so the finite differences are complete.

For S(q)={p:p²|q}, the coefficient multiplying C_q is
```
λ(q) · [∏_{p∈S(q)} (I−shift_{2 log p})] F_X(log q),
shift_h F(y)=F(y−h).
```
Indeed λ(q/e²)=λ(q), and choosing a squarefree e corresponds to choosing a subset of S(q). The points in the entire difference lie in [0,θ log X], because ∏_{p∈S(q)}p²≤q. For 0≤j≤5 we have sup |F_X^(j)|≪_δ (log X)^(2−j) there. Apply the integral identity for a difference to any j factors, and the sup-norm bound of 2 for each remaining difference. For j≤s(q), the absolute coefficient is
```
≪ (log X)^(2−j) G(q),       G(q)=∏_{p∈S(q)} 2(1+log p).
```
Independently, [the marked-boundary proof](https://github.com/eliottcassidy2000/math/blob/74404c4872c4269e3d22be01f0fe4f852289e6f0/research/hardy-twin-chowla-smoothed-squareful-boundary-five-primes.md) obtains the five-prime cutoff by keeping two named factors; here all roots remain pooled and the five separate budgets are the conclusion. One may instead use the exact product of the j selected log-prime factors; G makes the moment argument uniform. For q≤X^(2−r), F_X is quadratic at all arguments, so j≥3 in fact gives exact zero there.

## Pay by square support, including through the transition

The trivial occupancy bound gives |C_q|≪X·2^ω(q)/q for q≤X^θ. For every fixed k, the harmonic Euler product gives
```
sum_{q≤X^θ} G(q)^k |C_q| ≪_k X(log X)^2.
```
The p-factor differs from the unsquared-prime factor 1+2/p by a summable O_k((1+log p)^k/p²) term. Taking j=5 and the first moment, the whole s(q)≥5 sector then costs O(X/log X), deterministically. In a sector with s(q)=j≤4, take all j differences and apply Hölder with any fixed k>(4−j+η)/η (and k>1). The corresponding sufficient bound in the display above gives O(X (log X)^(−η+(4−j+η)/k))=o(X). All of these are estimates on the **signed full-block pool** per modulus. Neither individual root measurements nor maximal interval estimates enter.

The structural point is a separation between the *number* of square gates and their *logarithmic cost*. It is the same order-drop calculation as an iterated finite difference of a quadratic; the wide cutoff makes its higher derivatives small where the quadratic is no longer exact. The arithmetic remaining on the square-poor moduli has not been proved.
