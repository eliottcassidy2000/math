# Exactly which intermediate-mass weights can see a two-orbit tradeoff

Use [the extremal doubling placement](https://github.com/eliottcassidy2000/math/blob/7a77337864cefe2beae4564de91ecf3228a4433d/research/riemann-arithmetic-tensor-doubling-maximal-two-orbit-frontier.md) and the [one-outlier curvature formula](https://github.com/eliottcassidy2000/math/blob/940c92a3a1fadb337b05568924d504c97983a5bb/research/euclid-arithmetic-tensor-one-outlier-orbit-frontier-curvature.md). Keep the omitted absolute marks 1 and 2. At integer masses 3 through 10 the one-outlier frontier has a concave portion followed by a convex portion. The inflection is not the weighted visibility threshold; a *global endpoint tangent* sets it.

Write the omitted scores as F(u), G(u) as in the linked formula, and regard y(x)=G(F^{-1}(x)). For the sampled nondominated distances put x_j=F(u_j), y_j=G(u_j) in increasing x order, j=0,...,J, and let s_(ij)=(y_j−y_i)/(x_j−x_i). An interior choice j uniquely wins for a positive weighting exactly when
```
s_(j−1,j) > max( s_(j,j+1), s_(j,J) ).
```
Both extremes uniquely win for some weights. This costs a single pass, and distinguishes strict visibility from collinear ties.

**Proof.** Let s=y'. It strictly decreases then increases. For fixed x_j, the derivative of the right secant at z>x_j has sign equal to that of H(z)=(z−x_j)s(z)−(y(z)−y(x_j)). Since H'=(z−x_j)s', the right secant can only decrease and then increase (either phase may be absent). Its maximum over later sites is therefore at the next site or at the far endpoint. Any line strictly above all other points through j must have slope greater than both right secants and less than the immediate left secant. Conversely assume that strict interval exists. We claim the immediate left secant is the smallest left secant. If x_j is in the concave zone this follows by averaging the decreasing derivative. If x_j is on the increasing side, s(x_j)<=s_(j,j+1)<s_(j−1,j). The maximum derivative over [x_(j−1),x_j] must then come from the left endpoint, because the derivative has just one valley. Earlier points lie in the decreasing zone and have derivative at least s(x_(j−1)), so extending the left interval only increases its secant. This proves the claim. All secants are negative, so an intervening slope is realized by positive objective weights.

## Limiting fraction of distances visible to weights

Let u_* be the unique point strictly before the inflection such that
```
G(1)-G(u_*) = [G'(u_*)/F'(u_*)] * (F(1)-F(u_*)).
```
Existence and uniqueness: expressed in x=F(u), the left minus right side starts strictly negative (s(0)=0) and increases strictly up to the inflection. It is positive there because the subsequent curve is strictly convex, then decreases to zero at the right endpoint. The least concave majorant is the original curve through u_* and the chord from there to u=1. Indeed the chord is tangent at u_*, stays above the rest of the curve by the one turn of s, and any concave majorant must dominate that chord. All sampled sites below u_* are exposed; the continuously concave tangent proves that directly. On every compact subset strictly inside (u_*,1) the chord is strictly above the curve. Chords between actual mesh sites approaching u_* and 1 dominate it there for sufficiently large p. Thus over primes p=3 mod 4, only an o(p) number of supported sites can lie beyond u_*, apart from the endpoint, and the limiting fraction is
```
2 arcsin(u_*) / pi .
```
Here u=-cos(2*pi*d/p), and the Pareto interval is asymptotically d/p in [1/4,1/2]. Numerical fractions for masses 3,...,10 are respectively 4.956%, 13.384%, 22.602%, 32.268%, 42.556%, 53.995%, 67.991%, 96.557%. These are evaluations of the exact tangent equation, not prerequisites for the proof. Mass two has limiting fraction zero; from mass eleven all distances are visible. This remains a one-outlier theorem, not a classification of general integral split measures.
