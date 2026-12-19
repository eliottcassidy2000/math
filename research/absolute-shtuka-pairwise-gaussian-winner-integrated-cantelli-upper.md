# Integrated conditional variance improves the winner upper constant to π/2

In the [square-root winner problem](./absolute-shtuka-pairwise-gaussian-winner-square-root-sharp-order.md), let U be a named uniform score with m rivals, all pairs completely independent and uniform. Then
```
Pr(U wins) ≤ arctan(√m)/√m .
```
Thus the asymptotic upper constant is at most π/2, rather than 2. The [ordered-bin construction](./absolute-shtuka-pairwise-gaussian-many-bin-winner-0986.md) gives a lower constant above 0.986; the constants are not asserted equal. The same upper bound holds for independent standard Gaussian pair marginals by transforming each score monotonically to uniform.

## Keep the conditional win profile when pricing every threshold

Let q(u)=Pr(U wins | U=u), defined almost everywhere. For t∈(0,1) let C_t be the number of rivals exceeding t. Pairwise independence gives
```
E(C_t | U=u)=m(1−t)=λ_t,   Var(C_t)=m t(1−t).
```
When u≤t, a win implies C_t=0. A nonnegative variable of mean λ with probability r of zero has variance at least λ²r/(1−r), by Cauchy–Schwarz on its positive part. Thus
```
∫_0^t q(u)/(1−q(u)) du ≤ t/[m(1−t)].
```
Here the left side comes from the conditional variance, and the total variance is its expectation because the conditional mean was constant. This is stronger than bounding the unconditioned empty-bin event at a single threshold.

Rescale x=√m(1−u), write M=√m and f(x)=q(1−x/M)/(1−q(1−x/M)). For every 0<x≤M the inequality becomes
```
∫_x^M f(s) ds ≤ 1/x−1/M = ∫_x^M ds/s² .
```

## The optimizing comparison profile for all these tail bounds

The function φ(z)=z/(1+z) is concave. Compare pointwise to f₀(x)=1/x²:
```
φ(f)−φ(f₀) ≤ g(x)(f−f₀),  g(x)=φ′(f₀)=x⁴/(1+x²)².
```
The weight g is increasing with g(0)=0, so the displayed tail domination gives ∫g f≤∫g f₀. For example write g(x)=∫₀ˣ g′(t)dt and use Tonelli; the right integral is finite at zero. It follows that
```
√m Pr(U wins) = ∫_0^M φ(f(x)) dx
             ≤ ∫_0^M dx/(1+x²) = arctan M.
```
The comparison profile saturates this *relaxed* family of tail inequalities. Simultaneous realizability by a joint score law is a separate question, so the proof does not claim sharpness.

The [Farey winner law](./absolute-shtuka-pairwise-gaussian-farey-winner-law.md) uses an exact order model at a weaker scale. The [fixed-layer Gaussian height envelope](./absolute-shtuka-gaussian-bounded-density-sharp-height-envelope.md) instead bounds densities relative to an independent full product; no such density assumption enters here. The [Gilbreath span–tag frontier](./gilbreath-width-seven-raw-span-optimal-adaptive-read-frontiers.md) is a separate case in which conditioning on the available report changes the useful bound. No other formal source clauses are asserted.
