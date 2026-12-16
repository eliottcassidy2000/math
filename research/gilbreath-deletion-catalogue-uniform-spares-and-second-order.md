# Uniform spare-label asymptotics and the affine-tail correction

This takes the [all-depth recurrence](https://github.com/eliottcassidy2000/math/blob/131c5294a175644c33c5a81b112937325e50cd23/research/gilbreath-exact-deletion-proof-diameter-at-every-depth.md) and the [one-spare singular expansion](https://github.com/eliottcassidy2000/math/blob/1e030195ca276bf3a97a1e8e92f66c9fe64df57f/research/gilbreath-one-spare-label-factorial-asymptotic.md) one step further. Put α=1/e, and let D(d,s) be the minimum diameter at depth d with d+1+s labels. For s≥1, uniformly even when s grows arbitrarily quickly with d,
```
D(d,s) / (d^(s−1) D(d,1))
  = 1 − (1−d^(1−s)) [ α/d² + (1+α)/d³ + O(d^−4) ].
```
The one-spare term itself satisfies
```
D(d,1) = C d! d^(−α) [1 + (1−α/2−α²/2)/d + O(d^−2)] ,
```
with the same explicit positive constant C as in the earlier analysis.

## Derivation

Write a_n for the universal prefix, and G(z)=Σ a_n z^n/n!. In the notation of the earlier analysis the nonanalytic term is −J H(z), with
```
H(z) = (1−z)^α exp(z−∫_0^z b(t)dt),
b(z) = (e^(−z)−α)/(1−z).
```
The quotient b is entire with b(1)=α. Taylor-expand the analytic exponential at z=1: the relative coefficient of (1−z) is α−1. The two leading transfers, using [Flajolet–Odlyzko](https://epubs.siam.org/doi/10.1137/0403019), thus give
```
a_n = C n! n^(−1−α) [ 1+c/n+c2/n²+O(n^−3) ],
c = α(α+1)/2 + (α−1)(−α−1) = 1+α/2−α²/2.
```
Here α(α+1)/2 is the first correction to the exact binomial coefficient of (1−z)^α; the other term is the ratio Γ(−α)/Γ(−α−1) times the relative linear coefficient. The existence of the shared c2 and the stated error follow by expanding the analytic multiplier one term further, so it cancels to the order needed in taking consecutive ratios. The analytic local term contributes no singular coefficients.

Consequently
```
a_(d+1)/a_d = d−α + (α²−1)/d + O(d^−2).
```
Let F_d=(d a_d−a_(d+1))/(d−1) be the affine tail's exact fixed point. The preceding ratio gives
```
F_d/a_(d+1) = α/d² + (1+α)/d³ + O(d^−4).
```
Finally the affine recurrence solves exactly to D(d,s)=F_d+d^(s−1)(a_(d+1)−F_d). The dependence on s is only the exact factor 1−d^(1−s), which is in [0,1], so the error is uniform. When s=0 the exact value is instead 2^d−1: the factorial jump is at the first extra label, not the second.

This sharpens a deletion-proof catalogue bound. It neither estimates the span of a sieve-selected prime block nor settles Gilbreath's left edge.
