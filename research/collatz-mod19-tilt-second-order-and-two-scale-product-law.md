# Second-order crossover and two different product scales in the mod-19 wedge

The [product-tilt crossover](https://github.com/eliottcassidy2000/math/blob/5657b9967989a1734d19033a4511e306af9320ae/research/collatz-mod19-product-tilt-crossover-and-prime-zero-audit.md) gives the first-order wrapped fraction. The next term has two sources: the removed axis-tail factor pairs change the constant by one, and the wrapped bands contribute a weighted mean of their log-product offsets. Both can be kept exactly. The same calculation identifies the conditional product distributions, not only the total mass.

Use the same positive triangular wedge of M=19k and N=2M±19, with k odd, and weights (ab)^s. Write L=log M, l=log L, and for t=1,2 put
```
a_t=log(19/(8t)),       λ_t=2t/19,
A=a_1+a_2,             μ=(a_1 log λ_1+a_2 log λ_2)/A.
```
For a fixed wanted wrapped fraction τ strictly between zero and one, set c_τ=log(τ/(1−τ))−log A. The unique finite-board exponent satisfying that fraction obeys
```
s_τ = (l+c_τ)/L + [2γ−2 − (1+μ)(l+c_τ)]/L²
      + O((log L)^2/L³),
```
where γ is Euler's constant. The correction and error are uniform when τ stays in a compact subinterval of (0,1). The two signs for N have the same displayed terms. The older limiting crossover neglects a correction of order log log M/(log M)^2 to the exponent.

## Exact constant from the unwrapped part

Write U for unwrapped mass and V for the sum of wrapped masses. For all s in a fixed small neighborhood of zero, the divisor hyperbola estimate together with partial summation gives
```
U = M^(1+s)/(2(1+s)) [ L + b(s) ] + O(M^(1/2+s)),
b(s)=2γ−3+2^(−s)+s/(1+s).
```
Indeed, unordered factor pairs add half the square count to half the ordinary divisor sum. The square term is O(M^(1/2+s)). Prior to imposing the coordinate cap, the ordinary divisor summatory function is x log x+(2γ−1)x+O(sqrt(x)); its weighted half gives the bracket L+2γ−1+s/(1+s). The cap H=(M−1)/2 removes exactly (1,n) for H<n<M: if a≥2 then b≤(M−1)/2 automatically. Removing those weighted terms subtracts 2−2^(−s) from the bracket. This proves the formula including the term b(0)=2γ−2.

The [wrapped strip counts](https://github.com/eliottcassidy2000/math/blob/4d99483c095d1d087dfe2e810497ddf7b231d8a8/research/heraclitus_collatz_mod19_central_wedge_exact_layers_aliquot_weights.md) yield
```
V = (M^(1+2s)/2) (a_1 λ_1^s+a_2 λ_2^s)(1+O(M^(-1/3))).
```
All products in strip t differ from λ_t M² by O(M), uniformly in the sign. Taking the log odds in the critical window s=O(l/L) gives
```
log(V/U) = sL − l + log A + (1+μ)s − (2γ−2)/L
           + O(l²/L²).
```
Solving for the specified log odds gives the displayed expansion. Existence, uniqueness and confinement to the critical window follow from strict monotonicity and the first-order crossover.

## What a weighted cell looks like

Sample one cell with probability proportional to (ab)^s, at s=(l+c)/L with fixed c or at s=s_τ.

- **Given unwrapped:** log M−log(ab) converges in law to a rate-one exponential. For fixed z≥0, its survival probability is the weighted unwrapped count through M exp(−z) divided by U. The divisor hyperbola main term gives exp(−(1+s)z)(L−z)/L→exp(−z), and the removed tail and square corrections are lower order.
- **Given wrapped:** log(ab)−2log M converges to two point masses at log λ_1, log λ_2 with masses a_1/A, a_2/A. Individual strips have no macroscopic spread on this scale.
- **Without conditioning:** log(ab)/log M tends to a two-point law at 1 and 2, with mass τ at 2 when s=s_τ. Because that normalized log product is uniformly bounded, its variance tends to τ(1−τ). The derivative of the wrapped fraction at s_τ, divided by log M, also tends to τ(1−τ): the exact derivative is τ(1−τ) times the gap between the wrapped and unwrapped mean log-products.

Thus a vanishing change in weight moves mass between two distinct product scales rather than smoothly moving one typical product. This still selects among the same equal-entry cells and produces no new Collatz join or Gilbreath wall constraint.
