# The repeated-root boundary in normalized clean CRT tails

The [normalized infinite-tail test](https://github.com/eliottcassidy2000/math/blob/bda560008759892a556246a34f9b2bcc5663b5f4/research/gilbreath-clean-tail-permanent-nonreal-below-binomial-variance.md) detects a permanent failure when the limit has a nonreal root. A repeated **real** root also forces permanent failure. This implements the suggestion to reserve clean primes and apply them after taking the normalized limit.

## Exact criterion

Let F be a probability generating polynomial of degree d for an incoming survivor count. Use an infinite clean bank with eligible counts a>d and Σ a^(-2)<∞. For a finite bank let s=∏(1−1/a), and normalize the ensuing count PGF as H(y)=F_after(1+y/s). Then there is a limiting polynomial H∞ of degree d. These are equivalent:
1. Some finite prefix gives a Poisson–binomial count.
2. Some finite subset of the bank gives a Poisson–binomial count.
3. H∞ has d distinct real roots.

In case 3 every sufficiently long prefix works. If H∞ has any nonreal or repeated root, no finite subset works, even the empty one. The condition is vacuous and valid for degree zero.

## Proof

In this normalization a clean prime multiplies the coefficient of y^j by g_a(j)=(1−j/a)/(1−1/a)^j. For fixed j≤d each factor is positive, and log g_a(j)=O_d(a^(-2)) for large a. Hence the products converge to nonzero values, uniformly over the finitely many coefficients, and the degree cannot drop. All normalized operators commute. The constant is one and all coefficients are nonnegative, so any real-rooted limit has only strictly negative roots.

The operator is a positive rescaling of y after applying H↦H−(y/a)H′. If H has only negative roots, this step reduces every old multiplicity by one, and all inserted roots are simple and disjoint from the old roots. To see this, write the distinct old roots as ρ_i<0 with multiplicities e_i. Off the old roots, the new zeros solve
```
y H′(y)/H(y) = Σ_i e_i y/(y−ρ_i) = a.
```
The left side is strictly increasing on each interval separated by the poles, since the derivative of y/(y−ρ) is −ρ/(y−ρ)^2. It rises from d to +∞ below the first pole and from −∞ to +∞ between consecutive poles. Above the final pole it rises toward d<a, and has no solution. Locally at an old root the derivative term reduces multiplicity by exactly one. This both preserves negative real-rootedness and proves strict smoothing after at most d−1 steps.

Now suppose a finite subset yields a real-rooted PGF. Reserve d−1 unused steps. Process every other unused step and take the normalized limit; that polynomial is still real-rooted by closure, with unchanged degree and no zero root. Apply the reserved steps *after* the limit. They give d distinct real roots, and commutation plus coefficient convergence identifies the result with H∞. Conversely, if H∞ has d distinct real roots, choose d disjoint real intervals whose endpoint signs alternate across each root. The normalized polynomials eventually retain all those signs, hence have d real roots. Transforming back preserves real-rootedness. A PGF with nonnegative coefficients has no positive real roots, and its normalized linear factors give independent Bernoulli summands in law. This proves all implications.

The [clean count law](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) begins with a fixed count. This criterion applies to mixed incoming laws too, and does not require a real-rooted prefix. It is about count factorization, not independence of named sites or prime endpoints.
