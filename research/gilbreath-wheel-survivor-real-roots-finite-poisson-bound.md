# The finite wheel survivor count is exactly Poisson-binomial

In the [wheel completion law](https://github.com/eliottcassidy2000/math/blob/d3067f8b254b2c9a684d39b1802f7e697e996d1a/research/gilbreath-wheel-completion-poisson-law-and-span116-first-guard.md), fix h named holes once all remaining prime vetoes are distinct and eligible. Across primes p, put a_p=p−m, the number of eligible phases with m mandatory marks. The actual survival bits need not be independent. Nevertheless their **sum** W has exactly the law of a sum of h independent, generally unequal Bernoulli variables. This holds for every finite cutoff, with no limiting prime estimate.

## A differential operator preserves negative roots

Given a surviving count j, the next prime changes it to j−1 with probability j/a and otherwise leaves it fixed, where a=a_p>h. Hence the probability generating polynomial f(z) updates to
```
g(z) = f(z)+(1−z)f'(z)/a.
```
If f has degree h and simple negative real roots, then g at each root has the sign of f' there. The leading coefficient is multiplied by 1−h/a>0. Therefore there is one root of g to the left of the smallest root of f, and one in each consecutive root interval. This accounts for all h roots and keeps them negative. Approximation gives the same preservation for repeated or zero roots, including the starting f(z)=z^h. Factor the final polynomial over the real numbers and normalize at z=1. Each factor with root −b, b≥0, is (z+b)/(1+b), the generating polynomial of one Bernoulli variable. The independence exists at the count level, not at the named-hole level.

## Exact finite error from just two reports

Write μ=E W=h∏_p(1−1/a_p). If the Bernoulli parameters above are θ_i, then their squared sum is exactly
```
∑ θ_i² = μ²−E[W(W−1)]
       = μ² [1−(1−1/h)∏_p (1−1/(a_p−1)²)].
```
The last equality is the second factorial-moment calculation, using (1−2/a)/(1−1/a)²=1−1/(a−1)². For h≥1 this gives the explicit total variation bound
```
d_TV(W,Poisson(μ)) ≤ μ² [1/h+∑_p 1/(a_p−1)²].
```
For completeness, couple each Bernoulli(θ) to a Poisson(θ): its total variation distance from the Poisson variable is θ(1−exp(−θ))≤θ², by comparing their masses at 0 and 1 and the Poisson upper tail. Independent couplings and the union bound give the inequality. In particular this bounds the absolute error in the finite completion probability exp(−μ), without passing to the Gumbel limit. After a starting wheel B with m≤B/2 and B large, the sum is O(1/B) by comparison with the full integer reciprocal-square tail.

This is complementary to [negative association of named wheel ports](https://github.com/eliottcassidy2000/math/blob/256b40bf4623d7e11b61ddb4ae7e8581eda41aad/research/gilbreath-bridge-wheel-negative-association-orbits.md): the count admits an independent representation, but that representation has forgotten the physical hole labels. Neither statement is a distribution theorem for actual primes.
