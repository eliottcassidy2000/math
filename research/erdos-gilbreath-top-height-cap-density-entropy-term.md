# Binary entropy is the second term of the Gilbreath cap cliff

Let ρ_n be the density, among positive integer caps divisible by 3, for which a depth-n top-height template is admissible at every prime. This is formal cap admissibility, not prime-window realization. Put x=2^floor(log₂ n), u=n/x and L=log x (natural log). Uniformly for x≤n<2x as x grows through powers of two,
```
log ρ_n = −θ(x+1) + log(6)
          + (x/L) [h(u/2)−log(2)] + O(x/L²),
h(s) = −s log(s)−(1−s) log(1−s).
```
Here θ(y)=Σ_(p≤y) log p, and 0 log 0=0. The entropy correction is zero at the start of a block and approaches −log 2 at its upper edge after normalization by x/log x. In particular the jump from depth 2x−1 to 2x satisfies
```
log(ρ_(2x−1)/ρ_(2x)) = x − (log 2) x/log x + O(x/(log x)²).
```

## Uniform estimate including the dyadic edge

Start from the [exact CRT product and leading rate](https://github.com/eliottcassidy2000/abstract-structures/blob/dc62691d70430092698d6cd99a1936b050724576/abstract-concepts/gilbreath-top-height-cap-density-dyadic-jumps.md). For x≥4 its forced-prime factor has log −θ(x+1)+log 6, because the condition is relative to 3-divisible caps and 2 is not used. For the remaining primes x+1<q≤n the logarithm of the factor is log((2q−2−n)/q). Replace this by f_u(q/x)=log(2−u/(q/x)): the error per q is O(1/(q−x)), since n≤2x−1. Summation over integers costs O(log x). The at most two primes at n+1,n+2 contribute O(1/x). When n=x the product is empty for sufficiently large dyadic x (x+2 is then even); handle this endpoint with f_1 integrated over the empty interval.

On [x+1,n], whenever the interval is nonempty, the monotone function f_u(t/x) has supremum norm and total variation O(log x), uniformly even for n=2x−1. Partial summation with the [quantitative prime number theorem](https://arxiv.org/abs/2206.12557) therefore replaces its prime sum by
```
x ∫₁ᵘ f_u(v)/(L+log v) dv
```
with error O(log x + x L exp(−c√L)) for an absolute c>0; extending the lower endpoint to 1 costs at most O(log x). (For n=x+1 the sum is empty and the integral satisfies the same error bound.) A convenient uniform dominating function, for 1<v≤u≤2, is −log(2−2/v). It is integrable on [1,2]. Expanding the denominator with this domination proves the uniform error O(x/L²), and elementary integration yields
```
∫₁ᵘ log(2−u/v) dv = −[u log u + (2−u) log(2−u)]/2
                     = h(u/2)−log 2 .
```
More generally, for any fixed r≥1 the coefficients of x/L^(j+1) for 0≤j<r are exactly (−1)^j ∫₁ᵘ f_u(v)(log v)^j dv, with uniform remainder O_r(x/L^(r+1)). Applying the same quantitative prime number theorem to the forced-prime sum gives the stated jump.

This is an explicit phase profile, as in the project's [dyadic seam comparison](https://github.com/eliottcassidy2000/math/blob/940a3c36b98e46de0474e3d8fd42df8dfccad2ae/research/erdos-balanced-dyadic-seams-count-and-profile-weighted-limits.md), but the profile here comes from prime counting and a binary entropy integral, not from that seam's weighting law. Sieve evaluation at x=2^20 gives the second product's log times log(x)/x as −0.12961 at u=1.5 and −0.68362 at n=2x−1, versus the entropy terms −0.13081 and −0.69314. The arithmetic still has not supplied a lower bound for the frequency of actual prime runs or resolved Gilbreath's leading column.
