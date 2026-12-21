# Critical second moment of the thin-shore torsion clock

This treats the boundary s=2 excluded by [the two-cycle moment theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/51456877a0758c3bccd39c5c685c43236bdda42c/abstract-concepts/gilbreath-thin-shore-second-moment-scale.md). As in [the random torsion law](https://github.com/eliottcassidy2000/abstract-structures/blob/b07e27ad2a4eb79f0579a69be6788e5fe9484e19/concepts/marked-path-jet-comparison/gilbreath-thin-shore-random-torsion-law.md), H is the gcd of the cycle lengths of a uniform derangement on n names. Remove the single n-cycle. Let h_j be the ordinary harmonic numbers, h_0=0. Uniformly over n,

    E[H²; H<n]
      = 1 + e Σ_{k|n, k≥2} (h_{k−1}/k) ∏_{p|n/k}(1−p⁻²) + o(1).

The product runs over distinct prime factors, and the error is absolute, not relative to the divisor sum. This is the critical case: after removing the same long cycle, the second moment tends to 1 on primes, has a different finite limit on powers of 2, and grows without bound along n=lcm(1,…,L). The gcd distribution converges in probability to 1 in all three cases.

## Keep divisor events instead of exact gcd events

Set J₂(d)=d²∏_{p|d}(1−p⁻²); it satisfies Σ_{d|a}J₂(d)=a² by multiplication and telescoping on prime powers. For d≥2 dividing n, write k=n/d. In an unconditioned permutation the probability weights for cycle lengths divisible by d have generating series (1−z^d)^(-1/d): a cycle of length j has weight 1/j. Extracting the coefficient at n, and removing the n-cycle weight 1/n, gives

    Pr(d|H, H<n) = (n!/D_n)/n · [Π_{j=1}^{k−1}(1+1/(dj))−1],

where D_n is the derangement count. Here divisibility already forbids fixed points, so conditioning introduces only the factor n!/D_n. The d=1 contribution is Pr(H<n)=1−(n!/D_n)/n. Multiply by J₂(d) and sum. Using divisibility, rather than isolating exact gcd atoms, avoids cancellation between many small cycle partitions at the endpoint.

## Uniform passage to the critical sum

For d≤n^(1/12) and d≥2, the product is at most exp((1+log n)/d)≤sqrt(e n). The total of these d in the exact moment is O(n^(-1/2) Σ_{d≤n^(1/12)}d²)=O(n^(-1/4)). Their linearized contribution is O(n^(-1) log n Σ_{d≤n^(1/12)}d)=o(1).

For the remaining d the product minus one is h_{k−1}/d+O((1+log n)²/d²), uniformly, by expansion at a nonnegative sum tending uniformly to zero. After weighting by J₂(d)/n, the total error is O(n^(-1)·τ(n)·(1+log n)²)=o(1), since a divisor pairs with one at most sqrt(n). Replacing n!/D_n by e costs o(1) by the alternating factorial series for D_n/n!; the linearized sum is bounded by (1+log n)h_n. Extending the sum to d=1 adds only h_{n−1}/n=o(1); d=n has h_0=0. Substitute k=n/d to get the formula.

## Three subsequences

- If n is prime, only order 1 survives removal of H=n. The displayed divisor sum is h_{n−1}/n.
- If n=2^a, the limit is 1+(3e/4)Σ_{j≥1} h_{2^j−1}/2^j, approximately 4.6395. In the divisor formula all terms except k=n carry the same factor 3/4, and the tail is bounded by a constant times Σ j/2^j.
- If n=lcm(1,…,L), every k≤L divides n and every prime-factor product is ≥1/2, by comparison with the telescoping product over all integers r≥2 of (1−r⁻²). This gives a lower bound 1+(e/4)(log L)²+O(1), by harmonic sum comparison with the integral of log x/x.

This is a distribution on finite matching masks; it does not assume those masks come from consecutive primes.
