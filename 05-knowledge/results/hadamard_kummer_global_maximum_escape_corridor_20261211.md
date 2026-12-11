# Escape corridor for the global Kummer maximum

Combine the [log-power edge bootstrap](https://github.com/eliottcassidy2000/math/commit/03d264ca2c29b0790ad062ddd54fcf697fb7be5e) with an unconditional bound at the other end. Under the same hard high-budget ensembles, suppose z=o(log log X) and Pr(B≥u)=exp(−O(z)), as in the proved saddle regimes. Then for any fixed A>0,

    Pr(there exists prime q | I(p) with q > sqrt(X)/(log X)^A | B≥u)
      ≪ (log log X)/(log X)^(1−o(1)).

## Two high-range estimates

1. For sqrt(X)/(log X)^A<q≤sqrt(X) log X, use the eligibility requirement p≡1 mod q. The ordinary Brun–Titchmarsh bound normalized by the count of p≡5 mod 8 in [X,2X] gives O(1/q) per q. Divide the range into O_A(log log X) dyadic pieces. The prime number upper bound gives O(1/log X) for the prime reciprocal sum on each piece. Hence the unconditional probability is O_A(log log X/log X).
2. For q>sqrt(X) log X, ord_p(2) <2sqrt(X)/log X. Thus p divides the integer product of 2^m−1 for 1≤m≤2sqrt(X)/log X. The logarithm of the product is O(X/log²X); each distinct divisor p in [X,2X] contributes at least log X, so there are O(X/log³X) such primes, giving unconditional probability O(log^(−2)X).

Dividing by Pr(B≥u)=exp(−O(z)) loses only (log X)^o(1), yielding the conditional upper estimate. Neither incidence argument has to remain valid after imposing the rare event.

## What remains unobserved

Set H=(log X)^(1/400). With conditional probability tending to one, there are no hidden marks between a sufficiently large polynomial cutoff z^J and H, and no marks above sqrt(X)/(log X)^A. Therefore the global maximum either equals the observable maximum up to H, or a hidden mark occurs in the one interval

    H < q ≤ sqrt(X)/(log X)^A.

The estimates leave this interval open. The existence of this corridor matters: local Poisson convergence of the outer marks and unweighted control on both outside ranges do not imply that Gumbel is the law of the genuinely largest index prime. The corridor is a localized analogue of the [escape identity at the Artin empty fibre](https://github.com/eliottcassidy2000/math/commit/49f5e2bd949379796de11b2bab8517cd8467c4c8).
