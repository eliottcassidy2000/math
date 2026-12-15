# Conditional limit law for the endpoint tent's singular-series weight

The [endpoint pair ledger](https://github.com/eliottcassidy2000/math/blob/65acfd06364a72ff7b8c3273f5d65037c5302a00/research/nemenyi_gilbreath_endpoint_singular_second_moment_primitive_root_ledger_20261215.md) isolates an Artin-sensitive second moment. In fact the primitive primes control the loss of admissible endpoints and an exactly compensating deterministic scale. After conditioning and removing that scale, only a convergent random product remains. This is a law of singular-series weights, not of sampled prime tuples.

Take scale 2 and depth h in the [undilated tent](https://github.com/eliottcassidy2000/math/blob/ff0a831ada197abd1040d5408a29dfa182b1abb4/research/gilbreath_sharp_endpoint_tent_undilated_prime_admissible_near_ties.md), with either fixed near-tie progression of H=2^(h−1) endpoints. Write X_h for the singular multiplier of inserting the anchor, set to zero on inadmissible endpoints. Put

    P_h=(3/2) Π_(5≤p≤h+2 : 3/2 primitive mod p) p/(p−1).

Then Pr(X_h>0)=(1+o(1))/P_h. For each fixed real λ>0,

    E X_h^λ = 2^λ P_h^(λ−1) [Π_(p≥5 nonprimitive) E Z_p^λ] (1+o(1)),

where independent Z_p have occupancy ν=ord_p(3/2). Their values are p/(p−1) with probability ν/p and p(p−ν−1)/[(p−1)(p−ν)] otherwise. Consequently, **conditional on admissibility**, X_h/(2P_h) tends in law and in all positive integral moments to Π Z_p, a positive random product of mean one. There is no hypothesis about divergence of the Artin reciprocal prime sum.

## From the local factors to the short mean

At each saturated unpinned prime (3 or a primitive prime up to h+2), the multiplier is zero on the hole and p/(p−1) elsewhere. Its λ-moment is exactly (p/(p−1))^(λ−1). The pinned 2 contributes 2^λ. The survival probability is the existing undilated-tent Bonferroni count. In a nonsaturated cycle the multiplier R has mean 1 and variance ν/[(p−1)^2(p−ν)]. For x∈[0,2], the absolute Taylor remainder |x^λ−1−λ(x−1)| is at most C_λ (x−1)^2. At a nonprimitive prime p≤h+2, ν is the full order and at most (p−1)/2, so these local factors converge absolutely. At p>h+2, bounding ν by k=h+1 shows that the variance tail is O(log(k+2)/k), even summing over all integers beyond k+1.

Here is the averaging step, using the setup of the [short-progression average with k=O(log H)](https://github.com/eliottcassidy2000/math/blob/dacd425ceb0147c38189dca0d92ee04fb63efd06/research/gilbreath_singular_endpoint_mean_growing_logarithmic_sites.md). The nonzero differences are polynomial in H. Choose y=c_λ log H so that the unpinned primorial W through y has W^(λ+1)≤H^(1/4). The truncated λ-power is W-periodic, at most W^λ, and has exactly the CRT product as its mean over a cycle. The incomplete period and at most O(k) collisions are negligible relative to the product, which is bounded below by a constant times 1/log(h+2).

The product of the positive tail factors raised to λ is bounded uniformly: only hits can raise it, the primes y<p≤(log H)^3 have bounded reciprocal sum, and beyond there the log of the product of all nonzero differences is O(k log H). Over each fixed W-class, for y<p≤√H the average of |R^λ−1| is at most O_λ(ν/[p(p−1)]+W/H), because |x^λ−1|≤C_λ|x−1| on [0,2] and the full-residue absolute error is 2ν/[p(p−1)]. Summation is o(1), specifically O_λ(k/(y log y)+W/√H). Beyond √H the nonhit errors sum O(k/√H) and at most O(k) hits cost the same. These relative errors are uniform on each W-class, so telescoping the bounded positive tail and multiplying by the nonnegative truncated weight preserves them. The infinite tail of the ideal product changes the result by o(1) by the same local bounds. This proves the formula even with the zero weights included.

## Conditional convergence

Divide the unconditional moment formula by the survival probability and by (2P_h)^λ. This gives the moments of the asserted limit. The nonprimitive random product converges in L², because its mean-one partial products are a martingale with second moment a convergent product; it is positive since its independent log factors have summable means and variances. Its moments determine the law: at integral n, the p≤n product of the local maxima is at most n (telescope even over all integers), and at p>n, Taylor around 1 gives E Z_p^n≤exp(C n²/p²). Thus the nth moment is ≤(C'n)^n, and an exponential moment exists near zero. Tightness and uniform integrability using higher moments identify the conditional distribution. Even if the Artin product diverges, it has disappeared entirely from this conditional law.

[Prime menu versus bounded union cover](https://github.com/eliottcassidy2000/abstract-structures/blob/379560e64a99df6d4f24835019032dae2/abstract-concepts/coarse-mesh-prime-menu-and-bounded-union-cover.md) and [shifted occupancy](https://github.com/eliottcassidy2000/math/blob/1668c70f3598dea688778fe4996b16d5248ba230/research/gilbreath_endpoint_tent_exact_per_prime_singular_factor.md) supply the archive comparison. The [Gilbreath docket](https://github.com/eliottcassidy2000/each-problem/tree/main/gilbreath) still needs the separate consecutive-prime and leading-wall arguments.
