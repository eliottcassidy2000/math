# One common hole sieve supplies all six cap-eight words at once

Beyond the [sharp many-window order](https://github.com/eliottcassidy2000/math/blob/34062cc7047f738cea13bb1426d9d8b2cd10b309/research/ramanujan-gilbreath-cap8-fold39-many-window-sharp-asymptotic-order.md), the randomized missing-residue construction simultaneously supplies concentration for **all six marked types**. Let J be an interval of length N comparable to k(log k)^41, M=223092870, and H one of the fixed 41-position words with its start mark r_H mod M. Choose one independent uniformly random hole at each prime p≤41k not dividing M; keep the named zero hole at primes dividing M. Write Z_H for the number of marked starts of H in J surviving this common sieve. Then, uniformly in the location of J,
```
Z_H = (1+o(1)) E Z_H, simultaneously for all six types with probability 1−o(1).
E Z_H ∼ A_H N/(M (log k)^41),
A_H = exp(−41γ) ∏_(p|M)(1−1/p)^−41
                    · ∏_(p∤M)(1−ν_H(p)/p)/(1−1/p)^41.
```
Here ν_H(p) counts the distinct offsets mod p. Each A_H is positive by the [single-word admissibility certificate](https://github.com/eliottcassidy2000/math/blob/a3910a518fa9b59f19fbc2a53020705832e8b810/research/gilbreath-cap8-fold39-four-window-trillion-span.md). In particular any prescribed proportions q_H≥0 summing to one can be packed with a single common choice of holes, in span at most (C+o(1))k(log k)^41 for any fixed C>M max_H(q_H/A_H). The six marks are distinct, so a start cannot be counted as two types. If types are unconstrained, any C>M/(Σ_H A_H) works by keeping any k surviving starts. These are constructive upper constants for the modular model, not optimal constants or statements about actual prime counts.

## Second moment

Set y=c log N for a sufficiently small absolute c. For two starts x,x' of one fixed word H put d=x'−x. The local joint survival ratio after dividing by the two marginal probabilities is
```
R_p(d) = [1−(2ν_H(p)−|H ∩ (H+d) mod p|)/p]/(1−ν_H(p)/p)^2,
```
where the intersection is of the two residue sets. At each p this has mean exactly 1 over d mod p: the average intersection size is ν_H(p)^2/p. The product for p≤y not dividing M therefore has mean 1 over its CRT period in the candidate-index variable x'=r_H+M j. Its period is at most N^1/2 if c is small (by the Chebyshev bound for the sum of prime logarithms). For each fixed x, averaging this nonnegative periodic product over the N/M+O(1) successive candidate indices incurs relative error O_M(N^−1/2): bound the incomplete last period by one whole period.

Exclude the O_H(N) exceptional ordered pairs where d equals a literal offset difference in H−H. On every other pair, a collision at p>y requires p to divide one of the nonzero integers d+h−h', all O_H(N). Over primes >y the total reciprocal weight of divisors of each such integer is O_H(log N/(y log y))=O_H(1/log log N). All noncolliding large factors are 1+O_H(p^−2), so the entire large-prime ratio is 1+O_H(1/log log N) uniformly on nonexceptional pairs. For exceptional pairs, the full survival ratio is at most the reciprocal of the marginal survival probability, O_H((log k)^41); the short product is bounded in the same way using the short marginal. Their total contribution to the pair average is o(1). Thus E Z_H²/(E Z_H)²=1+O_H(1/log log N). Chebyshev and a finite union bound give simultaneous concentration without assuming independence between the six counts. The expectation formula is the single-word sieve product and Mertens.

After selecting exactly k survivors, primes above 41k cannot obstruct the union. Remaining named holes can all be moved to zero by the same CRT translation that preserves the fixed marks mod M. The three archive checks are the shared-incidence union rather than separate holes, physical address dependence through the difference multiset, and the finite-window phase average rather than a presumed independence of overlapping windows. This does not produce a prime occurrence or remove the cap.
