# Carmichael's next support gap is at most one for minima on up to four odd primes

**Status:** PROVED elementary. This is a structural exclusion, not a resolution of Carmichael's totient conjecture. December 10, 2026.

Use the [minimum-support formulation](cauchy_totient_support_switches_20261210/README.md). For odd totient part D and a minimum admissible odd support S, let u be the corresponding odd representative and R=u/rad(u). If S has at most four primes, there is a distinct admissible support of cost at most one more. The point is to allow a replacement, not just insertion. In particular any actual singleton totient preimage must have at least five odd prime factors. This is a support-count restriction, not an improvement to the established numerical lower bound for a possible preimage; compare [Ford's forced-factor approach](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf).

## Exact replacement test

Put d_p=oddpart(p−1) and c_p=v₂(p−1). For p∈S and q∉S, replacing p by q has the following exact test:

```
R′ = R d_p/d_q is integral and v_p(R′)=0.
```

In that event it changes cost by c_q−c_p. Indeed D=R∏_(s∈S)d_s. In general **also require that every prime factor of R′ lies in (S minus {p}) ∪ {q}**: d_p can include primes outside S even when the quotient is integral. For the moves below d_p∈{1,3}, so this last condition is automatic from v_p(R′)=0. Conversely a supported residual gives the new representative rad(u)/p · q · R′, proving the test. Insertion is the special case that d_q divides R.

## The two four-prime forks

Suppose S is a unique minimum and no distinct support has cost at most one more. The [previous insertion obstruction](carmichael_minimum_toggle_obstructions_cauchy_20261210.md) forces 3,7∈S and a=v₃(u), b=v₇(u) both at least two. (Otherwise insert 3 or 7, or delete the exponent-one prime to contradict minimality.) Separate two cases:

* **a=2:** Replacing 3 by 13 removes the sole residual factor 3 and costs one, so 13∈S. Replacing 3 by 43 uses 3·7, clears the 3 row, and preserves cost, so 43∈S. Therefore S contains {3,7,13,43}.
* **a≥3:** Both 19 and 127 are valid one-unit insertions when absent: their odd demands are 3² and 3²·7. Thus S contains {3,7,19,127}.

Each case now forces a fifth distinct prime. The following table lists a move valid whenever its entering prime q is absent. For a replacement of 7 use d₇=3, so the residual valuation v₇=b−1 is exactly consumed.

| Range | Move | q | d_q | Cost increase |
|---|---|---:|---:|---:|
| either a, b=2 | replace 7 | 29 | 7 | 1 |
| a=2, b=3 | replace 7 | 883 | 3²·7² | 0 |
| a=2, b=4 | replace 7 | 1373 | 7³ | 1 |
| a=2, b≥5 | insert | 14407 | 3·7⁴ | 1 |
| a≥3, b≥3 | insert | 883 | 3²·7² | 1 |

For the second row removing 7 frees one more factor 3, so the available 3-exponent is two despite a=2. All displayed entering primes, including the four-prime fork, are checked by trial division up to their square roots; the largest square root is below 121. None of the five table entries lies in its corresponding four-prime fork. This contradiction proves the claim. If the minimum is tied, the other minimum was already a zero-gap support.

By the [reduction](cauchy_totient_support_switches_20261210/README.md), given a unique totient preimage its odd support is the unique minimum: a tight support at the target two-adic cost contributes two preimages, while distinct lower-cost supports already contribute one each. The support-count consequence follows. The structural obstruction remains open for larger supports, and the local move criterion need not capture all valid two-prime changes.
