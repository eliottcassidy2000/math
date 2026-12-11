# Growing short-cycle sieve gives power decay of Hamilton-mate codegrees

2026-12-11. This strengthens [the conditional Poisson and codegree result](kaczynski_hajos_uniform_codegree_vanishing_poisson_20261211.md). For two perfect matchings, erase all common edges. With s residual edges per type, their normalized common Hamilton-mate count is uniformly

    O(s^(-1/6) (log s)^(1/3)).

More precisely, if Q is a uniform Hamilton mate of the first residual type and C_L counts cycles of its union with the second of half-length at most L, then throughout the range

    L^3 (log(L+1))² = o(s),

one has Pr(C_L=0) asymptotic to exp[-H_L/2], where H_L is the harmonic number. The asymptotic is uniform in the alternating partition of the two residual types. This is not an assertion that the bound on common mates is sharp.

## Ordered counts feed a cutoff sieve

Write A=H_L/2. For t distinct cycles with lengths j_1,...,j_t≤L and total k≤tL, the earlier counting formula bounds the expected ordered count between

    [1−k(k−1)/(s−1)] · s/(s−k) · product(1/(2j_i))
    and s/(s−k) · product(1/(2j_i)).

The loss accounts for encountering an edge of the first type entirely inside the selected port sets. For tL≤s/2 this gives uniformly

    E binom(C_L,t) = (A^t/t!)·[1+O(t² L²/s)].

Choose consecutive odd and even Bonferroni cutoffs with size at least 10A and at most 10A+3. For bounded L one may either use the fixed-dimensional Poisson limit or take the cutoff slowly to infinity. For L→∞ in the specified range the condition tL≤s/2 is automatic. The truncated exponential sums differ from e^(−A) by at most the first omitted term, which is O(e^(−2A)) by t!≥(t/e)^t. The sum of the moment errors is bounded by

    O((L²/s) sum_(t≥0) t² A^t/t!)
      = O((L²/s)(A²+A)e^A).

Thus the absolute error is O(e^(−2A)+L²(A²+A)e^A/s). Since A=(log L+O(1))/2, its ratio to the main term tends to zero under L³(log(L+1))²=o(s).

For the power bound, take L to be the integer part of (s/(log s)²)^(1/3). At this boundary scale the error and the main term are both O(L^(−1/2)), so the even cutoff gives the stated uniform bound. A Hamilton mate of the second type has no such short cycles, finishing the proof. No independence approximation at a growing cutoff or exchange of limiting probabilities is used: the two-sided estimate comes from explicit factorial-moment errors.
