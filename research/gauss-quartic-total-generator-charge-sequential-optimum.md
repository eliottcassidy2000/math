# Feedback saves peak quartic generator cap, not total per-run charge

[Neményi's nonadaptive budget](https://github.com/eliottcassidy2000/math/blob/a5a0da815596de191b4db52387863377504e71cc/research/nemenyi-quartic-palette-nonadaptive-colored-partition-budget.md) and [Cauchy's adaptive budget](https://github.com/eliottcassidy2000/math/blob/cdf8632ec5bab81f2dd58969c369507b9bdc102c/research/cauchy-quartic-palette-full-probability-adaptive-budget.md) charge the peak number of named generators in a query with a fixed depth limit. Charge instead the **sum of generator counts along the realized branch**, with no bound on query depth. Let n=(p+1)/2 be the number of possible quartic types, or take any subset of n types. Then the sharp worst-case total is 8(n−1), even for randomized exact identification. Under the uniform prior the sharp mean total is
\[
8\left(\frac{n+1}{2}-\frac{1}{n}\right).
\]
More generally under ordered prior masses π_1≥⋯≥π_n it is exactly
\[
8\sum_{i=1}^n \pi_i\min(i,n-1).
\]
Allowing an exact probability rather than an excess bit does not improve these totals. If the query budget is spent per run, the cheap strategy is to test types one at a time, in order of prior mass.

**Proof.** For any two-relator query, each candidate with positive response needs its own irreducible quartic factor in a generic principal Pfaffian. Hence if k possible types have positive responses, the query uses at least 8k generators. This is true for the harmonic type as well: its doubling changes a nonzero response's numerical value but not the cost of getting off the baseline. Several positive candidates may produce the same response, which does not reduce this bound.

Replace that query by singleton membership tests for its k positive candidates in any order, each using one eight-generator companion. If any passes, the exact type is known, so the simulated algorithm may stop entirely. If none passes, the original query would have followed its baseline branch, and now follow that branch with no greater accumulated cost. The replacement never costs more on any input, and leaves an exact strategy. The argument applies to each internal node; conditioned on its random seed it applies to any zero-error randomized strategy as well, since the finite candidate set permits choosing a common full-measure set of exact seeds.

In a singleton decision tree, all yes branches already know the answer, so the nontrivial tree is a list of the n−1 tested types. The ith tested type costs 8i; the final untested type costs 8(n−1). Thus worst-case cost and the displayed expectations follow, and sorting the prior by decreasing mass is optimal by a pairwise exchange. Singleton companion pencils achieve those bounds for both ordinary and harmonic types and need only the excess bit.

This separates the [one-bit harmonic peak-cap recurrence](https://github.com/eliottcassidy2000/math/blob/b014f00032bcf6e06dd892a2d8b87ff522f40694/research/gauss-quartic-harmonic-capacity-one-bit-recurrence.md) from a different physical resource. The proof uses the [cross-ratio quartic classification](https://github.com/eliottcassidy2000/math/blob/b2e5a355158bce009f58a19036292bec0aa15bbd/research/gauss-palette-quartic-orbits-cross-ratio-census.md) and [the Pfaffian membership cost](https://github.com/eliottcassidy2000/math/blob/e50245b7acb6540f043e01680117af69919673ba/research/nemenyi-quartic-palette-group-testing-budget.md). The theorem does not charge distinct generator identities across queries (which might be reused), a prescribed number of rounds, or the sampling cost of an exact probability. It is a finite palette model, not a prime-adjacency result.
