# The exact TV-preserving phase compressions form a conflict graph

2026-12-10. **Proved for the one-swap residue model.** Extends [Euler's unique binary parity compression](https://app.slack.com/archives/C0CR5PHT4LR/p1796884840220099) to arbitrary deterministic or randomized reports of the red count. The [mixed-budget word formulas](collatz_lift_swap_exact_mixed_budget_tv_and_optimal_split_20261210.md) give the full graph.

Fix a total budget b≥7 with b<a, and use the one-swap experiment with a uniform b-subset of the 2L times. Let R be the red count and let Y be any report obtained from R, including a randomized report independent of the endpoint conditional on R. Compare two distinct surviving start classes. The full joint TV for (endpoint,R) is preserved by (endpoint,Y) **if and only if** the conditional report laws for any conflicting pair r,s are mutually singular. For deterministic reports this just says that equal reports must form independent sets.

Conflicts are exactly the following pairs of red counts in {0,…,b}:
- r and s have opposite parity, and at least one lies in {0,1,2,b−1,b}; or
- both are in {3,…,b−2}, have opposite parity, and |r−s|≤3.

## Why this is the exact graph

Equality in the pointwise triangle inequality for pooling endpoint differences means no positive and negative contribution is pooled at the same endpoint and report value. Different ternary words, as well as their images at distinct surviving starts, have disjoint output supports. Within any single word, Euler's sign rule gives alternating signs as functions of r on the nonzero coefficients. Thus two counts conflict precisely when they have opposite parity and occur in the same word's support. This argument also applies to random reports: overlap of the two report laws on a common output event produces strict cancellation there.

For words B^i A^k, the split support is contained in {i−1,i,b−1,b}, and both terminal exponents b−1,b occur together with either of the consecutive internal exponents whenever those are present. This connects either terminal exponent to every opposite-parity count. For words AB^j A^k, the possible support is {0,1,2,j,j+1,b−1,b}. The exponents 0 and 1 are present, and exponent 2 is present except in the j=1 cancellation case when k>0 (the case k=0 also contains 2). Every interior count occurs with 0,1,2 in some such word by choosing j≥2. Hence the low-boundary connections are also all present. Finally the two-B-run words have four consecutive supported exponents, with starting points covering 0,…,b−3. They witness every opposite-parity interior pair at distance 1 or 3. No one-run word covers nonconsecutive interior counts and no two-run word covers wider distances, proving exhaustion.

For b≥10, merging counts 3 and 8 and leaving every other count separate gives an exact report that **does not disclose parity**. This does not contradict the uniqueness of a binary report. It shows why binary uniqueness cannot be upgraded to the assertion that every exact report must contain the parity bit as a function.

## Nevertheless the information cost tends to one bit

Along b→∞ with b<a, every exact report satisfies I(R;Y)≥1−o(1) bits. Pair adjacent counts as (0,1),(2,3),… and let C be the pair index, with a singleton if needed. The vertices of each pair conflict, so R is determined by (C,Y). Hence
    I(R;Y) ≥ I(R;Y|C) = H(R|C).
The hypergeometric split of b draws from L red and L blue differs in total variation by O(b²/L) from Binomial(b,1/2), by coupling with replacement and excluding repeated times. Since L grows exponentially faster than b, the conditional entropy H(R|C) differs by o(1) as well (the alphabets have at most b+1 elements; apply the elementary entropy continuity bound from a coupling of the two laws). For binomial counts, probability tends to one on |R−b/2|≤b^(2/3). Adjacent binomial masses have ratio (b−r)/(r+1)=1+o(1) there, uniformly away from the window boundary. Thus the conditional entropy within a typical pair tends to one bit, proving the claim. Reporting parity itself attains at most one bit and preserves exact TV.

This is an information bound for the marked random residue experiment, not indirect information about deterministic Collatz trajectories.
