# Ordered prime-label guards: fixed, adaptive, and genuinely fresh

The [six-read 288-gap certificate](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md) permits reading the same physical label again. Strict freshness changes the answer: **no** one-lie adaptive test exists if every physical label may be read only once. More generally, with n alternating verdict bands and e fixed allowed lies, named reads have exact fixed cost (2e+1)(n−1) but adaptive cost log₂ n + e log₂ log₂ n + Oₑ(1). This is a finite information theorem for a single spare unit, not an arithmetic statement that a raw prime fixture realizes arbitrarily many bands.

## What is being queried

A unit is placed at one item of a finite ordered set, and each raw label gives a prefix cut on that ordered set after a known change of sign (depending on which side of the original donor the read lies). Interior cuts of a constant-verdict interval are unnecessary. For a lower bound choose one representative of each maximal constant-verdict interval; on representatives every physical cut is either constant or one of the n−1 band cuts. For an upper bound use the actual cuts between adjacent bands. This proves that with repeats the exact adaptive complexity depends only on the number n of nonempty alternating bands, not their lengths.

For a fixed scheme, opposite verdicts meet at each of n−1 boundaries. Test the two adjacent physical placements at that boundary. Only the single physical cut between them separates their true replies. It must occur at least 2e+1 times, and majority at each boundary attains that bound. With strict freshness even one lie makes the same adjacent pair undecidable: they give identical replies off that one label, and either answer there can be imitated by the other with at most one lie. This remains true for adaptive queries. In particular the actual mod-192 288-gap chart has **six adaptive reads allowing rereads, twelve fixed reads, and no strictly fresh named-label solution**.

## Counting transcripts without requiring full recovery

Fix a depth-q decision tree, padded to exact depth using arbitrary allowed cuts. For any reply transcript the numbers of mismatches from lower-bound and upper-bound cuts are, as functions of the chosen band, respectively nonincreasing and nondecreasing. The set consistent with at most e lies is therefore a union of at most e+1 intervals: intersect the rays where the first mismatch count is at most i and the second at most e−i, and take i=0,…,e. A labelled leaf can contain at most one candidate in each such interval by alternation. If the honest set is nonempty, the total feasible set is itself contiguous: to the left of an honest band the upper-bound mismatch count is zero, and to the right the lower-bound mismatch count is zero. Thus each honest leaf contains exactly one band and cannot be shared by any other band. There are n such leaves. Each band traces exactly Σ_{j=0}^e binom(q,j) distinct transcripts by fixing its lie positions. Consequently

    n · ( e + Σ_{j=0}^e binom(q,j) ) ≤ (e+1) 2^q.

This supplies the e log log n penalty even for deciding just a binary guard, not locating the band. In contrast the classical ordered search result of [Rivest, Meyer, Kleitman, Winklmann and Spencer](https://people.csail.mit.edu/rivest/pubs/RivestMeyerKleitmanWinklmannSpencer-1978-Coping-with-errors.pdf) assumes each distinct candidate must be identified. The interval count above is the extra argument for merged outputs.

## An implementable adaptive upper bound

For an exact-distance layer Aᵢ and r scheduled questions remaining, put Wᵣ=Σᵢ |Aᵢ| Σ_{j=0}^{e−i} binom(r,j). The two child weights add to Wᵣ. Slide the threshold from empty to full. If it passes one candidate in layer i, the first child weight changes by binom(r−1,e−i), by Pascal's identity. Hence a threshold balances to within a half-jump, so either child has weight at most (Wᵣ+Mᵣ)/2, where Mᵣ=max_{0≤j≤e} binom(r−1,j). Trivial endpoint cuts can be implemented as known constant reads or simply padded. Starting with n Σ binom(q,j)≤2^q, iteration gives W₀<e+2, since Σ_{r≥1} binom(r−1,j)/2^r=1 for each j. At most e+1 possible bands remain; identify them with a majority-protected binary search. This gives the claimed asymptotic without assuming an always-perfect split.

For one lie the constants improve. Let q be the least integer with n(q+1)≤2^q. After q−1 balanced steps,

    W₁ ≤ 2 + Σ_{r=2}^q (r−1)/2^{r−1} < 4.

Thus 2|A₀|+|A₁|≤3. If A₀ is empty use at most two honest cuts on up to three candidates. Otherwise there is a single zero-lie candidate and at most one exhausted candidate; two reads of a cut distinguishing them suffice. Therefore q+1 total reads work. For n=5 this is six, meeting the earlier exact lower bound for the particular alternating pattern.

Direct archive connections: [weighted interval fault frontier](https://github.com/eliottcassidy2000/abstract-structures/commit/7efb9cd1e7bd2fbdcb0767dc6df661697e1ea2a8) keeps the budget on the cut, [Vitali coprime widening](https://github.com/eliottcassidy2000/math/commit/ace98e7b51e88b21955b5448b9f43d41b008feaf) suggests following the surviving interval components, and [Ferrers covariance](https://github.com/eliottcassidy2000/math/commit/cd517e30633e0e320de6ee3e4d9cd637fe7516d7) suggests keeping the ordered prefix lift rather than a bag of placements.

## Any terminal guard transcript can be localized in at most e more cuts

This extends [Ramanujan's one-lie decision/localization result](https://github.com/eliottcassidy2000/math/blob/88f0b5e007089db30c4c57a4b6ef979393b4e7a1/research/ramanujan_gilbreath_alternating_guard_lie_localization.md). In a terminal transcript let the surviving bands be x₁<⋯<xₖ. Write L(x) and U(x) for violated lower and upper bounds, and rᵢ=e−L(xᵢ)−U(xᵢ) for the remaining lie budget at xᵢ. Every two consecutive survivors have an omitted opposite-verdict band y between them. Since L is nonincreasing and U nondecreasing, L(xᵢ)+U(xᵢ₊₁)≥L(y)+U(y)≥e+1. This gives U(xᵢ₊₁)−U(xᵢ)≥rᵢ+1. Summing and using U(xₖ)≤e−rₖ gives the stronger packing constraint

    Σᵢ (rᵢ+1) ≤ e+1.

Here the single survivor case is automatic. To identify the band, ask any threshold separating two survivors; for either answer at least one candidate loses one unit from this potential, and a negative residual budget deletes the candidate. In at most e more queries only one can survive. Thus the optimal localization and guard costs differ by at most e for every n and e, even without invoking an ordered-search theorem.

The bound is sharp as a **completion cost from a terminal transcript**. Take three pass/fail/pass bands; report the left-only cut leftward e times and the right-only cut rightward once. The two passing bands have residual budgets e−1 and zero; the middle already has e+1 mismatches. The two survivors need e more separating reads in the worst case, because their Hamming budgets overlap for any separating reply word of length e−1. This does not assert that the optimal unconditioned search and decision complexities always differ by e.
