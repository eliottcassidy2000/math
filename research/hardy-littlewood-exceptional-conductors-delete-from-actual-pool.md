# Delete all bad small Fourier conductors from the actual twin pool

The [averaged histogram CRT estimate](https://github.com/eliottcassidy2000/math/blob/a7bbf47742296f2d4b162e3df19dc5c9159fc578/research/hardy-littlewood-fixed-digit-histogram-near-linear-log-crt-range.md) estimates the integer carrier on almost every power-sized modulus. A further unconditional transfer is possible: its bad *reduced conductors* can be deleted from the actual-prime pool, even when the modulus of the report is much larger than the conductor cutoff. This is distinct from [deleting short-order prime factors](https://github.com/eliottcassidy2000/math/blob/84a61e7675ade89b1befbe8a19ffae57e8790010/research/hardy-littlewood-delete-short-order-mersenne-radices.md).

Fix b, a positive lower density for 0 and 1, and k comparable to log X. Use the established active-pair contraction with B=b². Put

    E_k(d) = sum_(1≤h<d, gcd(h,d)=1) exp(−c T_k(h/d)),

where T_k counts active iterates in the floor(k/2) predetermined disjoint pairs, c is the contraction constant, and (d,b)=1. For some constants α,η>0 the Farey-shell argument gives

    sum_(2≤d≤exp(αk), (d,b)=1) E_k(d)/d  ≪ exp(−2η√k).

This is the weighted bound in the proof, *before* Markov on complete moduli. It follows using base-B words long enough to separate reduced fractions across an entire dyadic shell. On d≤exp(√k) the number of blocks gives exponential-in-√k decay after polynomial factors. On larger shells the unweighted majorant is O(√R) in a shell of scale R, so the 1/d weight makes the tail exponentially small in √k.

Call d bad if d≤exp(αk) and E_k(d)>exp(−η√k). Then the sum of 1/d over these bad d is O(exp(−η√k)). Shrink α if needed to ensure exp(αk)≤X.

## Actual-prime deletion

In the [one-start two-mark pool](https://github.com/eliottcassidy2000/math/blob/9815c96a91daa71ac4554855c4a6ea7b62739114/research/hardy-littlewood-two-mark-off-diagonal-carry-test.md) use p^a|n+1, q^j|n+3, p≠q and p,q≥5. Remove a report if any bad d divides p^a q^j. After dividing by (log X)^2, the entire deletion costs O(X exp(−η√k)). This also allows power-sized and oversized report moduli p^a q^j, any band of radices, and a fixed extra coprime wheel W (delete for d|W p^a q^j, with a constant depending on W).

For each d there are at most two prime factors available from the report. Every prime power dividing d has to divide one of the two marks, so there are at most four assignments, even across all reports. For each assignment there is just one CRT class modulo d. With a fixed W replace d by d/gcd(d,W); bounding by at most W times the original interval count suffices, including when the quotient is 1. As d≤X, at most O(X/d) starts are hit in total per bad d, regardless of primality or size of report moduli. At any one start the *entire* normalized valuation pool is O(1), by the log divisor identity. Union-bound over d. This proves a deletion in the actual prime-weighted sum, not merely a deletion of a small number of nominal moduli.

## What Fourier modes survive on each retained report?

For a retained report, group all of its nonzero reduced frequencies by their exact reduced denominators, as in the original averaged proof. The sum of majorants of those with 2≤d≤exp(αk) is at most the divisor count of W p^a q^j times exp(−η√k). The divisor count is O_W((log X)^2) because a,j=O(log X). This tends to zero stretched-exponentially. In particular if the full modulus is below the cutoff, all its nontrivial reduced frequencies are controlled pointwise on every retained report. When it is larger, the only integer-histogram errors left can come from intrinsically large reduced denominators, not from an embedded small resonance.

This does not estimate the prime indicators even at good CRT residues. The new conclusion is that no concentration on bad small conductors has to be paid for in the original actual-prime main term. Structural analogy: the [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes a failing hidden address from all larger reads that contain it; here the exact reduced denominator serves as the address.
