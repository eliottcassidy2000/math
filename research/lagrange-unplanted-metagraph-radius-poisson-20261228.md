# Poisson radius window for the unplanted tournament metagraph

Use a uniformly random labeled tournament T on n vertices. For its transposition (i j), let Q_ij count exterior sites at which the outgoing rows of i and j differ. Its total arc displacement is 1+2Q_ij. Put N=binom(n,2). For integer thresholds h_n with N Pr(Bin(n−2,1/2)≤h_n)→λ in (0,∞),

    number of {i,j} with Q_ij≤h_n  →  Poisson(λ) in distribution.

Here there is no anti-involution and no factor of two from conjugation. The [three-radius proof](https://github.com/eliottcassidy2000/each-problem/commit/38dc64b043f15bf907b9112045cd4fbdc21634a5) already excludes all other relabelings, including converse compositions, at displacement ≤n with probability 1−o(1). Thus this gives the window for the full minimum, not just a candidate subfamily.

## Overlapping candidate proof

Fix an ordered tuple of r distinct candidate edges in the graph of site pairs. Condition on all arcs among their at most 2r marked endpoints. At each exterior site the disagreements are the XORs on those r candidate edges of independent fair bits, one per marked endpoint. Distinct edge forms are pairwise independent, but cycles are genuinely dependent; for a candidate triangle, for instance, the three XORs sum to zero modulo two.

When all candidates are disjoint, the exterior tests are jointly independent binomial columns. Conditioning on the internal arcs shifts each count by O(r) and removes O(r) sites. In the moderate-deviation window the tails change by relative 1+o(1), uniformly, by binomial Stirling estimates or the adjacent mass ratios 1+O(sqrt(log n/n)) over a diverging terminal window. The (1+o(1))N^r disjoint tuples contribute λ^r.

For any overlapping tuple use the sum of its r exterior test counts. Its independent per-site blocks have mean r/2, variance r/4 (pairwise independence suffices), and bounded range at fixed r. If all r tests hit, the sum falls at least (1+o(1))r sqrt(n log n) below its mean. At a tilt O(sqrt(log n/n)), the third-order log-MGF error is O_r((log n)^(3/2)/sqrt n). The lower tail is therefore n^(−2r+o(1)), uniformly over overlap shapes and internal conditioning. There are only O_r(n^(2r−1)) such tuples, so their total contribution vanishes. All factorial moments converge to λ^r, proving the claim. Compare the [planted orbit proof](https://github.com/eliottcassidy2000/math/commit/c5507a6875df66c52ff22a9865f28b25c62ffed3), where the independent unit is an exterior anti-pair rather than one exterior site.

## Displacement and the chart

Let D be the least nonidentity displacement and b_N=sqrt(2 log N)−(log log N+log(4π))/(2sqrt(2 log N)). The displayed Poisson result and Stirling's relative normal tail approximation imply
    b_N[(n−1−D)/sqrt(n−2) − b_N] → standard Gumbel.
This also holds under uniform ordinary or converse-merged class sampling by the total-variation transfer in the three-radius proof. At the Gumbel scale sqrt(n)/b_N, the one-step gap between the injective and induced radii is negligible; both are (D/2)+O(1). The ambient-isometry radius is (D/4)+O(1). Their fluctuations are consequently the same reflected Gumbel after the respective factors 1/2 or 1/4. The exact deterministic distinctions between the three radii have not disappeared, only their difference at that scale.
