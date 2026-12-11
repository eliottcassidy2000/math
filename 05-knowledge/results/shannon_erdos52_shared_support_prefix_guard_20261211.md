# Erdős #52: pay the prefix budget only on shared prime support

December 11, 2026. This refines [Euler's popular-prime prefix guard](https://app.slack.com/archives/C0CR5PHT4LR/p1797006386867339). We retain good **pairs**, not a common coordinate box of vertices. In the product readout, only primes shared by the two factors can cost a split budget. In particular a bank of size O(r²) pays at most r depth factors, even if the ambient prime support is unbounded. This is a conditional sector of [Erdős #52](https://www.erdosproblems.com/52), not the unrestricted conjecture. The coprime tail factor count also occurs in Lemma 1.3 of the [few-prime-factors paper](https://www.cambridge.org/core/journals/compositio-mathematica/article/sumproduct-problem-for-integers-with-few-prime-factors/75023652422D7AC31898E30E3825F437).

Let A ⊂ ℕ be a finite set of n positive integers with ω(a)≤r. Let P contain every prime dividing more than n/(2r) members. The incidence count gives |P|≤2r² if we take exactly that set. For p∈P and v≥1 choose a read length L_{p,v}≥1. Write M_p for the largest occupancy of an active bucket
    (v_p(a), (a/p^v_p(a)) mod p^L_{p,v_p(a)}),
among positive valuations v for which some b∈A has v_p(b)≥v+L_{p,v}. Use M_p=0 when there is no active bucket. Zero-valuation buckets are never read. Define
    c_p(k) = #{e: 1 ≤ e < k, |2e−k| < L_{p,min(e,k−e)}}       (p∈P);
    c_p(k) = 0                                               (p∉P).
Put D_p=max(1, max c_p(k)), with the maximum over k drawn from pairwise valuation sums in A, and let D_r be the product of the r largest D_p, padding with 1. Then
    max(|A+A|,|AA|) ≥ n² / max(8∑_{p∈P} M_p, 4·9^r·D_r).
For fixed depths L_p, one has D_p≤L_p, so the product uses at most r factors L_p, not |P| factors 2L_p−1. More finely, for a specific product K the exact support-based upper bound on the number of good ordered representations is the sum of coefficients with both degrees at most r in
    ∏_{p|K} (X+Y+c_p(v_p(K))XY).
One can replace 9^r D_r by the largest such sum over actual product supports, if that information is available. In particular if a product has s distinct primes, its number of shared primes is at most min(s,2r−s), not just r.

## Proof

For a fixed p∈P, call a pair bad at p only when *both* endpoints are divisible by p, and the gap between valuations is at least the read length attached to its lower positive valuation. Orient each such pair from lower to higher valuation. The sum recovers the lower valuation v and the lower endpoint's unit prefix modulo p^L_{p,v}: the higher summand vanishes at precisely the required prefix resolution (possibly past it). There are at most M_p choices for that lower endpoint, and then the sum fixes the higher endpoint. In the original ordered-pair ledger there are therefore at most 2M_p |A+A| bad pairs at p. Only one bucket per sum is charged, even though the depth can differ between valuation slices.

The fraction of ordered pairs sharing any prime outside P is at most
    ∑_{p∉P} (|{a:p|a}|/n)^2 ≤ (1/(2r)) ∑_p |{a:p|a}|/n ≤ 1/2.
If |A+A|≥n²/(8∑ M_p) we are finished. Otherwise at least n²/4 good ordered pairs remain, and this conclusion is immediate when ∑ M_p=0. There is no need to retain a rectangular family of good pairs.

Fix their product K. Each prime power lies all in the left factor, all in the right factor, or is shared. The first two cases have one exponent assignment each; the third is forbidden outside P, and within P has c_p(v_p(K)) choices. This proves the polynomial bound. At most 2r primes occur, so there are at most 3^(2r) status words, and at most r shared statuses, contributing at most D_r assignments per word. Unique factorization and the number of good pairs now give the product bound.

For example, with uniform read length L and subpolynomial ∑M_p, near-quadratic expansion follows whenever r(1+log L)=o(log n); the depth budget no longer requires r² log L=o(log n). This theorem does not show those occupancies are small without an extra hypothesis.
