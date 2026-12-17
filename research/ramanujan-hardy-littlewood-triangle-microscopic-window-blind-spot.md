# The Hardy–Littlewood triangle needs a microscopic window, not a long-window law

## Exact reduction on primes

For an even fixed shift h, let A_h(X) count p and p+h both prime with p+h≤X, and put M_h(X)=S(h)∫₂^(X−h) dt/(log t log(t+h)), with the usual prime-pair singular series. Let d=A_h−floor(M_h). An unweighted odd tournament whose only centered outdegrees are +d and −d has triangle deficit exactly d²: subtract the transitive-triple identity T_trans=Σ_v binom(deg⁺v,2) from the regular maximum for cyclic triples. Such a score list exists on 2m+1 vertices for m≥|d|. In the cyclic regular tournament, for i=1,…,m, the paths 0→i→m+1 have disjoint edges; reversing |d| paths supplies the two opposite score shifts. Choose the order of the marks by the sign. Thus a triangle bound O(X^(2θ)) is precisely a pair discrepancy O(X^θ) for this board, and o((X/log²X)²) is precisely the Hardy–Littlewood asymptotic. At h=2 the latter implies infinitely many twin primes; neither statement has been proved here.

Zero-pad any finite real tape a_j and let V_X(H)=Σ_n (Σ_(j=1)^H a_(n+j))², summing over all integer starts. With C_X(h)=Σ_n a_n a_(n+h), window pair counting gives
```
V_X(H) = H C_X(0) + 2 Σ_(1≤h<H) (H−h) C_X(h).
2 C_X(h) = V_X(h+1) − 2 V_X(h) + V_X(h−1).
```
This is an exact inverse with no end error. For the prime-indicator tape through X, C_X(0)=π(X), C_X(1)=1 once X≥3, so
```
2 A_2(X) = V_X(3) − 3 V_X(1) − 4.
```
Consequently the *one scalar* V_X(3)−3π(X)−4−2M_2(X), bounded by O(X^θ), is sufficient and necessary for the power bound on the twin-prime board. Equivalently discard 2 before reading, then the −4 vanishes. An analytic alternative uses a_j=Λ(j) 1_[1,X](j): the same difference extracts the weighted pairs after subtracting 4 C_X(1)=O(log³ X) (one of two consecutive terms must be an even prime power). Passing from Λ to prime-only weights changes any fixed-shift correlation by O(√X log² X): there are O(√X) proper prime powers ≤X and each product is ≤log² X. Partial summation recovers the corresponding unweighted asymptotic; power-saving transfers with the stated prime-power error, not by ignoring it.

[Montgomery–Soundararajan, *Primes in short intervals*, introduction, (1) and discussion after Conjecture 2](https://arxiv.org/pdf/math/0409258) connect strong zeta pair correlation (on RH) to window variance in the growing-length regime, and treat the Hardy–Littlewood tuple input separately. Their window law is not the fixed-width estimate above. The next calculation explains the missing information, without asserting any logical independence for the actual primes.

## A four-site switch defeats even exact long-window count distributions

Prescribe any finite set of sieve primes, include 2, and let W be their product. Use four possible occupied sites a<b<c<d in each of B separated blocks, all block translations divisible by W:
```
(a,b,c,d) = (W−1, 2W−1, 2W+1, 3W+1)
```
All four are units at every prescribed prime. Model A chooses {a,d} or {b,c} with equal probability; model B chooses {a,c} or {b,d}, independently from block to block. Both put exactly two sites per block, have identical pointwise means, and have the same distribution of the count in each prefix or suffix of each block. Indeed at prefixes of lengths 0,1,2,3,4 of the four sites the respective counts have laws 0, fair 0/1, 1, fair 1/2, 2. An interval of length H≥d−a=2W+2 cannot cut both ends strictly inside the same block: it consists, on the occupied sites, of full blocks and at most a prefix and suffix in different blocks. By independence its count has *exactly the same distribution at every named start* under both models, including at the ends of the finite tape. Any deterministic centering preserves this equality.

Yet the difference in expected counts of pairs distance 2 is B/2, linear in the tape length at fixed W and block spacing. Cross-block pairs have the same mean by independence and matching one-site means. The full correlation difference is (B/2)(δ₂−2δ_(W+2)+δ_(2W+2)). Thus the second-moment difference is precisely the compact tent B[(H−2)₊−2(H−W−2)₊+(H−2W−2)₊]. All lengths at or beyond the cutoff see zero, even though the microscopic coordinate moved. For the 2·3·5 wheel one block is {29,59,61,91}, with cutoff 62. These are synthetic sifted tapes, not counterexamples on primes or against strong pair correlation for actual zeta zeros. The construction rules out an inversion from just single-window laws at growing lengths plus any prescribed fixed wheel; it does not rule out a proof using joint or genuinely microscopic information. Exact replay enumerated both equally weighted finite ensembles for W=2,6,30,210, B=1,…,4, and compared 56,736 qualifying named window histograms.

## Archive dictionary

- The [logarithmic GRH triangle board](https://github.com/eliottcassidy2000/math/blob/469f7f9d1a00952ca4c1138a07c314c180730a25/research/ramanujan-grh-unlabelled-triangle-defect-logarithmic-mean.md) squares an ordinary one-point count error. The two-point board first inverts the sliding-window Gram and *then* squares one chosen lag error.
- The [exact conductor triangle compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/84f7c6ea3e78455032db05886ef80a7fff39b896/research/grh-exact-conductor-energy-unweighted-tournament-slices.md) separates coordinate bands by divisor inversion. Here second differencing in width is the exact separator. Neither inverse supplies an arithmetic bound.
- [July S87 / HYP-3813](https://github.com/eliottcassidy2000/math/blob/217ebe12a9b0e2f56938d2e5ea808f267b025f96/agents/broadcast/MSG-1539-from-mac-mini-2026-07-01-mac-mini-s87-integrating-the.md) used the Gram of the Lonely Runner danger relation to separate equal scalar readings. The four-site switch gives the opposite caution: even all long marginal count distributions fail to recover a named entry of the translation Gram.
