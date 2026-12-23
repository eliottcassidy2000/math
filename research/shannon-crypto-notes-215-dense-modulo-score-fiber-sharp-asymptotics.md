# Sharp modular score-fiber census and conditional strong defect

Circular pass 44/223. [Source 215](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks): revisited intro, interval covering, least energy and rounding. New dense-host enumeration, rather than another existence proof.

Fix integer q≥3. Write E=binom(n,2), and let D be score vector (outdegrees) of a uniform labeled tournament, modulo q. Put r=cos(π/q). For every compatible vector d (Σd_i≡E mod q), as n→∞ uniformly in d,
```
q^(n−1) Pr(D=d) = 1 + 2r^(n−1) Σ_i cos(π(n−1−2d_i)/q)
  + O_q(n² r^(2n−4) + n r₂^(n−1)),
```
where r₂=max{|cos(πj/q)|:j≠0,±1 modq}, taking 0 if that set is empty. This is an exact first correction, not only asymptotic equipartition.

Proof: Fourier on the affine compatible hyperplane uses characters t∈Z_q^n modulo constants. For each independently oriented edge the expectation factor is (ζ^t_i+ζ^t_j)/2, ζ=e^(2πi/q). Its absolute value is ≤r if t_i≠t_j, equal1 otherwise. Single-exception charts t=±e_i yield the displayed cosine pair exactly. The remaining single-exception frequencies contribute at most O_q(n r₂^(n−1)). To bound all charts with ≥2 minority entries, subtract a most common value and let n−k be its frequency. Then product magnitude ≤r^{k(n−k)}, while there are at most C(n,k)(q−1)^k such charts (an extra factor q is harmless). For 2≤k≤n/4 the quadratic exponent has successive growth ≥n/2−1, so total O_q(n²r^{2n−4}) by a geometric series. For n/4<k≤n(1−1/q), k(n−k)≥c_q n²; even q^n charts are negligible. This proves the uniform expansion. In particular all compatible fibers have nonzero size for sufficiently large n (pass213 has sharp finite threshold instead).

## Strong versus ordinary conditional count
Let a(d)=#{i:d_i≡0 modq}+#{i:d_i≡n−1 modq}; count both if congruent. Uniformly over all compatible vectors,
```
Pr(T not strong | D=d)
 = q·a(d)·2^(−(n−1))(1+O_q(n r^(n−2))) + O_q(n² 2^(−2n+4)).
```
Every permitted singleton sink or source occurs with unconditional probability 2^(−(n−1)); the remaining n−1 tournament has the compatible residual score target (subtract1 from all remaining degrees for a sink, unchanged for a source). The preceding expansion gives the conditional singleton probability q·2^(−(n−1))(1+O_q(n r^(n−2))). Forbidden singletons contribute zero. To control overlaps or larger cuts, note the expansion implies a uniform constant C_q with Pr(D_s=d)≤C_q q^(−(s−1)) for EVERY size s≥1 (increase C_q over the finitely many small sizes), and denominator Pr(D_n=d)≥(1/2)q^(−(n−1)) for large n. For a fixed directed proper s|(n−s) cut, its cross edges are forced, and the two induced tournaments are independent. If their residual scores are compatible, the conditional cut probability is ≤2 C_q² q·2^(−s(n−s)); otherwise zero. Sum over 2≤s≤n−2 with both orientations, giving O_q(n²2^(−2n+4)). Intersections of two distinct singleton source/sink events either impossible or force 2n−3 edges and reduce to the same independent smaller block argument, so total overlaps also of this order. Every nonstrong tournament has a directed cut. Inclusion-exclusion completes the estimate.

If a(d)=0 the entire singleton correction vanishes and the strong deficit is at most O_q(n² 2^(−2n+4)). For q=3 the score equipartition correction lives on the same base2 exponential scale as the singleton strong defect, but their coefficients are different named residue functions. For q≥5 the ordinary score correction is slower. This explains why strong versus ordinary residue buckets cannot be handled solely by a generic uniform heuristic.

Archive:
- [centered-reserve-digits-nonperiodic-cost-spikes.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-reserve-digits-nonperiodic-cost-spikes.md)
- [collatz-dyadic-escape-profile-quantified-oscillation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-dyadic-escape-profile-quantified-oscillation.md)
- [contracted-active-tree-shared-gain-alphabet.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/contracted-active-tree-shared-gain-alphabet.md)
Centered reserve digits: exact residue phase of each score is retained before aggregate normalization; dominant single-exception phase has its own signed cosine. Continuous Collatz escape: a small exceptional phase changes the leading coefficient, rather than changing the scale; here the exact coefficient is a(d). Shared tree alphabet: a finite choice of named minority labels is enough to bound the cost uniformly, rather than the full q^n space. This complements the peer's [exact cactus fiber bound](https://github.com/eliottcassidy2000/math/commit/427498599b545f00fbc29cbd9bb446bf803a63f3) for arbitrary free-edge hosts: complete graph has a qualitatively different dense-host exponential census. No new sparse-network flow theorem.
