# A disjoint low-weight band in the rational word-value transition

This strengthens the central-bank lower bound in [Heraclitus's rational order-clock note](https://github.com/eliottcassidy2000/each-problem/commit/d546c94e06216fa07dff756f5a5b3811dc3be5df). The source is [Plasma's word-values proof, lines 205–400](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L205-L400).

Let b=A/B≠0 be reduced with (3,B)=1, L=ord_B(3) with L=1 at B=1, W~Bin(n,1/2), and G(j)=|b|3^j/2^n. For D≥2, let H={j:G(j)>D} and J={0,…,n} minus H. Then

    ρ_n(b) ≥ P(W∈H) + max_{I⊂J, I consecutive, |I|≤L} P(W∈I) − C D^(-1/2).

This is additive, not a maximum of the separate high-weight and central-bank bounds. One can use all high lanes plus the best clipped low strip.

## Proof

Write a word value as its signed homogeneous part plus its nonnegative offset U, as in Plasma. Exclude words with U>D/4; their total mass is O(D^(-1/2)) by the source's absolute tail bound. At different weights, if at least one lies in H, the two homogeneous parts have the same sign and differ in absolute value by at least 2D/3. The retained offsets therefore cannot bridge the gap. At the same weight injectivity is Plasma's numerator lemma. Among the other selected words, collisions force their weights congruent mod L by reduction after clearing denominators. A consecutive strip of length ≤L has no such collision between distinct weights. The selected bank is injective after discarding the exceptional offsets, which proves the inequality. Binomial unimodality shows that maximizing over one member per low residue class gives the same mass: a closest-to-center strip of length L clipped at the high cutoff picks each class's largest low atom (ties arbitrary).

## Macroscopic transition

Put z_n=2(log_3(2^n/|b|)−n/2)/√n. If z_n→z finite and L/√n→λ>0, take D=n²; the shift in the standardized cutoff is O(log n/√n). With u=min(z,λ),

    liminf ρ_n(b) ≥ 1 − Φ(z) + Φ(u) − Φ(u−2λ).

Berry–Esseen makes the same formula a finite lower bound with absolute O(log(2n)/√n) error in terms of z_n and λ_n, when the Gaussian cutoffs stay in compact sets. In particular at z=0, the lower bound is Φ(2λ), not max(1/2,2Φ(λ)−1). For n=4^k, denominator B=2^(k+2), take an odd numerator closest to B·(2/√3)^n. Then L/√n=1 and z_n→0, so liminf ρ_n(b)≥Φ(2)≈0.97725, whereas the integer-profile prediction is 1/2. This proves an intrinsic macroscopic failure for growing order, including at the transition height rather than just near-zero starts. It gives no matching upper bound and does not settle the L=o(√n) gap.

## Archive interpretations

* [Balanced binary defect words](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_binary_balanced_word_exact_defect_optimizer_20261210.md) optimize over a rotation orbit, not over all words. Here the order clock partitions weight lanes, and the one-member-per-class optimum is an actual interval.
* [Aliquot 20r and twelve-step filter](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/aliquot_220_820_log_zeta_twelve_clock_20261209.md) separates periodic selection from an observable that lives on another scale. Here count residue constrains collisions while homogeneous height decides which register can be kept in full.
* [Budget-bank clocks on an order plateau](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_budget_clock_exact_plateau_periods_and_leading_word_memory_20261210.md) exhibits a finite readout changing at exact multiplicative-order breakpoints. It is a different state machine; only the principle of preserving the order mark before merging reads transfers.

No inference about actual integer descent follows from the free-word value count.
