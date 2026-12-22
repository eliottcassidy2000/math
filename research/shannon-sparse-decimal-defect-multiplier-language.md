# Sparse decimal defects: exact multiplier language

This sharpens the [power-law bound](https://github.com/eliottcassidy2000/math/commit/31a9d5fad8bab5ee8847eb655a3ff5031cd8e499) and complements the [universal-tail rigidity](https://github.com/eliottcassidy2000/math/commit/db48ab047936f8dd8e8f8c90c30171b5381a9a25). It is an exact structural result for irrational test numbers, not a proof about π.

Let r be rational with a purely periodic decimal fractional part in {6,7}, of period h. Choose increasing positive positions n_j with n_(j+1)-n_j → ∞, and ε_j ∈ {−1,+1} such that changing the digit of r at n_j by ε_j stays in {6,7}. Put α=r+Σ ε_j 10^(−n_j). Assume infinitely many defects. Write S(α) for the positive integer m with eventually {6,7} decimal digits of mα.

**Exact test.** For m≥1, let β=mr. Then m∈S(α) iff:
1. The periodic decimal tail of β uses only 6 and 7.
2. For each signed phase (n_j mod h, ε_j) occurring infinitely often, m has a finite signed-digit representation m=Σ a_k 10^k, a_k∈{−1,0,1}, k≥0, satisfying: for each a_k≠0, the background digit of β at position n_j−k is 6 if ε_j a_k=+1 and 7 if ε_j a_k=−1.

Here h may be used for β's period too because the denominator of r divides 10^h−1. Finite signed-digit representations with these coefficients are unique: at the highest differing index the difference dominates the sum of all lower differences, since 2/9<1. Thus the phase restrictions combine by literal intersection, without a carry approximation.

**Proof.** In a window getting arbitrarily far from the defects, the contribution from all older defects in mα is an integer after shifting to the window's start (choose distance > number of digits of m); the newer defects alter the fractional part by a quantity tending to zero. If mr is integral, these empty windows tend to either zero or one, neither in the closed {6,7} Cantor set. Otherwise its shifted periodic rational tail is away from decimal boundaries; every phase occurs in arbitrarily long empty windows. This proves condition 1.

Now fix a recurrent signed phase. In coordinates shifted by n_j, strip the integer contribution of all preceding defects. The remaining number is β shifted by n_j, plus ε_j m, plus an error tending to zero from subsequent defects. Consequently the shifted digit strings in any fixed window around n_j eventually agree with the exact isolated-defect string. This stability holds because the fractional tail of the shifted β is periodic in 6/7 and stays strictly away from integer and decimal boundaries, even after addition of the integer ε_j m. All positions below n_j in the isolated defect are unchanged; all but finitely many positions above it are unchanged (the periodic background stays away from 0 and 9, so the carry or borrow from m has finite length). Subtracting background digits from the isolated {6,7} string therefore yields a finite signed representation of ε_j m, with precisely the stated compatibility. Conversely, given compatible digits, the shifted signed representations for all sufficiently late defects occupy disjoint finite blocks, because the gaps diverge. The modified periodic tape has only 6/7 digits, and it represents exactly β plus those late defects; the finitely many earlier terms have terminating decimal expansions and cannot change the sufficiently late tail. This proves sufficiency.

**Constant baseline corollary.** For r=2/3 and all ε=+1, the empty windows force m≡1 mod3. The background of mr is then all 6, and all a_k must be 0 or +1. Thus
    S(2/3+Σ 10^(−n_j)) = {m>0 : every decimal digit of m is 0 or 1, and its digit sum is 1 mod 3}.
No other integer multiplier exists. For M=10^d−1, the exact count is
    (2^d + 2 cos((d−2)π/3))/3.
This follows by the three-root filter on (1+z)^d. For r=7/9 and all negative defects the corresponding condition is m≡1 mod9 (baseline all 7) and digits 0/1. The all-6 alternative baseline is impossible because a positive m cannot have a signed expansion using only 0,−1. Similarly a constant all-6 reference with positive defects does not permit the all-7 output baseline. The distinction is a real inequality, not merely a congruence.

**General phase bank.** The allowed language is effectively regular in the signed digits: there are finitely many residue classes of m modulo the denominator of r; choose that class to fix the output background, then test each signed coefficient against finitely many recurrent signed phases. A finite automaton tracks the residue of Σ a_k10^k and k mod h. This provides exact digit-language counts by a transfer matrix, without searching long decimal tails. For general sparse perturbations the exact language hence replaces the earlier lower-bound construction.

Three cross-topic archive mechanisms:
- [Signed Boolean Smith presentations](https://github.com/eliottcassidy2000/math/commit/ffcbb080f39a7ede22c6c8c7abe33b6ba8175964): keep signed digits as actual algebraic receipts rather than rounded carry sums.
- [Three-slot Pollock angular banks](https://github.com/eliottcassidy2000/math/commit/db670ec467f075da8a13b49f937ac6124835b7de): separate disjoint local blocks across a growing radix, then count representations.
- [Collatz natural-boundary / Cobham lane](https://github.com/eliottcassidy2000/math/commit/9721b219f700b086673b3d4f0a489572b5608452): distinguish an exact automatic observer from analytic continuation or descent; here regularity belongs to the multiplier language, not to α or π.

The π problem would be resolved if one could show that the decimal orbit of π escapes C67, or establish any of the prior conditional witnesses. These sparse structural classifications cannot supply that transcendental input by themselves.
