# One strong probe with only two public vertices, eventually

[Hardy's one-probe CRT construction](https://github.com/eliottcassidy2000/math/blob/32c862403c9fa90df3ed6915a6600d9263d7eeba/research/hardy-chan-pak-one-strong-full-overlap-probe.md) uses a public block of size linear in the number of six-vertex gates. A different decoder uses **only a public source and sink with their edge reversed**. This gives 6m+2 vertices for all sufficiently large m, and in an exact test for 1≤m≤42. It recovers the entire histogram of the five numerical gate types, not merely the overlap.

Let h count full paths on the ordered core and f count ordered two-slot covers with empty slots allowed. The five pairs (h_i,f_i) at one gate are

    (37,376), (29,320), (17,224), (33,360), (23,272).

If the respective multiplicities are n_i summing to m, h=∏h_i^n_i and f=∏f_i^n_i. This follows by concatenating each path slot in block order. As in [Hadamard's modular collar](https://github.com/eliottcassidy2000/math/blob/4b8315bb7e39c9b2e6e26e5c5207fb22ae6d457c/research/hadamard-chan-pak-strong-tournament-modular-collar.md), paths in the strong host that avoid the reversed public edge give h, while those using it have one core path before and one after that edge. The exact observed count therefore is H=f+h.

## Why the two terms separate

The product f already determines the histogram: its valuations at 47, 7, 3, and 17 read n₁,n₃,2n₄,n₅, respectively, leaving n₂ by subtraction from m. For any two distinct possible f products, Λ=log(f/f') is a nonzero integer linear combination of the logs of 376,320,224,360,272 with coefficients at most m in absolute value. The fixed-number consequence of [Matveev's lower bound for linear forms in logarithms](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf) gives |Λ|≥c m^(−K), for effective constants c>0,K depending only on these five numbers. Apply it after dropping zero coefficients if needed. For f>f', e^Λ−1≥Λ, so

    f−f' ≥ f' c m^(−K) ≥ 224^m c m^(−K).

For all sufficiently large m this exceeds 37^m, the entire upper bound for h. Hence the candidate intervals [f+17^m,f+37^m] are disjoint. Given the exact H, enumerate the five-part histograms, find the sole containing interval, and recover f, h, and the overlap n₅. There are binom(m+4,4) candidates and their exact products have O(m) bits. This decoder does not require a practical numerical value of the logarithm-form cutoff. A uniform, less sharp vertex guarantee for *every* m follows by adding a fixed number of publicly specified (37,376) blocks to exceed the cutoff and subtracting their known histogram contribution.

Direct exact enumeration for each m=1,...,42 found all H values distinct, in 1,533,938 total cases. This checks H itself, not that the candidate intervals are disjoint at those small m. The large-m theorem and finite scan do not settle the intermediate range beyond 42. No asymptotic estimate of exact marginal collisions is required.

A scalar answer encoding just one of binom(m+4,4) histograms can therefore still be hard to compute between distributed players. This complements the [two-probe count extraction](https://github.com/eliottcassidy2000/math/commit/91898334af5d3aab63716f575f1b097afd8512f1), the [CRT public-register construction](https://github.com/eliottcassidy2000/math/commit/32c862403c9fa90df3ed6915a6600d9263d7eeba), and the [one-bit private-chain lower bound](https://github.com/eliottcassidy2000/math/commit/0ca01398bc252fe730176fdfd4fa7ff1d462a0c2): geometric wrapper size, numeric query count, and exchanged bits are separate resources. This decodes a prescribed overlap rather than realizing a prescribed Chan–Pak count.
