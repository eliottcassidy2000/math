# One binary tail certifies a block of bounded future gaps

The [one-gap suffix certificate](https://github.com/eliottcassidy2000/math/blob/a4908fdaa3a70ea905474865d663562e81a4ce16/research/gilbreath_exact_suffix_budget_full_height_one_basin_20261214.md) uses a tail of even drivers valued 0 or 2 to cool one launch. The new point is that the same initial edge can certify many future gaps simultaneously, instead of spending a factor 2 in the budget on every new diagonal.

Let the current exact wall height be 1. Divide the even drivers before it by 2. Assume all these half-drivers are at most H, and that a terminal binary suffix contains M ones. If K future full gaps are each even and at most 2H, then **all K new wall heights are 1** provided
```
M ≥ (H−1) Σ_(0≤k<K) 2^popcount(k) + K(K−1)/2.
```
When H≤1 the binary conclusion holds for arbitrarily many appends without this budget. For K=2^b the sum is exactly 3^b. The term K(K−1)/2 is an explicit conservative charge for the left margins when cutting the binary tails, not an optimality claim.

## Why the Pascal cone appears

Align the k-th future right edge by subtracting k from its depth coordinate. Write b_k(t) for its even value divided by two in this coordinate; all even ends now have the same coordinate T. Then
```
b_(k+1)(t) = | b_(k+1)(t−1) − b_k(t) |,
b_0(t) mod 2 = Δ^k (b_k mod 2)(t)
```
using the backward XOR difference Δ. The latter identity is valid even *before* cooling. Its support has 2^popcount(k) positions, at lags i that are submasks of k, and uses nothing earlier than t−k. All half-values are at most H because each new value is an absolute difference of two values in [0,H], starting with the new half-gap.

Suppose b_k is binary from a coordinate A onward. Look on the original binary suffix for the first (H−1)·2^popcount(k) occupied sites at or beyond A+k. If they end at t, the inverse Pascal identity forces at least H−1 odd sites of b_k on [A,t], since any one site contributes to at most 2^popcount(k) output positions and no read exits [A,t]. These odd sites are ones because b_k is already binary there. Passing through H−1 ones cools b_(k+1) from any value ≤H: while larger than 1 it drops once per one, and once binary it stays binary through that suffix. Thus b_(k+1) is binary from t onward. This step uses at most k preceding original occupied sites for the margin, plus the stated Pascal budget. Allocate these disjoint portions of the original suffix successively to obtain the formula.

For each append the final even value is now 0 or 2. Its last fold uses the previous odd wall height 1 and therefore returns 1. No sign randomness, future congruence labels, or primality of the trial endpoints is assumed. For actual consecutive primes, the remaining requirement is a bound on the upcoming true gaps, plus enough such tails to bridge successive blocks.

## Prime-derived starting certificates

The prefix ending at depth 4095 (prime 38,873) has M=2046, max old half-driver 3 and wall 1. It certifies thirteen successive even gaps up to 72, or nine up to 128, regardless of their pattern. At depth 8192 (prime 84,047, immediately before the next prime in the 8192-update stream), the previous edge has M=4179 and max half-driver 15. It certifies 22 gaps up to 72, or 14 up to 128. Here depth labels count the number of gaps in the fixed prefix, not the number of formal differences applied to the gap row. These are block certificates from a genuine prefix, not unconditional upper bounds on those future prime gaps.

A seeded exact replay from arbitrary bounded edges plus binary tails checked 9,226 updates of blocks (up to 25 appends), independent of the proof. Useful comparison: the naive per-column estimate that at least half the surviving occupied sites remain loses exponentially in K; the aligned parity identity charges H per Lucas stencil rather than the product of all earlier per-column losses. Neither this bound nor the one-gap criterion proves Gilbreath.

For these two starting prefixes the next actual blocks were also checked by sieve. The 13 gaps from 38,873 to 39,023 have maximum 26; the 22 from 84,047 to 84,263 have maximum 32. Thus the respective block certificates apply to those entire actual continuations, without measuring their new wall heights individually.

## Binary blocks recover a wrong wall; an eventual binary feed is enough

The block proof cools the even pre-wall feeds independently of the old odd wall height. Let u_n=2a_n be the pre-wall arrival for update n (there were n gaps before appending), and W_n the previous odd height. Then W_(n+1)=|W_n-2a_n|. In a binary block each zero feed leaves the wall unchanged and each unit half-feed reduces an odd height by two until it reaches 1. Therefore after C unit half-feeds the wall is exactly max(1,W_start-2C), and the largest starting odd height that recovers is exactly 2C+1. The half-feed parity needs no magnitude read: it is the Newton coefficient Δ^n b(0), where b is the true mod-4 binary label sequence starting at prime 3. This is the parity of the order-(n−1) difference of the interior half-gaps.

The 13-block from 38,873 has feed bits 0001100110100, with five unit half-feeds, so it recovers any starting odd height through 11. The 22-block from 84,047 has feed bits 1001100110110111101110, with fourteen, so it recovers any starting odd height through 29. Within the certified binary block these bits are exact feed values, not guesses about comparisons.

There are infinitely many indices with Δ^n b(0)=1 for the actual primes. Otherwise binomial inversion would make b a finite-degree binary Newton word and hence periodic with a power-of-two period. By Shiu's congruent-prime strings theorem there are arbitrarily long strings from each residue class mod 4, impossible for such a periodic word. Consequently **eventual binary pre-wall feeds alone imply eventual height 1**: even finitely many earlier wall failures are automatically drained. This is a conditional reduction, not a proof of eventual binary feeds or of the finitely many earlier heights. Compare the [reverse-edge driver mass divergence](https://github.com/eliottcassidy2000/math/blob/346632633e1545853ef0d8e2ba933662ceab3b5d/research/gilbreath_reverse_pascal_prime_driver_binary_mass_diverges_20261214.md), which concerns many drivers at one fixed prefix, rather than these successive last arrivals.

More generally set x_n=(W_n−1)/2. A unit half-feed spends one unit whenever x_n>0; the upward increment on a larger half-feed is at most (a_n−1). Hence the total number of unit half-feeds that encounter x_n>0 up to any horizon is at most the starting x plus Σ_n(a_n−1)_+. Thus if this weighted exceptional mass is little-o of the number of unit half-feeds, height 1 holds at density one **within the unit-feed sample**. It makes no claim about density among all indices, since long strings of zero feed could preserve an anomalous height.
