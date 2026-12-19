# A product formula for the biased hot-cluster mean

Use [the biased entrance cluster law](https://github.com/eliottcassidy2000/math/blob/5815427bd82965446bc3b798658ea68c6ec7bb4d/research/gilbreath-cap-two-biased-hot-clusters-2adic-window.md): p is the probability of height 1, b the probability of height 2 conditional on an even height, and n2^(−t) tends to s. Choose a subsequence with 2-adic time phase tau. Put z=1−p, r=1−2b and let k_0<k_1<... be the positions of the zero binary digits of tau−1, indexed from bit zero. Then the mean of the limiting total number of 2s is exactly
```
M(tau) = s z b ∏_{l≥0} (1 + r^(2^l) z^(2^k_l)).
```
Use a finite product or the empty product if the list terminates. This prices mean heat, not the probability of any heat, which is phase independent by invertibility of each cluster map.

## From the Pascal row to a product

For a cluster of random eligible length K, the hot map is the tau-th power of prefix XOR. At output index i its coefficient at lag a is binom(t+a−1,a) mod 2 for integer time t, and hence survives iff a AND (t−1)=0. Passing to the 2-adic phase is valid for each fixed lag. Let a_0=0<a_1<... be all allowed lags; the integer a_j is the binary expansion of j deposited into the digit positions k_l in order. The row weight w_i is the number of a_j≤i, and the output bit's mean is (1−r^w_i)/2 by independence of the old hot bits.

Using the potential-launch rate sp and Pr(K>i)=z^(i+1), the limiting mean is sp Σ_{i≥0} z^(i+1)(1−r^w_i)/2. Expand 1−r^w_i=(1−r)Σ_{j<w_i}r^j and sum first over i≥a_j. Since p=1−z and 1−r=2b, this becomes s z b Σ_j r^j z^a_j. Depositing the digits of j factorizes that sum, proving the formula. The interchange is absolutely convergent for 0<b<1.

## Exact choices of extremal phases

If 0<b<1/2, all row means increase with row weight; identity (tau=0, only lag 0) minimizes mean heat, and one prefix sweep (tau=1, all lags allowed) maximizes it. Divide the mean by s z b: the extreme values are 1 and 1/(1−r z).

If 1/2<b<1, among all positive integer row weights the largest bit mean occurs at 1, and the smallest at 2. Thus identity maximizes, and tau=−1 (only lags 0 and 1) minimizes: the zeroth row has weight 1 in all phases, and tau=−1 gives weight 2 at every later row. The extreme factors are 1 and 1+r z. At b=1/2 the product is identically one.

## Phase precision is doubly exponential in the number of bits read

If two phases agree mod 2^k, the row weights agree for i<2^k, so their limiting means differ by at most s z^(2^k+1). This scale is sharp for each fixed p and b≠1/2: compare tau=0 with the phase having only lags 0 and 2^k, namely tau=−2^k. These phases agree mod 2^k, and their means differ by exactly s z b |r| z^(2^k). Thus the precision estimate is not merely a bound produced by truncating a large matrix.

[Exact versus partial readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes the zero event from the count. [Shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) keeps the whole cluster's phase fixed. [Local/global update](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) turns the sparse Pascal rule into a product over the missing phase bits. This is a synthetic biased-entrance law, not a prime-gap estimate.
