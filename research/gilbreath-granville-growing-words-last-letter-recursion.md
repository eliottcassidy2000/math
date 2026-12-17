# Growing words in the backwards Granville antidiagonal

The [sieved random model](https://arxiv.org/abs/2612.17568) admits a word-frequency bound uniform even in the word length. The [fixed-word quantitative backwards argument](https://github.com/eliottcassidy2000/math/blob/2c1007f22c097436fa5e89a91618cf1efd75ad64/research/gilbreath-granville-antidiagonal-normality-quantitative-rate.md) pays separately for Walsh characters. Instead, conditioning on the last letter gives a recurrence with contraction 1/2. This removes any word-length factor from the discrepancy bound.

**Result.** Fix a constant C. Almost surely, eventually for every retained endpoint of rank n, for every word of length b≤C log n and every antidiagonal prefix with M complete starting windows, the word count has error
```
O_C(n · (log log n)^(7/2) / sqrt(log n))
```
from M·2^(−b), uniformly in the word. In particular for every fixed ε>0 and every b≤(1/2−ε)log₂ log n, the full-antidiagonal count is (1+o(1))n·2^(−b), uniformly over all words of such lengths. In that regime all such words actually occur eventually at every large endpoint. This is a model theorem, not a result about actual primes.

## Last-letter recurrence

Use the backward filtration from the linked proof. For an endpoint with parity signs Z_i, let I_w(i) be the indicator of a prescribed binary word w starting at backward index i. For b≥1 write w=va, where v has length b−1 and a has prescribed sign σ. Then on a full window
```
I_w(i) = (1/2) I_v(i) + (σ/2) I_v(i) Z_(i+b−1).
```
Here I_v(i) is predictable when the final sign is revealed. Set I_empty=1. For each fixed w, the centered last term, summed over i in order, is a bounded martingale-difference sum. Its drift in absolute value is at most one half of the sum of the deterministic drift bounds B(x) across all retained sites visited by the backwards clock. This bound has no factor depending on b. For a uniform maximal inequality, stop at exhaustion and set products containing a nonexistent last sign to zero. Then prove the estimate for complete windows only.

For a dyadic physical block k, allow all b≤C'k, with C' large enough that b≤C log n is included for large n. There are exp(O_C(k)) choices of w and at most 2^(k+1) physical endpoints. As in the fixed-word proof, for each deterministic physical endpoint condition only on its retention. Apply maximal Azuma at threshold 2^k/k² with at most 2^(k+1) reveals. The probability is exp(−Ω(2^k/k^4)), summable after this larger union bound. The linked quantitative drift estimate, also uniform over physical endpoints, is O((2^k/k)(log k)^(7/2)/sqrt(k)); thus every last-letter residual up to every number M of complete starts is bounded by the same error R_k on the eventual event.

Let D_w(M) be the discrepancy for the first M complete start positions. For the truncated word v use those **same** M positions, even though one more starting window might fit in the original physical prefix. Then |D_w(M)|≤|D_v(M)|/2+R_k, while D_empty=0. Summing the geometric series gives |D_w(M)|≤2R_k, not bR_k. Since n is comparable to 2^k/k this proves the parity bound. The same argument also bounds counts when one chooses any prefix of the antidiagonal, by taking its complete windows.

## Integer antidiagonals

The [existing uniform nonbinary-strip result](https://github.com/eliottcassidy2000/math/blob/f439533b43c32fca99d9baf30078bde896dc7d66/research/gilbreath-granville-antidiagonal-normality-and-sharp-ceiling.md#3-uniform-localization-removes-the-nonbinary-strip) gives O(2^(ηk)) exceptional cells for any fixed η in (0,1/4). At most b times that many windows can be affected. Since b=O_C(k), this error is still smaller than R_k. For the relative claim the expected full count is asymptotic to n·2^(−b), whose ratio to R_k tends to infinity uniformly in the stated b-range. No analogue of the backwards drift estimate for actual consecutive primes is used.
