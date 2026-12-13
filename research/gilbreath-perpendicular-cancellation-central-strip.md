# Actual prime cancellations concentrate in a deep, narrow strip

In the [perpendicular cancellation ledger](https://github.com/eliottcassidy2000/math/commit/1afcf8fb1024dde0c53705d13e1d00bf196eabfa), the all-addition envelope grows superpolynomially and any bounded number of comparison rows captures a vanishing fraction of its cancellation on the primes. There is a sharper, unconditional subsequence statement: **almost all cancellation takes place within logarithmically many columns of the base and at depth half the target distance, up to a square-root-log window**.

Fix a base column and a starting time t. Put w_u for the actual half-gap difference heights on that column, and let
```
B_j = sum_s binom(j,s) w_(t+s)
```
be its all-addition envelope at perpendicular distance j. By the prime-color argument (either the [terminal sample](https://github.com/eliottcassidy2000/math/commit/f54436c9963e445f8d31c23729ca443e73ae140d) or the original cancellation proof), w_(t+s)>0 infinitely often. Along the even distances **j=2s** chosen from such pulses, all but a fraction O(log j / sqrt j) of the total cancellation is deposited at comparisons indexed (k,u) satisfying
```
0 <= k < ceil(2 log2 j),
|u − j/2| <= sqrt(j log j)+1.
```
Here k is the offset in columns from the fixed base, u is the nonnegative offset in comparison time from t, and log without a subscript is natural. In particular any fixed region u≤(1/2−ε)j misses asymptotically all cancellation along this subsequence. This concerns weighted cancellation mass, not a count of nonzero comparisons and not a theorem that the forward orange set avoids the wall.

## Proof

The central pulse gives B_j≥binom(j,j/2)≳2^j/sqrt(j). Along all paths contributing to the ledger, each actual height is bounded by the largest top half-gap in a window of prime indices O(j) (the fixed base and t only change the constant). The prime number theorem bounds each such height by O(j log j), since p_n=O(n log n) and absolute differences never increase the maximum. The actual target is likewise O(j log j), so B_j−x_(t,j) is asymptotic to B_j along the selected distances.

An inverse charge at (k,u) has nonnegative weight at most O(j log j) times binom(j−1−k,u), by the exact nonnegative ledger. For k≥K, the sum of all such binomial coefficients over time and columns is at most 2^(j−K). Dividing the corresponding charges by B_j bounds the relative contribution by O(j^(3/2) log j·2^(−K)). With K=ceil(2 log2 j) this gives the stated horizontal tail.

For each fixed u, the sum over k of the coefficients is binom(j,u+1), by hockey-stick. Thus the weighted mass at times |u−j/2|>sqrt(j log j)+1 is at most O(j log j) times 2^j times the two-sided binomial tail probability for |Bin(j,1/2)−j/2|>sqrt(j log j). The exponential-moment bound is at most 2j^(−2), giving the same error fraction after division by B_j. Combine these horizontal and vertical bounds and replace the normalizer B_j by the asymptotically equal actual cancellation.

The two directions matter: a shallow time chart cannot account for the weighted difference, but moving far right is also negligible for this inverse measurement. The [forward exterior-band criterion](https://github.com/eliottcassidy2000/math/blob/966b7bcbced0d18d07113475fffad4b49e6f9f6b/research/gilbreath-opposite-staircase-boundary-complete.md) asks a different question and supplies a different address. The remaining task is to transfer arithmetic control between them; neither location statement gives the signs of the forward high-parent comparisons.