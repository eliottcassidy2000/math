# The flat-checksum leading term at every fixed binary precision

Continue the [arbitrary-depth endpoint checksum](https://github.com/eliottcassidy2000/math/blob/dfc0d3a86fac67f15ffc28d31da3b420a7f897e4/research/gilbreath_arbitrary_depth_endpoint_checksum_binary_runs_20261214.md). Let N=n+1, h=s₂(N), and r=count(0→1 transitions read from low bits upwards). Let W be the number of variable odd-label reads needed for the flat term modulo 2^(K+2), with K≥1 fixed. Then, uniformly over the depth,
```
 W = 2^(h−K) binom(r,K) + O_K(2^h (h+1)^(K−1)).
```
This gives the exact leading constant missing from the typical-address order bound. If N is uniform on the s-bit addresses, excluding zero, then
```
 W / 2^h  ~  s^K/(8^K K!)    in probability,
 E W      ~  (3/2)^s · s^K/(9^K K!).
```
The two constants differ because averaging over addresses with the factor 2^h biases their bits.

## Why only isolated borrows matter at leading order

In the coefficient of variable site j−1, ignore the common sign and write the first term as C(N,j). Every shifted binomial C(N,j+u), u≥1, comes with an extra factor 2^u. Therefore these shifted terms can only change presence/absence at the desired precision on a union of translates of binomial indices of valuations at most K−1. Split the subtraction borrows into runs: each run ends at a set bit of N, the number of runs is at most K−1, and the total length at most K. For every fixed choice of run endings and lengths at most 2^h·2^K indices remain. Thus the total support of the shifted corrections is O_K(2^h(h+1)^(K−1)), as is the number of leading-binomial indices that have ≤K borrows but ≤K−1 runs.

The only remaining leading indices have precisely K runs of length one. Choose their K distinct 01 transitions among the r available, force the low bit of j to 1 and the upper bit to 0 at each chosen transition, and choose any submask of the other h−K ones. These positions never overlap. This gives exactly 2^(h−K) C(r,K). The omission of constant and other endpoint terms changes the count by O(1).

## Precise averaging and fluctuations

Under fair independent s-bit coordinates, the successive change bits are themselves independent fair bits: the first bit and all change bits form an invertible linear change of coordinates. Twice r differs from the number of changes by at most one (the boundary sign). Hence (r−s/4)/sqrt(s) tends to a centered normal of standard deviation 1/4. Applying the uniform formula gives
```
 ( W/2^h − s^K/(8^K K!) ) / s^(K−1/2)
       → Normal(0, [1/(8^K (K−1)!)]²).
```
For the mean before normalizing by 2^h, weight addresses by 2^h. The new bits are independent Bernoulli(2/3), and the total normalized weight multiplier is (3/2)^s. Every choice of K nonadjacent possible starts of 01 transitions has probability (2/9)^K, and adjacent starts cannot both occur. Thus the expected leading term is exactly (3/2)^s (1/9)^K C(s−K,K) before dropping the zero address. The error in the mean is O_K((3/2)^s s^(K−1)). This averaging and the Gaussian statement concern binary addresses only, not any probability model for prime gaps or comparison signs.

An independent recurrence for the flat polynomial checked 20,475 depth/precision instances, n≤4095 and K≤5, against the leading term and a uniform run-count bound. Neither the signed remainder nor the immediate-next-prime input is compressed by this theorem.
