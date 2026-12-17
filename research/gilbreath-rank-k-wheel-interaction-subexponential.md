# The synchronized rank-k wheel loses subexponentially, not exponentially

In the [arbitrary-rank synchronized bridge construction](https://github.com/eliottcassidy2000/math/blob/5668eb1a7cec64df0c63803c05d250fb659d4be1/research/gilbreath-arbitrary-rank-synchronized-bridge-singular-series.md), let J be the joint singular-series boost divided by the product of the k marginal boosts. Its lower bound k!/k^k is exponential in k. A sharper bound for the same family, uniform over the exponent, is
```
exp(−O(k log log(k+3)/log(k+3))) ≤ J ≤ 1.
```
In particular J^(1/k) tends to 1 as k grows, uniformly over all its synchronized prime packets. This bounds an interaction ratio only, not actual prime probabilities.

## Keep the prime positions in the product

The mandatory bank has m=k+12 sites. Primes at most m+k are inactive, and at larger primes the k ports have distinct veto residues. The local factors from the linked proof imply
```
0 ≤ −log J ≤ ∑_(p>m+k) f_k(p−m),
f_k(n) = −log(1−k/n)+k log(1−1/n).
```
The summands are nonnegative. For the short range m+k<p≤m+2k, write u=p−m−k. They are at most log(2k/u). By the classical Chebyshev prime-counting upper bound, there are at most T=O(k/log k) primes in this range. Their distinct positive u values, in increasing order, obey u_i≥i. Hence this part costs at most T log(2k)−log(T!) ≤ T log(2ek/T). This is O(k log log k/log k), using monotonicity of t log(2ek/t) for 0<t≤k. This step needs no short-interval prime counting estimate.

For p>m+2k, expanding the logarithms cancels the linear term:
```
f_k(n)=∑_(j≥2) (k^j−k)/(j n^j) ≤ k²/n²   (n>2k).
```
Split these primes into dyadic bands in n=p−m. Each band 2^j k<n≤2^(j+1)k, j≥1, contains O(2^j k/log(2^j k)) primes, again by Chebyshev for k large. Its cost is O(k/(2^j log(2^j k))), summing to O(k/log k). Finitely many small k are absorbed into the constants. The near-threshold factors can be individually much weaker than their tails, which is why the proof sorts their distinct distances before summing.

The distinction is that the previous telescoping product fills every integer position with a veto prime as a worst case. The true prime positions are sparse, and the logarithm of their interaction has a first-order cancellation. This sharpens the scale of the loss without asserting an asymptotically sharp constant or any prime-occurrence theorem.
