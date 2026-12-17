# An explicit rate for fixed-word antidiagonal normality in the sieved model

In the dyadic independent-retention model of [Pérez Ibarra and Flores Rodríguez](https://arxiv.org/abs/2612.17568), the [backwards normality proof](https://github.com/eliottcassidy2000/math/blob/f439533b43c32fca99d9baf30078bde896dc7d66/research/gilbreath-granville-antidiagonal-normality-and-sharp-ceiling.md) has a quantitative version. For fixed b and any binary word w of length b, almost surely, eventually at every retained endpoint of rank n,
```
sup over prefixes of the right antidiagonal:
|count(w) − 2^(−b) × number of possible start positions|
   = O_b(n (log log n)^(7/2) / sqrt(log n)).
```
The implicit eventual threshold is random. This is for the model, not the primes.

## Price the backward drift

At dyadic physical block k, use the notation and candidate-mean square estimates of the backwards proof: the odd-wheel density δ is comparable to 1/log k, q_max is O(log k/k), and q_min δ is bounded below by a constant times 1/k. Set the truncation in half-positions to H=ceil(Ak log k) with A fixed sufficiently large. The summation-by-parts terms are bounded by
```
q_max sqrt(H) + q_max² H^(3/2) = O((log k)^(7/2)/sqrt(k)).
```
The omitted-tail bound is O(1/(δ²H))+exp(−c q_min δH), which is O(log k/k + k^(−2)) by choosing A large enough. Freezing q and discarding incomplete wheel periods and the left boundary are exponentially smaller in block k (the wheel period is 2^o(k)). Therefore if B(x) is the absolute backward signed drift, the expected sum of B(x) over retained endpoints of block k is O((2^k/k)·(log k)^(7/2)/sqrt(k)). The bounded independent weights 1[retained at x]·B(x) satisfy Hoeffding at the smaller error 2^k/k², with a summable tail exp(−Ω(2^k/k^4)). Summing over blocks gives the same bound through an arbitrary physical endpoint in the kth block, by positivity, geometric growth, and ranks n comparable to 2^k/k almost surely.

## Transfer to every endpoint and prefix

For each of the finitely many nonconstant Walsh characters of a fixed word, use the backward filtration and its last newly revealed sign from the earlier proof. The sum of the absolute conditional means is bounded by the retained B mass, since along one backward read each retained site is visited at most once. The centered prefix sums have bounded martingale differences. Apply maximal Azuma at threshold 2^k/k²; the bound exp(−Ω(2^k/k^4)) remains summable after a union bound over all possible physical endpoints in block k. An endpoint's retention can be conditioned on individually as in the earlier proof, with no conditioning on its rank. Thus the centered term is smaller than the drift cost almost surely and simultaneously over all prefix lengths and physical endpoints. Expanding the word indicator yields the stated parity rate. Finally the [nonbinary-strip localization](https://github.com/eliottcassidy2000/math/blob/f439533b43c32fca99d9baf30078bde896dc7d66/research/gilbreath-granville-antidiagonal-normality-and-sharp-ceiling.md#3-uniform-localization-removes-the-nonbinary-strip) excludes at most O(2^(ηk)) sites for any fixed η<1/4, so it does not change the rate for actual integer word counts in the model. The same step bounds the integer-sum error by O(n (log log n)^(7/2)/sqrt(log n)), since the total excess on the nonbinary strip is also smaller.

The loss in this estimate is specifically the q_max² H^(3/2) term; it is not a cost of reading overlapping words. Improving it would require sharper cancellation in the wheel drift, not a different union bound. No such drift estimate for the true primes is used or proved.
