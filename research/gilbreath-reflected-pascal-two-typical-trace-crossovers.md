# Two typical crossovers for reflected Pascal reports

[Parmenides's mean theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/1b10485114f1ec94ab3747dfbd59cabc0cfacfc9/concepts/exact-vs-noisy-traces/reflected-pascal-mean-transition-and-prime-squarefree-gate-density.md) finds the cancellation crossover at log₂ k≈m/3. An individual random tape has an **earlier sampling crossover** that the mean does not record. Together they locate when a typical tape achieves the linear incidence scale.

On a strip of width 2^m, sample k distinct eligible reflected defect pairs uniformly, excluding the endpoint pair. Let W be the number of nonzero XOR reports and I the number of incidences before XOR cancellation, with multiplicity. Write N=2^(m−1)−1 and L=E I=k(3^m−2^(m+1)+1)/N. Put
```
a_* = 1−H₂(2/3) = 2/3−log₂(3/2).
```
If log₂ k = a_* m + u√m + o(√m), then
```
W/L → Φ(3u/√2) in probability.
```
If log₂ k = m/3 + u√m + o(√m), then
```
W/L → Φ(−3u/√2) in probability.
```
In particular, on any fixed intervening exponential scale a_*<log₂(k)/m<1/3, bounded away from the endpoints, W/L tends to one in probability. Below a_* by a fixed exponential margin, W/L tends to zero in probability **even though E W/L tends to one**. Above 1/3 by such a margin it tends to zero by the mean theorem and Markov. These are synthetic uniform-defect statements, not claims for actual prime tails.

## The early transition is a sampling effect

For a reflected pair let R be the larger Hamming weight of its two complementary addresses. Its degree is d=2^R+2^(m−R)−2. An eligible pair is uniform when an address is uniform excluding the two endpoints and then identified with its complement. Therefore under the d-weighted law, (R−2m/3)/√m tends to a centered normal with variance 2/9: use the sum of the Bin(m,2/3) tilt and its mirrored Bin(m,1/3) tilt. The subtracted constant and omitted endpoint pair are negligible at that scale. Without the tilt, the ordinary binomial tail estimates and the entropy derivative D'(2/3||1/2)=1 give, for fixed v,
```
Pr(R ≥ 2m/3+v√m) = 2^(−a_*m−v√m + O(log m)).
```
For ε>0, at the early window a union bound excludes any sampled pair above 2m/3+(u+ε)√m with probability tending to one. Below 2m/3+(u−ε)√m take the truncated incidence sum. We may use independent draws first and condition on distinctness: k²/N tends to zero at these scales. The truncated one-draw variable has maximum O(2^(2m/3+(u−ε)√m)), so the variance of its sum divided by L² is at most this maximum divided by k E d, which tends to zero. Its normalized mean tends to Φ(3(u−ε)/√2). The middle strip's normalized expected incidence is at most Φ(3(u+ε)/√2)−Φ(3(u−ε)/√2)+o(1), by the weighted CLT. Markov and ε→0 give the early limit for I. Meanwhile (I−W)≥0 and E(I−W)/L→0 below the cancellation exponent 1/3, by the mean theorem. This transfers the limit to W. The same argument with thresholds a fixed fraction of m from 2m/3 proves the exponential-scale statements around a_*.

## The late transition is cancellation on a well-sampled bank

At the m/3 window, independent draws can again be conditioned on distinctness since k²/N→0. Think of W for the independent model as the weight of an XOR sum (repeated draws allowed). Resampling one pair changes W by at most the sum of the degrees of the outgoing and incoming pair. The Efron–Stein inequality gives Var(W)≤2k E d². From the binomial distribution,
```
E d² = O((5/2)^m),   (E d)² ~ 4(9/4)^m.
```
Conditioning on distinctness preserves the variance upper bound up to dividing by its probability: use the independent-model mean as a comparison center. Thus Var(W)/L² = O((10/9)^m/k)=o(1) at this window, since log₂(10/9)<1/3. The mean theorem now gives the second probability limit. This separates concentration of the observed trace from already knowing its expectation.
