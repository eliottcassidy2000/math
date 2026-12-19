# Growing windows: the powerful-part conversion costs k log k at every start

Let R_k(n)=Q_2(∏_(i=0)^(k−1)(n+i))/∏_(i=0)^(k−1)Q_2(n+i). The [sharp maximum](https://github.com/eliottcassidy2000/math/blob/01d2d5c029eaa681cd0b5222fa24e77f3a47dde0/research/erdos-powerful-block-growing-width-sharp-conversion.md) has logarithm k log k+O(k). In fact
```
       log R_k(n) = k log k + O(k)          uniformly in every n≥1.
```
Consequently at k∼alpha log N/log log N, the reported conversion cost N^(alpha+o(1)) is present at **every** start, including all those near N; only the lower-order correction requires knowing the phase.

For a fully random phase modulo M_k=∏_(p<k) p², the mean is
```
   E log R_k = k log k − (gamma + c + 1−log 2) k + o(k),
   c = sum_p log(p) (1/[p(p−1)] + 1/p²).
```
Thus the mean is below the sharp maximum by (gamma+1−log 2)k+o(k). Concentration about this mean has fluctuations at most the sqrt(k log k) scale in probability (subgaussian bound below). This description also holds empirically on [N,2N] whenever M_k=o(N), in particular at the above transition scale.

## Deterministic count

For p<k let C count the multiples of p and B count the multiples of p² in the block. The exact exponent in R_k is E_p=(C−B)1_(C≥2), since a single p-hit makes no conversion difference. C and B are each within one of k/p and k/p² respectively. The indicator can discard at most one. Hence E_p=k/p−k/p²+O(1) pointwise, with an absolute implied constant. Sum with weights log p, using theta(k)=O(k), the prime Mertens sum ∑_(p<k) log p/p=log k+O(1), and convergence of ∑ log p/p². This proves the uniform estimate; it does not need a random starting phase.

## Mean and concentration

For a random phase E[C−B]=k/p−k/p² exactly. At p≤k/2 we always have C≥2. At p>k/2, P(C=1)=2−k/p and the change from B on that event has total weighted contribution at most ∑_(p>k/2) k log(p)/p²=O(1). Thus the truncation reduces the mean by
```
   sum_(k/2<p<k) log(p)(2−k/p) + O(1)
       = k integral_(1/2)^1 (2−1/t)dt + o(k)
       = (1−log 2)k+o(k).
```
For the untruncated mean use the prime-number-theorem form ∑_(n≤k) Λ(n)/n=log k−gamma+o(1) and subtract the higher prime powers, then subtract ∑_(p<k) log(p)/p². This gives the displayed constant. Boundary primes change it by only O(log k). The local variables E_p log p are independent by CRT, each supported on an interval of length at most 3 log p from the floor/ceiling formula. Hoeffding accordingly gives
```
   P(|log R_k−E log R_k|≥t) ≤ 2 exp(−c' t²/(k log(2k))).
```
For an actual interval [N,2N], its residue law differs from uniform modulo M_k by O(M_k/N) in total variation. Since log M_k=2k+o(k), this tends to zero at the transition width and indeed throughout k≤(1/2−epsilon)log N. The exact high cost at every start is independent of this comparison.

The result extends [the exact ratio distribution](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md). It is about the conversion, not the unknown size of the individual powerful parts or a pointwise solution for either original fixed-window problem.
