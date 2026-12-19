# The exact minimum conversion has probability exp(−k/2+o(k))

Consider the [exact minimum](https://github.com/eliottcassidy2000/math/blob/82c0f1b004f989edadc9e536564cc726f6b73640/research/riemann-erdos-growing-window-powerful-seam-exact-minimum.md) of the conversion between the two powerful-part statistics for a k-term block. For a uniform CRT phase its probability is
```
       P(R_k = min R_k) = exp(−k/2+o(k)).
```
In particular the well-separated exact minimum is much rarer than the [exact maximum](https://github.com/eliottcassidy2000/math/blob/c93563b2b5e064503b2d442899701609b2063c6c/research/erdos-growing-width-exact-maximizer-probability.md), whose log probability has order k/log k. This does not contradict the interior large-deviation law: the exact minimum asks for a square hit even at primes whose squares greatly exceed the window length.

## Exact local probabilities above sqrt k

Put c_p=floor(k/p) and f_p={k/p}. For sqrt k<p≤k/2, the minimum exponent is c_p−1. It occurs iff there are exactly c_p p-multiples and one of them is divisible by p². Increasing the count to c_p+1 cannot work because at most one square hit is possible. Given the low p-digit, the probability of that square hit is c_p/p. Hence the exact probability is (1−f_p)c_p/p. For k/2<p<k, the minimum is zero and occurs iff there is just one p-multiple (a second would leave at least one valuation-one hit even if one is a square hit). Its probability is 1−f_p and no p²-digit is needed.

For p≤sqrt k each minimum has nonempty support modulo p², so all these primes combined cost at most 2 theta(sqrt k)=o(k) in minus log probability. The explicit 1/p term above contributes theta(k/2)−theta(sqrt k)=k/2+o(k). The sum of log c_p is o(k): for p≥epsilon k each is bounded, and for p<epsilon k use c_p<p and sum log p, costing O(epsilon k).

It also costs o(k) to impose the factors 1−f_p. Each is at least 1/p. Exclude p<epsilon k and, among x=p/k≥epsilon, exclude the finitely many intervals where 1−{1/x}<eta. Those intervals have total length tending to zero as eta→0. By the prime number theorem, the sum of log p on them is at most k times that length plus o(k), and bounds the entire penalty there. Elsewhere the penalty is at most log(1/eta) per prime, which is o(k) with eta fixed. Send eta, then epsilon, to zero. This proves the exponent without any uniform estimate for fractional parts in shrinking intervals.

## Transfer to actual starts

The minimum event depends only on the period
```
   M = (product_(p≤k/2) p²)(product_(k/2<p<k) p),
   log M = (3/2)k + o(k).
```
If E residue classes in that period achieve the minimum, an interval of H starts has EH/M+O(E) such starts. Relative error is O(M/H), even though the event itself is exponentially rare: the rounding error is charged only to successful classes. Thus for k→infinity with k≤(2/3−delta)log H, the same asymptotic probability holds on every actual interval of H starts. No such claim is made for starts on shorter windows or at growing r.
