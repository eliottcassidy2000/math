# The lower edge of the growing-window powerful conversion

Let R_k(n)=Q_2(∏_(i<k)(n+i))/∏_(i<k)Q_2(n+i). Complement the [maximum](https://github.com/eliottcassidy2000/math/blob/01d2d5c029eaa681cd0b5222fa24e77f3a47dde0/research/erdos-powerful-block-growing-width-sharp-conversion.md) and [Gaussian bulk](./riemann-erdos-growing-window-powerful-seam-typical-and-uniform.md). Put
```
  c = sum_p log(p) (1/p² + 1/[p(p−1)]).
```
Then
```
  min_n R_k(n) = product_(p≤k/2) p^[ floor(k/p) − ceil(floor(k/p)/p) ],
  log min_n R_k(n) = k log k − (c+2)k + o(k).
```
The maximum is exp(k log k−c k+o(k)), so the full width of the log distribution is 2k+o(k), whereas its standard deviation has order sqrt(k log k).

For each p, let C count the hits at p and B the hits at p². The local exponent is 0 for C≤1 and C−B otherwise. First vary n mod p to minimize C, giving C_0=floor(k/p). For any fixed first phase, varying n mod p² through it cycles the phase of the p-multiples modulo p². Among C consecutive multiples of p the maximum B is ceil(C/p), and it is attained. The function C↦C−ceil(C/p), with its value at C=0 and 1 equal to 0, is nondecreasing. Thus this yields the exact local minimum and all minima can be attained simultaneously by CRT. If the complete CRT modulus fits in an interval, its minimum there is the same.

For the asymptotic, sum log(p) floor(k/p) over p≤k/2. The factorial valuation formula and Stirling give the full p≤k sum as k log k−k−k∑ log(p)/[p(p−1)]+o(k). Dropping p>k/2 removes (1/2+o(1))k since floor(k/p)=1 there. In the other sum, p≤sqrt k contributes k∑ log(p)/p²+o(k), since rounding costs O(theta(sqrt k)) and the tail of this convergent prime sum vanishes. For sqrt k<p≤k/2 the ceiling is exactly one, costing another (1/2+o(1))k. Add the two half-k losses and the −k from Stirling. This gives the constant above. The deterministic leading term holds at every start even in intervals too short to realize the actual minimum or maximum.


## Both edges for every fixed higher-full threshold r

Let r≥2 be fixed, and now keep a prime power only if its valuation is ≥r. Put
```
  S_r = sum_p log(p) ((r−1)/p^r + 1/[p^(r−1)(p−1)]).
```
The log ratio has lower edge k log k−(S_r+H_r+1/r)k+o(k) and upper edge k log k+(r−2−S_r)k+o(k), where H_r is the rth harmonic number. Thus the full width is (r−2+H_r+1/r)k+o(k). This complements the [higher-full Gaussian bulk](https://github.com/eliottcassidy2000/math/blob/d65e83f8d22b4801a122bf0605cff9ae09b2a9f2/research/erdos-higher-full-growing-width-conversion-gaussian-short-windows.md).

To see this, use the full factorial valuation as baseline. At p≤sqrt k (k sufficiently large depending on r), the block always has at least r p-hits. The conversion exponent is just the sum of valuations 1,…,r−1 on individual sites. The count at valuation a is k(p^(−a)−p^(−a−1))+O(1), uniformly in the phase, so subtracting from the full factorial baseline produces k S_r+o(k) over these primes. Indeed, summing the omitted valuation ≥r average gives (r−1)/p^r+1/[p^(r−1)(p−1)], and summing all rounding errors costs O_r(theta(sqrt k)+log k) after including the finitely many high factorial levels (or use the bound O(log k/log p) per p in the baseline, with total O(sqrt k log k)). Prime sums defining S_r converge.

For sqrt k<p<k, at most one of the p-hits is divisible by p². Its existence and exact valuation can be chosen by lifting n to a higher power of p, without changing the first digit. With C=floor(k/p), the minimum is 0 if C<r (choose no p² hit), and C−1 if C≥r (promote a hit to valuation at least r, so that one hit supplies no conversion). In the latter case no other choice can lower the remaining C−1 valuation-one contributions. For the maximum, take C=ceil(k/p)≥2, and promote one hit to exact valuation r−1; this gives C+r−2, the largest possible local surplus. When r=2 it just means no promotion. All these choices are realizable since C<p, and CRT combines the phases with modulus dividing ∏_(p<k)p^r. Thus, relative to the factorial baseline, the lower extreme throws out floor(k/p) for p>k/r and one further hit per sqrt k<p≤k/r. The first cost is k∫_(1/r)^1 floor(1/x) dx+o(k)=(H_r−1)k+o(k), the second is k/r+o(k). At the upper edge each p>sqrt k gains r−1 hits against the baseline, except when p|k (all these exceptions cost O(log k)). Together with log(k!)=k log k−k+o(k) this gives the two constants.
