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
