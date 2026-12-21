# Weighted wheel tail lowers the three-short primorial bound to 32/25

In the [equal-run three-short admissibility model](https://github.com/eliottcassidy2000/math/blob/94ed5a68f8173a74a48573139f3e6618fa8eeb68/research/erdos-gilbreath-three-short-gaps-exact-wheel-and-primorial-bracket.md), let t=2^n with n odd and M=(t−2)/3. The earlier upper bound was 7M/5+o(M) on log B. One can take B=P(32M/25) for all sufficiently large such M, giving log B≤(32/25+o(1))M or coefficient 32/75 relative to depth. This is still a wheel-admissibility statement, not a consecutive-prime occurrence.

Keep the equal runs (A B^M)^3 and choose s=21/10, b=32/25. At every prime bM<p≤sM set A/B=−M mod p to align the three arc starts. Impose also A≡0 mod 6. The resulting progression has X=exp((2b−s+o(1))M)=exp((0.46+o(1))M) terms in 0<A<B by the prime number theorem. All those primes, and all primes dividing B, pass. For the remaining primes sM<p≤3M+4, the bad proportion q_p is given by the previous exact arc test. Uniformly on the tail it equals q(p/M)+O(1/M), with q(u)=3/u−1 on [s,3] and the O(1) extra endpoints harmless.

For an odd truncation k=(0.459+o(1))M/log M, Bonferroni gives a lower bound for the number of survivors. If the residue events were independent, the exact surviving proportion would be S=∏(1−q_p), and its difference from that odd truncation is at most e_(k+1)(q), the elementary symmetric sum. Instead of replacing every q_p by the worst tail proportion, choose z=37/5 and use the coefficient bound

    e_(k+1)(q) ≤ z^(−k−1)∏(1+zq_p).

By the prime number theorem in fixed fractional intervals (equivalently partial summation), 
    log S = (−C+o(1)) M/log M,   C=−∫_s^3 log(1−q(u)) du,
    log e_(k+1) ≤ (I−0.459 log z+o(1)) M/log M,
    I=∫_s^3 log(1+zq(u)) du.

Here C<0.199244, I<0.717714 and 0.459 log(37/5)>0.918678, so e_(k+1)=o(S). These strict decimal bounds follow from the elementary primitive
    G_z(u) = (v log v − v)/(1−z) − (u log u − u),   v=(1−z)u+3z,
using z=37/5 for I and z=−1 for −C. For example one can certify the logs by using the series 2∑j≥0 ((x−1)/(x+1))^(2j+1)/(2j+1) after reducing the arguments into [1,2] by powers of two.

To compare with the real progression, every intersection over J tail primes cuts it into ∏_(p∈J)(pq_p) bad classes; each class has rounding error at most one. Summing the errors through k costs at most 2^m(3M+4)^k=exp((0.459+o(1))M), where m is the tail prime count O(M/log M). The positive main term X S has rate 0.46 M, exceeding the rounding error. This proves the claimed wheel bound.

The visible gain comes from keeping the exact varying arc-loss profile in the same Bonferroni filter, rather than using another CRT alignment stage. It does not prove that the lower primorial P(M+1) is eventually attained.
