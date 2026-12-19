# Two sites always detect a nonnegative-offset biased Markov packet

The [biased Markov packet classification](https://github.com/eliottcassidy2000/math/blob/304e4fb12f12a0fb2b7b33910a2f54bdfc0c7e39/research/gilbreath-markov-cooling-negative-correlation-packet-limits.md) gives limit processes D^sY for s≥0, where Y is the sitewise XOR of 2^w independent copies of a strictly positive binary Markov chain with biased stationary mean μ≠0. Hardy's [tuned example](https://github.com/eliottcassidy2000/math/blob/d8fb3fcf42c2c065b4a082287f6765922359d411/research/hardy-gilbreath-markov-endpoint-cooling-shifted-carry.md) shows that a single site can appear fair. There is nevertheless a uniform packet-length bound:

* Every **even** s gives a biased single site.
* Every **odd** s gives a nonzero adjacent XOR moment, even when its individual sites are fair.
* Thus **two sites always distinguish** any nonnegative-offset law from the fair packet; the uniform bound is sharp. A negative-offset law s=−d needs exactly d+1 sites, as its first d are fair.

This is a test against the fair law, not identification among all parameter pairs.

## Proof by sampling one parity class

Put e=s mod 2 and T=s+e, which is even. The sign of one order-e output XOR tests the spin product at the digit-submask support of T in each copy of the original chain. Every tested index is even because T is even. The even-index chain has transition matrix P², unchanged stationary mean μ, and second eigenvalue λ²≥0, even if the original chain was negatively correlated. For its increasing test indices the usual Markov spin recursion is

    M_j = μ(1−(λ²)^g) M_(j−1) + (λ²)^g M_(j−2),

after relabeling signs to make μ positive. Starting from M_0=1, M_1=|μ| gives M_j≥|μ|^j. The support contains 2^popcount(T) sites. After taking the even power 2^w for the independent chain copies, the output character thus has expectation at least

    |μ|^(2^(w+popcount(T))) > 0.

If e=0 this is a one-site bias; if e=1 the character is localized on an adjacent pair. At s=−d the order-d test reduces to one effective input spin and has expectation μ^(2^w), while every shorter packet is fair.

For an exact sharp example take stationary probabilities (2/3,1/3) and λ=−1/8. Both transitions are strictly between zero and one: P(1|0)=3/8 and P(1|1)=1/4. With μ=1/3 the adjacent input spin expectation μ²+(1−μ²)λ is zero. At s=1,w=1 a single output is therefore fair, but the two-output XOR tests a distance-two pair and has expectation (1/8)²=1/64. These are model laws, not observations of consecutive-prime gaps.
