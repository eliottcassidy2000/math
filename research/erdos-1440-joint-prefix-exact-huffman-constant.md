# The exact Huffman rounding constant in the joint erasure checksum

**Proved.** For the [majorizing joint mass law](https://github.com/eliottcassidy2000/math/blob/0dd5955c2445c0332d26acba0cb0bc6af271bb68/research/erdos-1440-joint-erasure-optimal-checksum-prefix-law.md), fill the missing binary rounding term in [the framing entropy constant](https://github.com/eliottcassidy2000/math/blob/1fdf39d9a2fc46da97e25ae7898c46cda60b7c74/research/shannon-gilbreath-1440-framing-entropy-constant.md). The optimal expected binary prefix length L_m satisfies
```
L_m = m(1/4+3/4 log₂3) + (1/2)log₂ m + C + o(1),
C = (1/2)log₂(2πe·3/16) − log₂3 − 2log₂(3/2)
    + log₂(1/ln 2) − 1/2
  = −1.886544293677… .
```
This concerns the finite independent-uniform-window source and one announced erasure in each. No actual-prime assumption is used.

## Information phases become uniform

Let b_j=P(J=j) for J~Bin(m,3/4), q_j=2^m(3/2)^j, and p_i=Σ_{j:q_j≥i} b_j/q_j. On the band q_(j−1)<i≤q_j the mass per symbol is p^(j)=Σ_{k≥j}b_k/q_k, and the probability of the entire band is w_j=(q_j−q_(j−1))p^(j). The initial band has q_0 symbols. As in the posterior carry calculation, uniformly in |j−3m/4|≤m^(2/3),
```
p^(j)=(3+o(1)) b_j/q_j,
w_j=(1+o(1))b_j.
```
Indeed consecutive binomial ratios are 1+o(1) in the central band and decrease as j grows; the normalized summands are bounded by a geometric sequence and tend to (2/3)^r. The omitted tails of b_j vanish by concentration. The tails of w_j vanish too because w is a probability law and its central mass tends to one. The two laws are therefore o(1) apart in total variation.

Define the information phase s_j=−log₂ p^(j). On the same central band away from its last index,
```
s_(j+1)−s_j=log₂(3/2)+o(1)
```
uniformly. For any nonzero integer k, let Z_m=Σ b_j exp(2π i k s_j). Shift the j-index by one: the b_j change by o(1) in total variation, because the binomial is unimodal with maximum O(m^(−1/2)); the vanished boundary tails contribute o(1). The phase ratio is uniformly exp(2π i k log₂(3/2))+o(1). Thus Z_m equals that fixed multiplier times Z_m plus o(1). Irrationality of log₂(3/2) follows from unique prime factorization, so the multiplier is never one and Z_m→0. Since w and b differ by o(1), the same holds under w. By the Fourier criterion for equidistribution, the fractional part of −log₂ p_I, for I sampled according to p, converges in distribution to uniform on [0,1). This also gives convergence of expectations of bounded functions continuous except at finitely many points (uniform limit measure has no atoms there).

## Optimal integer lengths

For any λ>0 consider minimizing p_i l+λ2^(−l) for integer lengths l≥0. For all positive masses with p_i sufficiently small the minimizer is
```
l_i = floor(log₂(λ/p_i)).
```
This follows by comparing successive values, whose difference at l→l+1 is p_i−λ2^(−l−1). At integer ties either adjacent minimizing length works. Here max p_i=(3/8)^m tends to zero, so l_i≥0 for large m.

Write U_i for the fractional part of log₂(λ/p_i). The Kraft sum K and excess expected length over entropy are
```
K = λ^(−1) E 2^U,
R = log₂ λ − E U.
```
Uniform information phases imply K→1/(λ ln2) and R→log₂ λ−1/2. Let λ_0=1/ln2. For any λ>λ_0 the proposed lengths eventually have K<1 and hence admit a prefix code by Kraft's theorem. Taking λ down to λ_0 proves a limsup for the optimal redundancy of log₂ λ_0−1/2.

For the matching lower bound, the minimizing lengths at λ=λ_0 need not satisfy Kraft. But for any feasible prefix lengths L_i,
```
Σp_i L_i + λ_0 Σ2^(−L_i)
  ≥ Σp_i l_i + λ_0 K.
```
Since the feasible Kraft sum is at most one, its expected length is at least the unconstrained minimizer's expected length plus λ_0(K−1). At λ_0 this correction tends to zero. Therefore the optimal redundancy converges to
```
log₂(1/ln2)−1/2 = 0.0287663729449… bits.
```
Finally add Shannon's entropy expansion; the displayed constant −1.886544… follows. The irrational multiplicative ratio 3/2, not a fit to small Huffman trees, removes any possible persistent rounding phase.
