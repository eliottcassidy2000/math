# Exact histogram resonance separates almost all the mass

The [slow-mode orbit](https://github.com/eliottcassidy2000/math/blob/13f619c772f75e22d21c4127271648546246b512/research/hardy-littlewood-histogram-crt-nearly-exponential-range-sharp.md) showed that the chi-square distance diverges at the first bad scale. That does not imply even a positive lower bound in total variation. In the same family the **total variation tends to one**. One averaged test, using that orbit and no new modes, distinguishes with both errors tending to zero.

## Exact histogram and modulus

Fix the base b≥2. Let L→∞, m=b^L−1, g=b−1 and M=m/g. Take J=floor(c log L), k=JL, for fixed sufficiently small c>0 (depending at most on b). Use exactly floor(k/4) ones and k−floor(k/4) zeros, uniformly permuted. Let μ be the residue law of N mod m and U uniform on its one permitted coset mod g. Then
```
TV(μ,U) = 1 − O_b(L^(−1/2) (log L)^3)
```
in the sense that the right-hand side gives a lower bound; the upper bound is 1. An arbitrary fixed suffix or prefix acts by an affine bijection of the corresponding coset and leaves this distance unchanged.

## Why the slow modes agree as a test, not just a norm

Write e(x)=exp(2πix). Set Z_j=e(b^j N/m) for 0≤j<L and let A=(1/L)Σ_j Z_j. Rotation of the L phase positions within each of the J blocks proves all the Z_j have the same complex expectation φ under μ, not merely the same absolute value. The effective frequencies are distinct and nontrivial: b^L=1 mod M and M>b^(L−1), so b has order L modulo M. Under U, E A=0 and E|A|²=1/L by orthogonality on the coset.

Put W=ceil(4 log_b L). Keep, for each j, only the W largest phase positions per period in Z_j. Dropping the others changes Z_j by O_b(J b^(−W)) everywhere, using the sum of the omitted geometric tail. The retained positions are J copies of a cyclic interval of W positions in the period L. For a pair of frequencies whose cyclic intervals are disjoint, the two retained functions read disjoint sets of digit positions.

For any s distinct positions sampled from the exact histogram, the labels can be coupled to s independent Bernoulli digits of mean ρ=floor(k/4)/k, with error at most s(s−1)/(2k): sample indices in the fixed multiset with replacement and condition on their being distinct. For one or two truncated characters, s≤2JW. Therefore at cyclic separation at least W in both directions, the covariance E[(Z_i−φ) conjugate(Z_j−φ)] has absolute value O_b((JW)^2/k+J b^(−W)), since it vanishes for the two independent, disjoint truncations. For the O(LW) other ordered pairs use a constant bound. Summing first, then dividing by L², gives
```
E_μ |A−φ|² ≪_b W/L + (JW)^2/k + J b^(−W) ≪_b (log L)^3/L.
```

For the mean, the retained independent product has modulus ≥ exp(−C_b J). Indeed −log|1−ρ+ρe(x)|≤C||x||² for ρ≤1/4, and the squared arguments sum to a constant per period. The same two approximation errors are O_b((log L)^3/L). Choose c with C_b c≤1/4; then |φ|≳_b L^(−1/4). The test |A|>|φ|/2 misses μ with probability O_b((log L)^3/√L) and accepts U with probability O_b(1/√L), by the two second-moment bounds. This proves the claim. A fixed suffix only translates and multiplies the variable integer by a unit modulo m, so one transports the test through that affine map.

## Adding an ordinary fixed wheel

For any fixed coprime-to-b wheel Q, choose L through sufficiently large primes so that gcd(m,Q) divides b−1 (in fact one can avoid any extra valuations at primes of b−1, by taking L greater than those primes). Put any fixed allowed condition on the Q-coordinate, with positive density in the fixed-histogram coset there. The [small CRT theorem](https://github.com/eliottcassidy2000/math/blob/fbf4449433855ead2fcb53d17de1c1c1c9e1bd66/research/hardy-littlewood-fixed-digit-histograms-marked-crt.md) bounds this mass below uniformly over compatible cosets. For uniform CRT on the joint allowed coset, conditional on that same condition, the m-coordinate is still uniform on its permitted coset: the overlap with Q is already fixed mod g. Dividing the unconditional μ miss probability by a positive constant shows that the same separation still holds. For a prime p of Q not dividing b−1, its multiplicative order is >1 and cannot divide sufficiently large prime L. For p dividing b−1 with L>p, the repunit M≡L mod p is nonzero. This verifies the overlap condition.

Thus the problem is not just a spike in a few relative errors. Even a fixed ordinary wheel does not erase the resonance in this range. The [small-CRT mass bound](https://github.com/eliottcassidy2000/math/blob/c9873eae392b0a9529e54487fe33eda1bf4661a1/research/hardy-littlewood-two-mark-small-crt-mass-bound.md) explains why this still does not settle the actual-prime test: it is an integer obstruction at subpower scale, not an asymptotic for the missing power-sized signed or prime-weighted pool. Nor does it show that counting any particular two-mark event is impossible.

The shared structural move from the [rooted tournament carry archive](https://github.com/eliottcassidy2000/math/blob/e8de425104edc21bbec2c6f085d81befee8afc5a/05-knowledge/results/tournament_s233_three_addresses_polylog_carry_and_fiber_counts_20261211.md) is to retain the orbit's **named** phase positions. The lower bound needs both the common cyclic arrangement and the small overlaps of its significant windows; just summing their squared means gives the earlier, weaker chi-square result.
