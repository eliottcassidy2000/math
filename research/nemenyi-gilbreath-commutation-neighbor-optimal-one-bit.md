# Both-pass is the exact optimal one-bit read for long commutation banks

In the [shared-neighbor commutation experiment](https://github.com/eliottcassidy2000/math/blob/49fb9702db14b0024e26c07a5fba2429a50f54d2/research/nemenyi-gilbreath-commutation-neighbor-chernoff-gap.md), the best exponential approach to the limiting TV among all one-bit local encoders, deterministic or randomized, is achieved by asking **did both commutation checks pass?** This holds for every odd prime p, not just asymptotically in p. Nonadaptive variation of the encoder across neighbors does not improve the exponent. The bit can be computed with expected physical cost 1+p⁻² checks per neighbor: read one and only read the other after a pass. In contrast, the agreement bit that is optimal on the two-neighbor square requires reading both checks.

## Reduction to two channels

For a=p⁻² and x=p^(j−4), the raw status has law (x,a−x,a−x,1−2a+x), in order 11,10,01,00. The slow comparison is j=0 vs 1; it upper-bounds the exponent of any bank by the signed-mixture overlap inequality. A randomized binary encoder is a point of the four-dimensional unit cube. For any fixed Chernoff parameter t, the binary affinity is concave in the channel probabilities because each geometric mean R(h)^t S(h)^(1−t) is jointly concave. A minimum is attained at a deterministic encoder. Taking the minimum over both t and encoder therefore loses nothing by enumerating deterministic partitions.

Up to bit complements, these are the two informative pair partitions and the singletons. The pair split by just one root is uninformative, while the agreement split has parameter y=1−2a+2x. A singleton 10 or 01 is obtained by accepting half the disagreement outputs. The singleton 00 can also be simulated from this same bit, with probability of acceptance (1−2a)/2+y/2. Those maps cannot improve its Chernoff information. This leaves precisely the both-pass singleton 11 and the agreement bit. For both-pass the rank-0/rank-1 comparison is indeed slower than rank-1/rank-2 by thinning; it therefore achieves any upper bound obtained from the first comparison.

## Strict comparison for every odd prime

Set u=p⁻⁴,v=p⁻³ and let q₀=2(a−u)>q₁=2(a−v) be the disagreement probabilities. The both-pass Chernoff information is at least (√v−√u)²/2: choose the Hellinger parameter 1/2 and use −log z≥1−z. For the agreement bit, it is at most the maximum of the two binary KL divergences from the midpoint (q₀+q₁)/2 to q₀,q₁. Indeed for any t, the t-weighted average KL from a common law to the two alternatives is at least their negative log affinity, by subtracting the KL to the tilted law. The KL Hessian on [q₁,q₀] is at most 1/[q₁(1−q₁)], because q₀<1/2. Taylor expansion bounds the midpoint maximum by
```
(q₀−q₁)² / (8q₁(1−q₁)).
```
The ratio of this upper bound to the both-pass lower bound is
```
(√p+1)² / [2p(p−1)(1−2(p−1)/p³)] < 1.
```
Indeed after dividing by p the numerator is at most (1+1/√3)² and the denominator is at least 4(1−4/27). This proves strict optimality against the remaining competing partition.

Finally, for independent, possibly different encoders at F positions, the affinity at a common tilt is the product of their affinities. Each factor is at least exp(−C_*), where C_* is the optimal both-pass information above. The optimal tilt for the bank thus gives total Chernoff information at most F C_*. This yields the same exponent bound even for a sequence of different encoders: the tilted log likelihood has mean zero and variance O_p(F), since every nonzero local likelihood ratio is bounded between the extremal raw likelihood ratios. Restricting to log likelihood within F^(2/3) of zero gives overlap ≥exp(−F C_*−o(F)), as in the fixed-encoder proof. Trivial equal laws need no tilting. Repeating the both-pass encoder attains the bound.

For the physical short circuit, each first check passes with probability a under every intersection rank, and a failure already determines the bit. Adaptive choice of an encoder based on prior neighbors is not part of this optimality assertion. All laws are finite palette laws, not prime-adjacency estimates.
