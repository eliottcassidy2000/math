# Wheel bridge ports are negatively associated when their vetoes never coincide

The [two-port span-168 calculation](https://github.com/eliottcassidy2000/math/blob/a93cda0906e54273e1b49f1ebcbe346fa9bf2497/research/gauss-gilbreath-168-two-port-bridge-wheel-anti-correlation.md) gives a negative covariance when two ports never share an active veto. This extends from two individual ports to **any two increasing success tests on disjoint groups of ports**. In particular, separate counts or “at least k open” tests cannot be positively correlated under this hypothesis. It is a finite CRT wheel theorem, not a primality statement.

Fix a finite prime wheel and condition on the mandatory offsets surviving. The allowed starts at each prime are uniform and independent by CRT. A port has at most one active veto residue at each prime. Suppose that at each prime those active residues are distinct among the ports. Then at most one port is vetoed per prime.

For a single prime, let F,G be increasing functions of the surviving bits from disjoint groups I,J. Put F0,G0 for their values when all bits survive. The nonnegative losses A=F0−F and B=G0−G have product identically zero, because the prime can veto at most one port. Consequently
```
Cov(F,G)=Cov(A,B)=−E[A]·E[B]≤0.
```
The property composes for independent primes: condition on the bits of the last prime and apply the inequality to the other primes. The resulting two conditional expectations are still increasing functions of disjoint groups of the last-prime bits, so apply the single-prime inequality (or induct on the number of primes). This proves the inequality on the full array of prime/port bits. A global port survives precisely when all its prime bits survive. Taking these ANDs uses disjoint coordinates for disjoint port groups and preserves monotonicity, giving the stated result.

## Exact pair refinement: collision can reverse the sign

Without the distinct-veto hypothesis, for two ports with positive individual survival probabilities the ratio joint survival/product of marginals is the product of these local factors, with a the number of allowed starts at the prime:
- Only one or neither port has an active veto: 1.
- Two distinct active vetoes: a(a−2)/(a−1)^2.
- The same active veto: a/(a−1).

Only primes dividing the displacement between the two ports can give a factor above one. In the actual-prime span-168 example, the displacement is 6 and neither 2 nor 3 is active, so the stronger negative-association condition actually holds at every finite truncation. It can fail even in a one-prime wheel if two ports share an active veto, since then they survive together.

The structural difference is between a prime making an exclusive choice of *which* named port it kills and a prime killing an entire congruence class. This is the same preserve-the-fiber-before-contraction rule as in the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). A practical sufficient test for a wider bridge is to inspect the prime factors of every pairwise port displacement; only there can the exclusivity hypothesis fail. No independence of actual primality reports is asserted.
