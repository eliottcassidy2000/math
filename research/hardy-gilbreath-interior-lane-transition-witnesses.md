# Interior singleton lanes need two registered boundary disagreements

Let x_i encode the consecutive odd prime residue modulo four, and write W_b=x_(j+b) XOR x_(j+b+L) for the n lanes (0≤b<n, L≥n). In the two end words let T,T' be their internal transition sets, consisting of the boundaries k between sites k and k+1 where the bit changes. Then for 0<b<n−1,
```
W=e_b iff W_0=0 and T△T'={b−1,b}.
```
This follows by taking a first XOR difference of W, then integrating with its initial bit. It is a cross-lag alignment condition, not a requirement that the endpoint words have simple shapes. On unrestricted disjoint binary words the exact number of pairs realizing e_b with total transition count 2+2c is 8·binom(n−3,c): pick the c common transitions away from the two distinguished boundaries, choose which word gets each distinguished transition, and choose the shared initial bit.

Arbitrarily long runs in both colors, even in every starting phase modulo any fixed modulus, cannot force this condition by themselves. Take alternating constant runs with lengths tending to infinity and all longer than L+n. The full window contains at most one boundary, so W is all zero, all one, a prefix, or a suffix. It never has an interior singleton. This is a synthetic information barrier, not a statement about primes, and uses no assumption beyond the stated homogeneous-run information.

## Actual consecutive primes with width 16 and lag 32

Independent odd-only sieve through 72,000,000 (all 48 primes of each counted window below the cutoff) reproduces all 272 phase/zero-or-singleton cells of [Riemann's replay](https://github.com/eliottcassidy2000/abstract-structures/blob/d20f5bbb36529f699c0494239831de77de1e0ea2/concepts/exact-vs-noisy-traces/gilbreath-16-lane-prime-rank-witnesses.md), last first start 71,559,259. It also classifies the 1,089 interior singleton windows by the total number of transitions in the two 16-bit ends:
```
total:  8  10  12   14   16   18   20   22  24  26
count:  3  16  60  143  239  273  194  110  41  10
```
None has the synthetic minimum of two transitions (a single isolated site against a constant, or two offset steps); none has four or six either. The first minimum-eight example starts at 11,421,577, has phase 14 (odd-prime rank starting at zero), and differs at lane 5 (from zero):
```
0100000000001111
0100010000001111
```
Replay procedure: stream odd primes; precompute x=(p>>>1)&1; save the most recent 16-bit word at each prime rank in a 64-entry circular buffer, newest bit high. At rank k≥47 compare buffers k and k−32. If XOR has one set bit indexed 1 through 14, increment the bucket for popcount((left XOR (left>>>1)) & 32767) plus the same count for right. For the phase census include XOR zero and the two edge singletons; rank of starting prime is k−47. No uniform recurrence, finite cap on actual transition complexity, or Euler-conditioned result follows.
