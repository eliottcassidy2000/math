# Binary gate lanes cool arbitrary bounded peaks: periodic and random theorems

Use [the exact two-step Gilbreath lane rule](./littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md) and [Shannon's maximum-survival lemma](./gilbreath-binary-lane-maximum-survival-zero-run.md). Write b for the binary lane, h for the nonnegative integer lane, with h≤M, M≥2. One time unit is two ordinary difference steps. The current maximum cannot increase, and survival of the current maximum at a named position across ℓ times requires ℓ specified consecutive initial gate bits zero. Unlike the isolated-spike argument, the following estimates allow arbitrary interacting peaks.

## Deterministic periodic theorem

Suppose the binary lane has least period P=2^r q, q>1 odd. It stays nonzero under the XOR shift b↦(I+T)b: if a power of I+T killed it, some larger dyadic power would also kill it, whereas (I+T)^(2^s)=I+T^(2^s) and P does not divide 2^s.

Starting at time 2^r, the sum of the bits in each residue class modulo 2^r within one P-period is even. Indeed the time-2^r map is I+T^(2^r), and later XOR shifts preserve this property. As the row is nonzero, one residue class contains at least two ones. Any two in the same class have forward cyclic distances at least 2^r in both directions. Thus the longest cyclic run of zeros is at most P−2^r−1. Apply the maximum-survival lemma in successive blocks of length P−2^r. By time
```
2^r + (M−1)(P−2^r)
```
the whole height lane is binary; the resulting interleaved row and all its descendants are binary. The height lane need not share the period or even be periodic.

If P is dyadic, the gate lane dies by time P and there is no such general conclusion: with b=0 the period-three height lane (2,2,0) rotates forever. But if both lanes have a common dyadic period P, the full height lane instead becomes zero by time P+P·ceil(log_2(M+1)). After time P the height update is plain absolute difference. Its reduction modulo two dies in P steps; hence the whole row is then divisible by two. Reapply at the rescaled height until the divisor exceeds M.

## Fair gates theorem

If the initial b bits are independent fair bits on the required semi-infinite lane, then at a named site j, even arbitrary h chosen as a function of b satisfies
```
Pr[h((M−1)ℓ,j)>1]
  ≤ ((M−1) + ℓ(M−1)(M−2)/2) 2^(−ℓ),  ℓ≥1.
```
Let T=(M−1)ℓ. At times kℓ, try to lower the maximum by one simultaneously at every row site in the target's remaining backward cone. If the k-th lowering fails after all preceding lowerings succeeded, Shannon's lemma requires an all-zero length-ℓ gate interval at time (k−1)ℓ, for some output site in the remaining cone. At that stage there are T−kℓ+1 sites. Such gate intervals are uniform in {0,1}^ℓ because the Pascal shift is triangular on consecutive readouts: each successive output brings in a fresh rightmost input with coefficient one. No independence across stages or from h is required. Union bound over sites and stages gives the formula; no exponential count of predecessor paths enters.

For fixed M the last tail bound is summable in ℓ. The identical calculation for a time not divisible by M−1 starts the argument at the leftover first few updates. The shifted gate row still has uniform finite intervals by the triangular argument, and the height bound M is preserved. The first Borel–Cantelli lemma therefore gives almost sure eventual cooling at each fixed named site, and simultaneously at all countably many named sites (with site-dependent onset). It is not an independence assertion about parity bits of actual primes. In particular neither the periodic nor the fair-gate hypothesis has been established on the prime-2 border.
