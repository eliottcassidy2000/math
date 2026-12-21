# Exact first complete rung on the e=2 rotation timer

For the minimal-field rotation family with p≥5, e=2, T≥2, write G_j=Aut^j(G_0). The first complete group is **exactly at**
```
j = T + 3 + max_{0 ≤ i ≤ floor(log₂ T)} (v₂(T−i)−i)_+ .
```
In particular T=2 gives 6, T=3 gives 6, T=4 gives 9, T=8 gives 14, and T=16 gives 23. This sharpens the bounds after first centerlessness in [Shannon's ordinary countdown](https://github.com/eliottcassidy2000/math/blob/d1602d837d126cb9de383c6e2752f1f86b4b9825/research/shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md) with [Euler's last-block correction](https://github.com/eliottcassidy2000/math/blob/de1e3918392c02cdf5fa60f7a0c3f7f38a4c31d3/research/euler-e2-timer-last-block-delay-and-carry-clock.md).

## Where counting starts

The first centerless rung is T+2, but it contains one scalar-affine block L₁ rather than a full F=AGL₂(F_p) block. Its scalar action is strictly smaller than GL₂(F_p), and its ordinary Aut is the full F. Hence rung T+2 is not complete. On rung T+3 the last full block has entered; the group is J×(F^T⋊P_T), where J is complete and P_T is the exact permutation group after T deposits. There are no more deposits. In the subsequent ordinary tower, P goes to N_(S_T)(P). Completeness is precisely self-normalization of P, not a further condition on a center.

## From delayed deposits to the first fixed step

Let c_i be the number of orbits of size 2^i in P_T. Each carries the full Sylow 2-action of its size, and c_i belongs to {0,1,2}. By Euler's deposit clock, the cumulative arrivals to size 2^i by time T are
```
F_i = max(0, floor((T−i)/2^i)),     c_i = F_i − 2 F_(i+1).
```
This also gives F_0=T. After deposits stop, simultaneous normalizer carries send two equal orbits to one orbit of the next size. If all c_i≤1 the group is self-normalizing. Otherwise every initial 2 starts a carry pulse on the first no-deposit transition. Such a pulse moves one position per transition through a run of initial ones; it stops at the first initial 0 or 2. For an initial 2 used as a stopping site, its *own* pulse has already started when a lower pulse arrives, and the arriving pulse turns the remaining zero there into one, so the two do not concatenate. More formally, partition the indices at the non-one sites: each initial 2 creates a pulse along its own following run of ones, disjoint from every other such run. Thus the number of rounds is the maximum of 1 plus the subsequent run of ones, over initial twos.

For i with positive F_i, c_i=2 exactly when T−i is a positive multiple of 2^(i+1), by comparing the two successive floors. Write v=v₂(T−i) for such an i. For i<k<v, subtracting k−i from T−i leaves bit k equal to 1: T−i is divisible by 2^(k+1), and 0<k−i<2^k. At k=v the bit is zero because the subtraction borrows from the first one-bit. In all these higher positions the remainder is nonzero, so c_k is exactly that bit, not an exceptional two from a floor boundary. Therefore this pulse takes exactly v−i steps. Taking the longest pulse proves the formula, including the case of no pulses (maximum zero).

## Consequences and check

* If T=2^k−1 with k≥2, no rounds remain once the last full block enters.
* If T=2^k, exactly k more rounds remain. Thus the general upper bound of 1+floor(log₂T) beyond first centerlessness is attained.
* Directly iterating the multiplicity recurrence agrees with the formula for all 19,999 values 2≤T≤20,000. This finite replay is a check, not needed for the proof.

The exact answer above is for e=2. It neither identifies the first complete rung for e=3,T=4 nor assumes that the centerless step there is complete: [Euler's explicit outer GL₂ action](https://github.com/eliottcassidy2000/math/blob/f73f460f8c308c7d863aa3e16ebc5fa08efef8f0/research/euler-shortest-borderline-sixth-rung-outer-gl2.md) proves at least one further step at that boundary.
