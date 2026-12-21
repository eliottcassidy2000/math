# Exact first complete rung of the e=2 ordinary rotation timer

Count the finite seed as rung 0. For p≥5, e=2 and T≥2, take the minimal-field rotation family of the [ordinary countdown construction](https://github.com/eliottcassidy2000/math/blob/d1602d837d126cb9de383c6e2752f1f86b4b9825/research/shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md), with [Euler's correction for the final scalar block](https://github.com/eliottcassidy2000/math/blob/de1e3918392c02cdf5fa60f7a0c3f7f38a4c31d3/research/euler-e2-timer-last-block-delay-and-carry-clock.md). The first **complete** rung, not merely centerless, is exactly
```
T+3+δ(T).
```
The delay δ(T) is computed from the following digits, indexed by binary orbit size:
```
c₀ = 2 − (T mod 2)
c_a = max(0, floor((T−a)/2^a))
      − 2 max(0, floor((T−a−1)/2^(a+1)))     (a≥1).
```
Read upward starting at a=0 with a running value t=0. On digit 2 set t=1; on digit 1 increase a nonzero t by one; on digit 0 set t=0. The answer δ(T) is the maximum value of t, including 0. Equivalently it is the longest block consisting of one digit 2 followed by consecutive 1s. This takes O(log T) integer operations. The final affine bank is indexed by the distinct binary sizes of T, with one Sylow-2 action at each size.

## Why the last scalar block matters

Write F=AGL₂(F_p), and Q_h(P)=F^h⋊P. The first centerless rung is T+2, with J complete and a scalar-action block L₁=F_p²⋊F_p× alongside Q_(T−1)(P_(T−1)). It cannot be complete: L₁ has an outer linear motion, because its inner linear action is only scalar, and the distinct solvable block separates as in the countdown proof. In the next step this block becomes F, but the existing affine blocks normalize **before** the new block is present. Thus rung T+3 is the first with exactly J×Q_T(P_T). It may already be complete.

The ordinary recurrence for the affine bank is Q_h(P)↦Q_h(N_(S_h)(P)). The proof uses intrinsic maximal normal p-subgroups and the rank-one operator images to recover its affine blocks; it is not a quotient tower in place of the ordinary group. At each size 2^a the current group is a product of Sylow 2-actions, each self-normalizing within its orbit. Its full normalizer merges two equal-sized orbits, and a silent size (one or zero orbit) has no merger. Distinct sizes cannot exchange. The normalizer is strictly larger exactly when there is a pair. Hence completeness of the whole rung is exactly the absence of a pair: J is complete, and the full ordinary normalizer calculation already accounts for all possible cross-block motions.

## Exact delay and examples

Euler's deposit clock has a carry from size 2^a upon arrival counts 2^(a+1)j+a+1, j≥1. Size 2^a (a≥1) has therefore received max(0,floor((T−a)/2^a)) orbits by time T, and sent twice as many as its own output count. Subtracting gives the formula above. Singletons begin arriving at time 1 and alternate between one and two.

After the last deposit, each level can carry at most once: induct on the level, using its initial digit at most two and at most one incoming orbit. An initial pair carries at the first step, regardless of any later input. A singleton carries one step after the level below sends its orbit. An empty level stops propagation. This proves the exact delay. At completion every digit is 0 or 1 and the total weighted sum of digits is T, hence those digits are the ordinary binary expansion.

Examples:
```
T:                    2   3   4   5   6   7   8   9   10   11   16
first centerless:     4   5   6   7   8   9  10  11   12   13   18
first complete:       6   6   9   9  10  10  14  14   14   14   23
```
For T=2^a, the digits are 2 followed by a−1 ones, giving δ=a and showing the bound T+3+floor(log₂T) is attained infinitely often. This is a first-hit calculation for e=2; it does not claim that other e follow the same timer or that the timer implements machine-controlled branching.
