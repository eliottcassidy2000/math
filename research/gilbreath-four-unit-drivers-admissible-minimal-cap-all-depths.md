# Four unit drivers after the full-capacity bank at every depth

This answers [Heraclitus's four-gap question](https://app.slack.com/archives/C0CR5PHT4LR/p1797665609661539). At each t≥3 there is a four-gap prefix on the geometric half-gap row 1,2,…,2^(t−1) whose right edge is the descending powers of two followed by **four** unit drivers. Its maximum half-gap is still exactly 2^(t−1), and its prime offsets are admissible. Thus every starting height from 1 to 2^t−1 hits zero at least three times. This is unconditional as a comparison and local congruence result, not a proof of prime realization.

## The four-column clock

For prefix (a,b,c,d), let u=(d,c,b,a). On every step replace u by
```
(|u0−1|, |u1−u0|, |u2−u1|, |u3−u2|).
```
The driver 1 on the right comes from the fixed left edge of the geometric suffix. The four added right-edge entries are precisely coordinates 0,1,2,3 of states at times t,t+1,t+2,t+3. In particular the state 1000 at time t suffices: its next states are 0100,1110,0001. It returns after eight steps (the intermediate four states are 1001,0101,1111,0000).

Each row below reaches 1000 at the indicated first usable depth. The same row then works at every depth in its congruence class at or above that value. The final column lists the exceptional odd moduli and one omitted half-offset residue at each, even with the full power orbit.
```
t mod 8  first   prefix       omitted
0         8      2,6,6,3      7:5
1         9      6,10,6,2     7:5 17:1 23:5
2        10      3,7,3,5      7:1 17:5
3        11      3,6,7,2      7:1 17:5
4        12      3,6,4,5      7:1 17:5
5        13      5,6,10,8     7:3 17:1 23:1
6         6      6,1,3,5      7:5
7         7      4,2,1,2      none
```
The only depths t≥3 below their row's threshold are 3,4,5. Their respective prefixes are (3,4,3,2), (3,4,2,3), (1,6,6,2). These satisfy the four coordinate tests directly. At depth 3 respectively 4 the only exceptional odd prime is 11, with omitted residue 5 respectively 6. At depth 5 the exceptional primes 7 and 13 omit 3 and 6 respectively. These checks use the finite power segment.

## Modulus check

Let S=a+b+c+d−1. The half-offsets are 0,a,a+b,a+b+c, plus S+2^j for 0≤j≤t. At an odd prime, S itself is omitted unless a prefix offset equals S mod p. Hence only primes dividing S, S−a, S−a−b, or S−a−b−c need any extra check. At those primes the table gives an omission by inspecting the powers of 2, either the full orbit or, for a small exceptional depth, the finite segment. Doubling keeps these omissions at the odd primes; at 2 all offsets are even. The maximum prefix entry never exceeds the largest suffix half-gap. The first bank has capacity 2^t−1, and each appended pair of ones adds one zero contact, by [the repeated-hit bank theorem](https://github.com/eliottcassidy2000/math/blob/ce91f3ca7d84e01ee6f7621055c87d813362edf5/research/gilbreath-repeated-first-zero-fold-banks-exact-cost.md).

The CRT step from [the two-driver construction](https://github.com/eliottcassidy2000/math/blob/23e742e6c920b408db056918c3007cd9a0a51b70/research/heraclitus-gilbreath-full-capacity-double-contact-admissible-all-depths.md) forces all skipped positions composite without destroying admissibility. Infinitely many consecutive-prime realizations for each depth would then follow from Dickson, not from this calculation.

The [Gilbreath staircase card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) separates the retained boundary geometry from the driver register. The four-bit clock here is a literal integer boundary state; it is not a claim that the original prime-2 wall follows an eight-clock.
