# A sharp single-tape balance gap with two shared bits

[Shannon's exact two-bit curve](https://github.com/eliottcassidy2000/abstract-structures/blob/58046c75b1205a5f9cd3351e1a3f49d8449cf6e6/abstract-concepts/shannon-gilbreath-two-shared-bits-exact-discounted-curve.md) optimizes over mixtures. For stride one, two shared bits, and any marked entrance, the **single-tape** gap has the following exact formula throughout 0<q≤2^(−3/5):
\[
\min_{\text{one tape}}\operatorname{TV}(P,U)=
\sum_{j=0}^2\big((1-q)q^j-1/8\big)_+ .
\]
Here P is the normalized geometric law of successive three-bit words, and U is uniform on the eight three-bit words. In particular q=1/2 costs exactly **1/2** on one tape, versus **5/16** from entrance 00 or **1/4** from entrance 01 in the convex hull. The bound holds for prime tapes, but the realizing tapes below are unrestricted.

## Mass bound and exact ordered paths

Give time j the atom a_j=(1−q)q^j. For any fixed word, if it gets b heavy atoms (weight above 1/8), its positive excess above 1/8 is at least the total of those atoms minus b/8. Summing over words gives a lower bound equal to the sum of the separate heavy excesses, even when several land on the same word. For all q, no j≥3 is heavy: q^j(1−q)≤q³(1−q)≤27/256<1/8.

From entrance 00 take the three-bit edges
```
000, 001, 010, 101, 011, 111, 111, ...
```
and from entrance 01 take
```
010, 100, 000, 001, 011, 111, 111, ...
```
Use bit complement for the other entrances. Each consecutive pair really does overlap in two bits. The first five edges are distinct and never recur. Their masses are the individual a_j. The remaining mass q^5 is on a sixth edge; in the specified range it is at most 1/8. Thus only the first three could be heavy and all are separately placed, so the bound is attained.

This complements [Euler's deterministic entrance constraint](https://github.com/eliottcassidy2000/math/blob/main/research/euler-gilbreath-exception-discounted-flow-deterministic.md): it gives a complete single-tape optimum on a finite interval rather than a bound from a single mandatory edge. It also distinguishes the archive's [marked terminal-bank circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/d8e9d85039c1a6f4354bc2a7727f0fab03dd82e0/abstract-concepts/gilbreath-terminal-bank-flow-polytope.md) from a path that has to spend indivisible geometric drops in order. There is no claim here that 2^(−3/5) is the largest interval endpoint for the formula.
