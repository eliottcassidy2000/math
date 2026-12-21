# First inventory collisions with arbitrary cycle lengths

The [two-cycle lcm law](https://github.com/eliottcassidy2000/math/blob/49a7e0ca5a0a2f1835d955028d15902ee85f8b12/research/euler-gilbreath-aggregate-crown-cycle-inventory-series.md) has an exact many-cycle replacement, involving weighted partitions rather than pairs of lengths. Let l₁,…,l_c be the named cycle lengths, n their sum, and let r(b) count nonnegative integer vectors u with Σ l_i u_i=b. For c≥2 put B=min{b:r(b)≥2}. Then:

- The first collision after forgetting block order is at K=2B.
- At that first K, every nontrivial fiber has exactly two elements. Exactly binom(r(B),2) inventories have this defect.
- Thus the count at first contact is binom(2n+2B−1,2n−1)−binom(r(B),2).

For (2,3,5), the split 2+3=5 makes the first collision K=10, earlier than the best pair alone (K=12). There is exactly one two-element fiber at K=10, giving 20,030,009 inventories. The arithmetic Smith gcd is 1, so the collision carries no integral torsion.

## First-contact proof

Given two vectors of edge multiplicities with the same full inventory, the per-cycle X and Y equations force their differences to be constant +u_i on every P edge in cycle i and constant −u_i on every Q edge there. The common P count requires Σ l_i u_i=0. Write u=u⁺−u⁻ with disjoint nonnegative supports, so both weighted parts have the same mass b. The positive and negative parts of the full edge-multiplicity difference each weigh 2b, hence K≥2b≥2B.

Any two distinct weighted partitions at B have disjoint supports: a shared entry would cancel to give two distinct partitions of a smaller mass. Their difference therefore gives a legal cycle transfer of positive and negative mass 2B. Select the two edge-multiplicity vectors to be precisely those positive and negative parts. They share the aggregate inventory and attain the lower bound.

At K=2B equality leaves no common entries in the two edge vectors. Their cycle slack box is s_i=|u_i|; the two representatives use opposite endpoints on every nonzero coordinate. If a third vector had that inventory it too would have to disagree with the first by exactly s_i in each active cycle, so it must be the second. The unordered pair of B-partitions is recovered from these two edge vectors by reading which P-side full cycles move in each direction. Consequently each unordered pair gives exactly one doubled fiber.

## Closed series when all cycles have the same length

If l_i=l for all c cycles, the cycle-slack formula in the two-cycle note reduces to

    (1−z^l)^(c−1) (1+(c−1)z^l) / (1−z)^(2n).

Indeed for slack vector s of sum S the possible P counts, divided by l and after subtracting the residual counts, are all S+1 integers from 0 to S. With t=z^l the slack series is Σ (S+1)binom(S+c−1,c−1)t^S=(1+(c−1)t)/(1−t)^(c+1). The cycle residual factor (1−t)^(2c) produces the numerator. Its first correction is −binom(c,2)z^(2l), as the collision theorem predicts. For three length-two cycles the first count is 1,362 at K=4, compared with the raw 1,365.

A direct bounded-sumset check through K=24 reproduced the first contacts for the length lists (2,2,2), (2,3,5), (3,4,7), (2,3,4,6), (2,2,2,2) and (2,3,7,11). The weighted-partition test concerns finite aggregate inventories, not occurrence in prime tapes.
