# Overlapping Moore switches and a fixed 40-bit locator

This refines the [ten-bit flag](https://github.com/eliottcassidy2000/math/blob/7d136a457e37171cd59b64bd8acee23fb88df371/research/moore57-support90-universal-fixed-switch-sketch.md) and the [two-read Frobenius locator](https://github.com/eliottcassidy2000/math/blob/8641385ac1d785280650a9ac0b9c0decc93b0e13/research/ramanujan_moore57_universal_pooled_switch_sketch.md). Work in the formal binary switch model with the 90 + 90 named five-anchor packets and at most one common anchor between distinct blocks on a shore.

## When the ten-bit tags already suffice

Write x,y for the nonzero field labels of the two packet pairs. The existing two-read recipe maps a unit switch to (xy,x²y). Every field label here needs only ten bits if we require the following restricted separation: two distinct switches cannot cancel provided, on **at least one shore**, their pairs are distinct and share a packet. Indeed that shore's sum difference is the difference of the labels of the two remaining packets, which are distinct. From a single switch's two read values the quotient recovers x and then y; unequal x or unequal y therefore prevents cancellation. In the special subcase where the other shore has precisely the same pair in both switches, even the single original ten-bit read suffices.

## Greedy global locator: four fewer bits

To locate an arbitrary switch, both shores must distinguish all unordered packet-pair labels. In characteristic two it suffices that every block sum of two or four distinct packets is nonzero. Every involved family of at most four blocks has private anchors: a block of size five can meet at most three other blocks, in at most one anchor each. Thus each collision condition is a nonzero linear form on anchor weights.

As in the ten-bit proof, assign each collision condition to its last nonzero anchor. An anchor is contained in 10 blocks and absent from 80. It occurs in precisely 10·80 two-block conditions and at most
```
10 binom(80,3) + binom(10,3)·80 = 831,200
```
four-block conditions: an odd number of the selected blocks must contain it. So at most 832,000 weights are forbidden at any step, and GF(2^20) suffices. Two pooled values over that field give the 40-bit locator and never cancel on two distinct formal switches. A fixed locator for the entire formal family needs at least 24 bits, since binom(90,2)^2 different switches must be distinguished. These are weighted reads, not individual grid entries.

## Which three switches can cancel before sketching?

Over F₂ the full pooled change of one switch is a nonzero rank-one outer product. If three distinct switches sum to zero, the sum of the first two has rank one. Their left factors or their right factors must be equal: otherwise pairs of independent left and right factors give rank two. Equality of packet-pair difference vectors on one shore implies equality of the packet pairs themselves (any four columns are independent by the private-anchor argument). Thus all three switches have a common named pair on one shore.

On the other shore the three distinct pairs have zero combined incidence exactly in either of two cases:
1. They form a triangle of named packets, so the three pair mark vectors sum to zero already before applying the incidence map.
2. They form a matching on six packets, whose five-anchor sets form the [six stars of K6](https://github.com/eliottcassidy2000/math/blob/4583f917b2b61a2246f221e751495400ec34e76f/research/moore57-small-degree-aware-margin-patches-odd-primes.md). For this restricted support, a nonempty dependency must use six packets, and each of their five anchors must meet a different other packet. This exhausts the pair intersections and gives exactly the six stars.

Both conditions suffice. The second is the only genuine parity-only triple cancellation in the full pooled read; it says nothing about whether such a six-packet configuration is realizable in a Moore graph. Over odd characteristic the six-star dependency is impossible for signed three-switch sums: the fifteen pair labels would require any two involved coefficients to be negatives, contradicting a triangle. The ordinary signed triangle telescoping on the unfixed shore still cancels over the integers.
