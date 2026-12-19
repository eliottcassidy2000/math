# Six wheel holes, a two-hole mark, and the exceptional outer action

This replays the [wheel-front witness](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md) and makes its comparison with the automorphism tower exact at the level of marked actions. It does not identify the fold with the automorphism functor.

## The actual prime block

Trial division on the full interval [18540463,18540503] gives prime offsets
`0,16,18,28,30,34,36,40` from 18540463. Discard offset 0 to get the old block. Relative to the same origin, the holes (odd integers prime to 3 that are not prime in the marked interval) are

    old: 22,24
    new: 4,6,10,12,22,24.

Their respective least prime divisors in the new order are 11,101,7,5,5,7. The seven half-gaps are (8,1,5,1,2,1,2). Folding the last six gives 3; folding the first six gives 0; the full fold therefore gives |3−0|=3. Thus the change is 2→6 in hole count, but 3→3 in height; read back toward the winning parent it is 6→2. The zero is the sibling's height, not a statement about the count or the residue labels of holes.

## Which action gives a genuine six-to-two comparison?

On an uncolored six-point set, the stabilizer of the old unordered pair is S₂×S₄ of order 48: it is the centralizer of the transposition on that pair. An outer automorphism of S₆ exchanges the transposition class with the class of three disjoint transpositions. The centralizer on the other side is C₂ wr S₃, also of order 48: it stabilizes the resulting *perfect matching* of all six points. So the exceptional action gives a real alternate reading of a two-point mark, as a partition into three pairs of six points. It does not send S₆ to S₂ or turn the numerical height 3 into three matching pairs. For the classical result, see [Jagadeesan–Karnik's construction](https://math.mit.edu/research/highschool/primes/materials/2016/conf/4-3%20Karnik-Jagadeesan.pdf). Its group-level distinction is that Aut(S₆) has 1440 elements; by contrast Aut(S₂)=1. Apart from 2 and 6, the symmetric groups are complete and the conjugation step already fixes their type.

The actual wheel has two repeated colors. Swapping its two holes colored 5 or its two holes colored 7 generates H≅C₂×C₂, with orbit sizes (2,2,1,1). The old pair holds one element from each repeated-color pair. No nonidentity element of H preserves that old pair setwise. Under any outer automorphism, the two generating transpositions become fixed-point-free triple transpositions, and their product remains a double transposition (the unique involution class with centralizer order 16). Its image therefore has two orbits by Burnside's count (6+0+0+2)/4. Neither is a singleton, so the orbit sizes are (4,2). The abstract subgroup survived; its action on the six holes did not. In particular the outer image cannot be the original color-preserving relabeling action. If one keeps the integer order of the holes, even the original color swaps cease to be physical symmetries.

There is still a small genuine automorphism **type sequence** attached to the color-only abstraction: C₂×C₂ → GL₂(F₂)≅S₃ → S₃. This is not a canonical containment tower at its first step (the initial group is abelian), and it has no arrow corresponding to the fold's change from six holes to two. This matches the atlas's [carrier/mark distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md): recording the return object up to isomorphism does not preserve the action. Compare the [marked periodic-obstruction note](./fermat-collatz-automorphism-tower-periodic-mark-obstruction.md), where forgetting a marked return likewise loses the pertinent phase. None of these finite maps transfers a global run estimate from group theory to consecutive primes.
