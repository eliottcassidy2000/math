# Six wheel holes, one old pair, and the outer automorphism of S₆

The [original wheel calculation](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md#the-one-unpaid-continuation) supplies an actual unpaid extension at 18,540,463. The [fifteen-duad/fifteen-syntheme dictionary](https://math.stanford.edu/~vakil/files/sixjan2308.pdf) for the exceptional automorphism makes precise which symmetry a chronological mark rules out.

## Exact marked wheel

Subtract 18,540,463. The consecutive prime offsets are `0,16,18,28,30,34,36,40`. The extended wheel holes are `4,6,10,12,22,24`; the marked **old pair** is `{22,24}`. The half-gap row is `[8,1,5,1,2,1,2]` and the row immediately before the apex is `[0,3]`. The right-hand 3 survives unchanged. The deletion count grows from two to six, but the sibling cost is zero. Trial division across the interval and iterated differences reproduce these values.

## The two different ledgers of size 15

Forget the geometry and prime-factor names, but keep the six hole names and the old pair. Write H for the pair stabilizer in S₆. If t is the transposition exchanging that pair, H is exactly C(t) ≅ S₂×S₄, of order 48. Thus arbitrary relabeling gives fifteen choices for the old pair, with H the stabilizer of one.

An outer automorphism takes t to a product of three disjoint transpositions. Accordingly it sends H to the stabilizer of a perfect matching, C₂ wr S₃, also of order 48 and of index 15. These are not conjugate: the pair stabilizer has two vertex orbits, of sizes two and four; the matching stabilizer is transitive on the six names. In particular **no outer automorphism of S₆ can preserve the pair-stabilizer conjugacy class**. This is an obstruction from one chronological mark alone, before remembering any spatial or prime attribution. The full named arithmetic block is not claimed to have S₆ symmetry.

An exact way to tell apart the two equal-size ledgers: an old-pair swap fixes **seven** pairs but only **three** perfect matchings. The fixed pairs are the old pair plus any pair among the other four; the fixed matchings must pair the two swapped names, and then there are three matchings on the remaining four. A triple swap has the reverse profile: it fixes three pairs and seven matchings (its own, or one internal pair with one of two cross-pairings on the other four, giving 1+3·2). Direct enumeration of all fifteen matchings verifies the counts.

## Tower direction versus deletion direction

For n≥3 except 6, the inner map Sₙ→Aut(Sₙ) is an isomorphism, whereas at n=6 it has index two. At n=2, S₂≅C₂ is abelian and Aut(S₂)=1. The index-two extension at six and the collapse at two are different phenomena. In the standard tower of a centerless group every stage embeds into the next: injectivity follows from trivial center, and Aut(G) is centerless because an automorphism commuting with every inner automorphism fixes each element of a centerless G. In particular a finite centerless tower cannot have a nonconstant finite loop or literally move from S₆ to S₂. The index two at six is not a two-point return.

The supported bridge is a test on the *observer*: replacing the two named old holes by a pairing of all six can leave the number of possible marks unchanged but destroys the type of the stabilizer and the 7:3 fixed-mark signature. Keep the old-pair mark when looking for a tower-like lift of the wheel. The current computation neither supplies such a lift across depths nor makes Gilbreath or Collatz equivalent to tower stabilization.
