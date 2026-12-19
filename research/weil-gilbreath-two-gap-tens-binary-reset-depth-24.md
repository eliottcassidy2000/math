# Two gap tens: the exact wheel ceiling for binary reset is depth 24

The [one-gap-ten height-three fence](https://github.com/eliottcassidy2000/math/blob/951bce5660171da76aa7940947d67dc6ba0af098/research/littlewood-gilbreath-one-gap-ten-thirteen-depth-fence.md) and [one-gap-ten binary reset](https://github.com/eliottcassidy2000/math/blob/fa4e919dcb230e1dc67c1e48cd2855b543e891e2/research/gilbreath-isolated-gap-ten-binary-reset-at-depth-eighteen.md) extend as follows. In any consecutive-prime window above 11, with gaps at most 10 and at most two gaps of 10 in every 25 consecutive gaps, **row 24 of the half-gap difference triangle is binary**; all later rows follow exactly the Rule 90 parity recurrence wherever defined. Row 16 already has height at most two. This is a local reset, not a leading-one theorem.

Both cutoffs are sharp on admissible tuples. Height 3 at depth 15 is witnessed by half-gaps `4515123432123432`. Height 2 at depth 23 has exactly two admissible words among the six starting-residue/word hits on the wheel through 11:
```
123432151512331332343213
312343233133215151234321
```
The words are reverses, and both pass the complete modulus check through 23. Consecutive-prime realization is conditional on Dickson with distinct CRT guards for every unmarked interior point, as in the one-gap source. No actual prime witness at depth 23 is asserted.

## Exact proof by finite cones

All top half-gaps lie in [1,5]. Row two has height at most 3 by the [extreme-cone argument](https://github.com/eliottcassidy2000/math/blob/8204e64c2230458b9fe6e8bbd5622baf29a3615e/research/littlewood-gilbreath-extreme-driver-cones-prime-wheel.md) for maximum 4 with endpoints 1 and 5: the modulo-three condition forces the alternating extreme cone, so the second fold kills it. Hence to reach 3 at depth 16 the row-two ancestor window must have only 0,3 entries. The wheel 2310 excludes every such 17-gap cone reaching height 3 with at most two 5s. On removal of one of 3,5,7,11 it leaves respectively 382,144,122,4 signed-residue hits. The direct full fold and this restricted test give the same zero count on the full wheel.

Once row 16 is capped at two, a cell can reach 2 at any later depth only if its full row-16 ancestor interval uses 0 and 2. This maximum-cone property follows by iterating the observation that |u−v|∈{0,2} at a height bound of 2 forces compatible ancestral states throughout a maximum-to-zero cone: a parent cell of height 2 forces one child 2 and the other 0, and adjacent zero cells propagate the alphabet through the shared child. Equivalently, apply the same named-extreme cone lemma used for the cap-eight argument. Reject any newly produced row-16 height 1; check the apex of the full cone for 2. Depths 16 through 24 yield exactly
```
168, 76, 58, 20, 18, 16, 10, 6, 0
```
wheel hits by starting residue and half-gap word. The restricted search visited 1,420,132 states and matched the independent unrestricted scan through depth 23 (6,064,342 states). A binary row stays binary because its absolute difference is XOR.

## Replay

Maintain the full right edge E at a raw half-gap prefix. If b is appended, the new edge is F[0]=b and F[j+1]=abs(F[j]−E[j]); its final entry is the apex. Iterate starts coprime to 2310, permit b=1,…,5 with at most two uses of 5, and reject an append at a nonunit position. For the height-three test at depth 16 optionally reject F[2] not 0 or 3 once defined. For the height-two test at depths 16–24 reject F[16]=1 once defined. Count complete cones by their apex. To obtain the sharp admissible words, check twice each partial sum, including the empty sum, omits a residue modulo each prime up to the number of positions. Larger primes cannot be covered. The result uses the [column-boundary register](https://github.com/eliottcassidy2000/math/blob/68885ada5caec7696b3d2fa96718cb59787829b3/research/weil-gilbreath-bounded-cap-all-append-suffix-register.md) and the [atlas boundary convention](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) to retain the right ancestor cone instead of pooling its heights.
