# Split test lines through self-nodes with unequal norms

The [equal-norm splitting line](https://github.com/eliottcassidy2000/math/blob/6674c84c4755d4d10b42a69d128f5bc8fa1a793e/research/eight-plane-det-cover-complete-saturation-by-splitting-test-line.md) cannot see a self-node: at a self-node of one branch, the other branch norm is a unit. The [marked Ferrers pairing register](https://github.com/eliottcassidy2000/abstract-structures/blob/e3ef0cad68fc133fc3fcd1174db3766546584a45/abstract-concepts/zeckendorf-norm-addresses-determinant-cover-sheet-probes.md) therefore suggests changing the partition of twelve root pairs, not adding more equal-norm tests. One can make the product a square even with unequal norms and prescribe which self-node types the line sees.

## Construction

Use the same general diagonal line L and smooth preimage conic Q. On Q choose twelve distinct free orbits for the Klein four sign group. A type is one of the three nonidentity relative signs. Fix k=0,…,6. Assign k orbits to X-self, k to Y-self, and 12−2k to mixed. On an X-self orbit put two simple X zeros and no Y zero, choosing the two representatives to differ by the prescribed nonidentity sign. Interchange the branch roles on a Y-self orbit. On a mixed orbit put one X and one Y zero with any prescribed relative sign. This consumes exactly 12 zeros for each degree-12 restriction to Q.

The norm of a section on Q records the sum of its zero multiplicities over each orbit. Thus at X-self and Y-self orbits the product D_X D_Y has order two on L, and at a mixed orbit it has order 1+1. There are no other zeros. Over C the restricted product is a square. For k>0 the two restricted norms are unequal, with different supports. Write W=±sqrt(D_X D_Y)|_L for the two lifted sections.

The same extension argument as for the equal-norm test applies. Each individual source zero on Q is simple. At each two-zero orbit the two source representatives may belong to the same equation, but they are distinct points if they do; independent normal derivatives are available by adding Q times quartics, whose evaluations at the two representatives are independent. The projected branches therefore can be transverse. There are no triple orbits on Q and no branch zeros at the coordinate endpoints. Off Q the previous independent-quartic jet conditions and axis tests apply without change. Consequently the construction lies in the connected marked open deformation family of the pinned determinant cover. No assertion is made that the particular pinned cover has these splitting lines as algebraic curves.

## Integral readout

The strict lifted line meets the exceptional curve over each selected node exactly once. At one such node the transverse tests make the tangent of L distinct from both tangent lines of the branch; after blowing up the base it meets the exceptional base line at a nonbranch point, transversely, and either lifted section has one such intersection. Thus the pairings with the X-self, Y-self, and mixed sums are exactly the prescribed counts. These are global marked sums by relative sign and can be transported back along the marked family.

For example k=1 gives one X self-node of any named type and one Y self-node of any named type, together with ten mixed nodes of independently chosen types. Keeping all but one choice fixed and subtracting the resulting tests gives an integral unit **difference** between any two self-type columns on one branch, with the other branch and mixed columns unchanged. On just (H, three X-self sums, three Y-self sums, four mixed sums), the span of the readouts is the full integer sublattice cut out by
```
sum X-self = sum Y-self,
2 sum X-self + sum mixed = 12 (H read).
```
To verify: base k=0 with all mixed labels the identity gives the H direction subject to the equations. A single retag reaches every type-difference direction within a family (use k=1 for the self families). The difference of a k=1 row with a k=0 row changes the common self total by one and the mixed total by minus two, producing the remaining independent generator. This is a statement about **test pairings**: it is not a rational relation among the column divisor classes, and it does not identify their full primitive saturation or the fourfold residue correspondence.

The link to the [Moore Ferrers guard](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md) is the move from a one-family-per-slot ledger to a full marked allocation: for this construction the two branch degree budgets are actual constraints, and force equal self totals. The fifty-slot Moore claim is a separate combinatorial model. No fifty-slot sextic is used.
