# First everywhere-local split in the Farey norm descent: 23

The [Gaussian area test](https://github.com/eliottcassidy2000/abstract-structures/blob/078b33e1862c40fccaf4f055cb854fefd151a270/abstract-concepts/hardy-farey-gaussian-length-triangle-gluing.md) and [Eisenstein descent](https://github.com/eliottcassidy2000/math/blob/9b37238d44d24ac65d7e9f9948868b3d38efe80d/research/first-25-eisenstein-farey-triangle-height-descent.md) use fixed invariants 4 and 3. Let their common invariant vary:
`D=4AB−(C−A−B)^2>0`.
On a sorted triple A≤B≤C, mutation replaces C by 2(A+B)−C, or similarly for another coordinate. Mutations are shared-basis changes, not arbitrary number replacements.

## Canonical roots and classes

The replacement is positive because the product of the two possible C labels is (A−B)^2+D. Only the largest coordinate can decrease, and does so exactly if C>A+B; if C=A+B the mutation is a self-loop. Equal-height mutations are always self-loops, since they only change one coordinate and leave the sorted sum unchanged. Hence every triple has a unique reduced root and mutations never connect different roots. At a root B≤C≤A+B, so 4AB−A²≤D and 3A²≤D. The exact roots through 25 (omit empty D) are:
- 3: (1,1,1)
- 4: (1,1,2)
- 7: (1,2,2)
- 8: (1,2,3)
- 11: (1,3,3)
- 12: (1,3,4), (2,2,2)
- 15: (1,4,4), (2,2,3)
- 16: (1,4,5), (2,2,4)
- 19: (1,5,5)
- 20: (1,5,6), (2,3,3)
- 23: (1,6,6), (2,3,4)
- 24: (1,6,7), (2,3,5)

The same roots classify integral positive binary forms of discriminant −D up to determinant ±1 basis change. Attach [A,C−A−B,B] to (A,B,C). Changing sign of one basis vector swaps the opposite faces; relabeling the face amounts to choosing another ordered signed basis among u,v,u+v. Conversely elementary swaps, sign changes and shears generate all unimodular changes, and one unit shear is choosing u+v and v in the same face, with a sign or opposite-face operation if needed. Thus equal roots are equivalent to the existence of one integral chart.

## The first local/global separation

D=23 has reduced forms Q=x²−xy+6y² and Q'=2x²−xy+3y² on different roots. They are nevertheless determinant-one equivalent modulo **every positive integer**. Here is a proof, not a finite-modulus extrapolation.

Q' represents 1 p-adically for every prime. At odd p≠23 its reduction is nondegenerate. In diagonal coordinates each of the sets ax² and 1−by² has (p+1)/2 elements, so they meet; the solution has a nonzero derivative and lifts. At 23 the form is 2(x−y/4)² mod 23 and 2=5² mod 23, so again it represents 1 with a nonzero derivative. At 2 the pair (0,1) gives 1 mod 2 with odd first derivative. In each local lattice, extend the resulting unit-length vector to an oriented basis. Translate its second vector by a multiple of the first to set the cross coefficient to −1; this is possible also at 2, since the initial cross coefficient is odd by the discriminant. The determinant now fixes the remaining coefficient to 6. The prime-power charts combine by CRT at every modulus; no global integral chart exists.

23 is the first such duplicated local class by the root table. At 12 and 16 one form has content two and the other is primitive. At 15 the two are distinguished at 3, and at 20 at 5: the form on the root with A=2 has a nonsquare rank-one coefficient at that prime, whereas the form with A=1 represents 1. The finite check tried actual oriented bases at moduli 32, 243, 125, 343, 121, 169, 289, 361, 529, 841, 961 as a sanity check only.

## Scope and numerology

At 23 the modular data forget an entire mutation component, not just one face label. The [old 23-site Golay/Rule 90 archive](https://github.com/eliottcassidy2000/math/blob/046bf208aac0074b8cd6f2248b8f6c9774fc73f4/research/heraclitus_first_42_rule90_golay_centroid_clock.md) has two reciprocal field factors with matching scalar Rule 90 clocks and opposite shift marks. Shared numeral and a useful caution about missing chart information; no isomorphism is asserted. This is also the same logical distinction as the [110-halving Collatz local pass](https://github.com/eliottcassidy2000/math/blob/271f6e214608d0b219ef00d676bc4df6a377d7c4/research/collatz-cheap-square-mark-110-passes-every-finite-modulus.md) versus [Fermat's marked integral ideal audit](https://github.com/eliottcassidy2000/abstract-structures/blob/b0645d61b806501b294b24714c1aae9f993c5708/abstract-concepts/collatz-square-mark-110-all-height-unit-obstruction.md), not a proof of that audit or of Collatz.
