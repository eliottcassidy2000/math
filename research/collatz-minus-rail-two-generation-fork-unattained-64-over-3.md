# The minus rail has an unattained two-generation collar at 64/3

For the [eligible two-generation fork on the plus rail](https://github.com/eliottcassidy2000/math/blob/1fef379134e813b8796539080b8c33004210643c/research/collatz-eligible-two-generation-fork-sharp-149-over-7.md), the exact minimum ordinary max/min ratio is 149/7. On the minus rail, with the accelerated odd map built from 3x−1, the corresponding infimum is **64/3**, and no finite fork attains it. A fork consists of seven distinct nonmultiples of three: a target z, two parents x<y, and two parents of each. Every minus fork of ratio <22 has x≡29 mod 36 and the same exponent stencil (1,3), (4,6), (1,3) as its plus counterpart.

## Proof

For a minus step with exponent a landing at z, the preimage is (2^a z+1)/3. The two root exponents have the same parity. If they differ by at least four, y≥16x−5 and the larger parent of y is at least (8y+1)/3≥(128x−39)/3>22x. Thus y=4x−1. If its larger parent's exponent is at least five, that parent is ≥(128x−31)/3>22x. If the exponent is four, it needs y≡2 mod 3, hence x≡0 mod 3, contradicting eligibility. The larger exponent is at least three by sibling parity, so the y-branch uses (1,3).

Here y≡1 mod 3. The two parent eligibility tests remove 4 and 1 mod 9 respectively, so y≡7 mod 9 and x≡2 mod 9. The x-branch uses even exponents, but exponent two gives a multiple of three. Its exponents are therefore 4,6, since exponent eight breaks the ratio-22 limit. The target z must be (3x−1)/2: if its smaller incident exponent were ≥2, z≤(3x−1)/4 would put its ratio to the exponent-six ancestor above 22. Odd z now requires x≡1 mod 4, giving x≡29 mod 36.

Conversely all such x realize the fork, with
```
z=(3x−1)/2, y=4x−1,
parents of x: (16x+1)/3, (64x+1)/3,
parents of y: (8x−1)/3, (32x−7)/3.
```
All seven are distinct positive odd integers prime to three, by the preceding residues and their explicit sizes for x≥29. The smallest is x and largest is (64x+1)/3. The first example is target 43, parents 29,115, and grandparents 155,619,77,307. The exact signed shift gives the ratios (64−1/x)/3 on the plus family and (64+1/x)/3 on the minus family. The same limiting constant therefore conceals an attainment distinction, supplementing the [shared signed ternary inverse-ray comparison](https://github.com/eliottcassidy2000/math/blob/3403b2c907df9adb402bc4d35289f6e10d1f45de/research/collatz-signed-fresh-join-exact-multiple-parent-collar.md). This is a statement about a finite reverse fork, not convergence.
