# A width-six all-prime signed alias with two fixed gap moments

[Hadamard's fixed-span example](https://github.com/eliottcassidy2000/math/blob/771291aa934d6f88af59d90e97c96261578d7fac/research/gilbreath-minimum-width-all-prime-fixed-span-pinned-prefix-alias.md) preserves the first four primes but changes one penultimate entry. The [first-moment extension](https://github.com/eliottcassidy2000/math/blob/bcaf7f79f1906f85ba50ae94f68180bb14bdd73c/research/gilbreath-prime-2-fixed-span-first-moment-width-six-family.md) preserves the first three primes. Pin just 2,3, and width six already suffices to preserve the span, first **and second** moments of the gaps, all comparison signs, and the full parity triangle, while the apex changes from 1 to 3. Then six is sharp for a pinned prefix 2,3. The continuations use primes, not consecutive primes.

```
2 3 41 131 137 277    2 3 43 127 139 277
1 38 90 6 140        1 40 84 12 138
37 52 84 134         39 44 72 126
15 32 50            5 28 54
17 18               23 26
1                   3
```
The top gaps change by (0,+2,−6,+6,−2). This finite third difference annihilates weights 1, i, i², so the zero-based moments are (275,796,2692) in both rows. All top parities agree and propagate throughout the triangle by difference mod 2. There is exactly one minus sign in the comparison sheets (the third comparison in the first gap row), and no ties.

For minimality let h_i be the changes to the prime entries. Fixed endpoints and the pinned first two entries imply h_0=h_1=h_(n−1)=0. By summation by parts, fixed first and second gap moments imply sum h_i=0 and sum i h_i=0 on the free interior indices. At n≤5 there are at most two free indices, so those equations force h=0. This rules out any alias at those widths, irrespective of the choice of sign sheet.

## An admissible one-parameter family

For x≥41 use
```
A=(2,3,x,3x+8,3x+14,7x−10),
B=(2,3,x+2,3x+4,3x+16,7x−10).
```
Direct folding gives the length-three rows (15,x−9,2x−32) and (5,x−13,2x−28); all earlier comparisons have the same signs as at x=41 by the affine formulas. The final length-two rows are (x−24,x−23) and (x−18,x−15), giving the stated apices. The seven nonconstant linear forms are admissible: x=41 works modulo 2,3,5,7, and for every larger prime each form excludes at most one residue. Dickson would therefore give infinitely many all-prime aliases of this exact type. It does not enforce a genuine consecutive continuation from 3, which in these examples is deliberately skipped.
