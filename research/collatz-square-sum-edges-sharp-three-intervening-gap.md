# Two Collatz square-sum edges need three intervening odd-to-odd moves

Use the accelerated positive Collatz map T(x)=(3x+1)/2^a on odd x, where a=v_2(3x+1). Mark the edge x→T(x) when x+T(x) is a perfect square. On **every** positive orbit, two marked edges must have at least three intervening accelerated moves. This is sharp. In particular it applies after the [144/1,440 affine join](./collatz-144-1440-actual-seeds-signed-join-and-square-exit.md), whether or not subsequent iterates stay in that affine family.

## Proof

Write y=T(x) and x+y=R². The exponent a is even: (2^a+3)x+1=2^a R² gives a square root of -3 modulo every prime divisor of 2^a+3 (multiply its reduction -3R²=1 by -3). For a odd this odd modulus is 2 modulo 3, so it has an odd prime factor p≡2 modulo 3. A square root of -3 modulo p would produce a nontrivial cube root of unity via (-1+sqrt(-3))/2, impossible. Thus a≥2 is even, and y≡1 modulo 3. Another marked edge cannot start at any input 1 modulo 3: a marked edge has even valuation, so both odd sites would be 1 modulo 3 and their sum would be the nonsquare 2.

There is also a forced dyadic prefix. Since R is even, reduce

    3R² = (2^a+3)y−1

modulo 16. For a=2 this gives y≡3 or 7; for a≥4 it gives y≡11 or 15. In both cases the exponent leaving y is exactly 1 and w=T(y) is 1 or 7 modulo 8. Also w≡2 modulo 9, since y≡1 modulo 3 and the exponent leaving y is 1.

* If w≡7 modulo 8, its outgoing exponent is 1, so that edge is unmarked. Its successor u=(3w+1)/2 is 3 modulo 4, again forcing exponent 1 and an unmarked edge.
* If w≡1 modulo 8, its exponent is exactly 2. Its successor u=(3w+1)/4 is 4 modulo 9. The edge from w is unmarked because w+u≡6 modulo 9. The one from u is unmarked because u≡1 modulo 3.

Thus all three edges starting at y,w,u are unmarked.

## Sharpness and the 144/1,440 test

    10,672,725 → 125,071 → 187,607 → 281,411 → 422,117 → 79,147
    exponents:        8          1          1          1          4

The first and last edge sums are 3,286² and 708² respectively. In this witness there are exactly three intervening edges. It is a general-orbit witness, not a claim of equality on the named 144/1,440 family.

On a cycle this gives at most floor(k/4) distinct marked edges among k odd sites: a marked edge reserves itself and the next three indices. For cycles of length below four the same no-repeat conclusion follows by applying the theorem through the next lap. A structural similarity to the [144-wrap Petersen phase register](./collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) is that a mod-3 observation sees only the first exclusion; the dyadic branch and the extra ternary digit certify the entire forbidden gap. This is a square-mark packing bound, not a global Collatz descent or cycle exclusion.
