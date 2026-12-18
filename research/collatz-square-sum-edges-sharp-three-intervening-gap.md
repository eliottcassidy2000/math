# Square-sum Collatz edges: a sharp long-exponent gap

Use the accelerated positive Collatz map T(x)=(3x+1)/2^a on odd x, where a=v_2(3x+1). Mark the edge x→T(x) when x+T(x) is a perfect square. On **every** positive orbit, two marked edges must have at least two intervening accelerated moves. If the first mark has halving exponent at least four, there must be **three** intervening moves, and that stronger bound is sharp. In particular it applies after the [144/1,440 affine join](./collatz-144-1440-actual-seeds-signed-join-and-square-exit.md), whether or not subsequent iterates stay in that affine family.

## Proof

Write y=T(x) and x+y=R². The exponent a is even: (2^a+3)x+1=2^a R² gives a square root of -3 modulo every prime divisor of 2^a+3 (multiply its reduction -3R²=1 by -3). For a odd this odd modulus is 2 modulo 3, so it has an odd prime factor p≡2 modulo 3. A square root of -3 modulo p would produce a nontrivial cube root of unity via (-1+sqrt(-3))/2, impossible. Thus a≥2 is even, and y≡1 modulo 3. Another marked edge cannot start at any input 1 modulo 3: a marked edge has even valuation, so both odd sites would be 1 modulo 3 and their sum would be the nonsquare 2.

There is also a forced dyadic prefix. Since R is even, reduce

    3R² = (2^a+3)y−1

modulo 16. For a=2 this gives y≡7 or 11; for a≥4 it gives y≡11 or 15. In both cases the exponent leaving y is exactly 1. The possible residues of w=T(y) modulo 8 are respectively {3,1} and {1,7}. Also w≡2 modulo 9, since y≡1 modulo 3.

* If w≡3 modulo 8, its outgoing exponent is 1, so that edge is unmarked; this branch makes no assertion about the edge after it.
* If w≡7 modulo 8, its outgoing exponent is 1, so that edge is unmarked. Its successor u=(3w+1)/2 is 3 modulo 4, again forcing exponent 1 and an unmarked edge.
* If w≡1 modulo 8, its exponent is exactly 2. Its successor u=(3w+1)/4 is 4 modulo 9. The edge from w is unmarked because w+u≡6 modulo 9. The one from u is unmarked because u≡1 modulo 3.

Thus the edges from y and w are always unmarked; the edge from u is unmarked whenever a≥4. Any possible pair with exactly two intervening moves must start at exponent 2 with y≡7 modulo 16 and prefix (2,1,1).

## The only short-gap branch lands in the 144/1,440 rail

For the remaining prefix (2,1,1), substitute the first edge sum R² and compute

    x=(4R²−1)/7,   y=(3R²+1)/7,
    w=(9R²+10)/14, u=(27R²+44)/28.

In particular u≡17 modulo 27, and u is odd, so u=17+54t is **exactly** the positive join family. This does not say that the incoming path is one of the original two prefixes. It says that any possible two-intervening-move pair lands at the same marked exit site. Consequently the [join square test](./collatz-144-1440-actual-seeds-signed-join-and-square-exit.md) forces the next exponent to be 4 or 16 modulo 18. In particular, the entire two-intervening case has minimum total valuation 2+1+1+4=8; no claim is made that its two square equations have a simultaneous integer solution.

## Sharpness and the 144/1,440 test

    10,672,725 → 125,071 → 187,607 → 281,411 → 422,117 → 79,147
    exponents:        8          1          1          1          4

The first and last edge sums are 3,286² and 708² respectively. In this witness there are exactly three intervening edges. It is a general-orbit witness, not a claim of equality on the named 144/1,440 family.

On a cycle with k odd sites, write S for the number of marks and L for the number whose exponent is at least four. The disjoint gaps between consecutive marks give 3S+L≤k. To include a single mark, apply the gap theorem through the next lap. This separates the fixed local packing cost from the surcharge on the long exponent. A structural similarity to the [144-wrap Petersen phase register](./collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) is that a mod-3 observation sees only the first exclusion; the dyadic branch and the extra ternary digit certify the entire forbidden gap. This is a square-mark packing bound, not a global Collatz descent or cycle exclusion.
