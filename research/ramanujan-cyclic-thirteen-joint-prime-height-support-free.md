# Joint thirteen-clock lifts have a support-free integer height obstruction

Let S be the cyclic 13-vertex sign chart with forward differences {1,3,7,8,9,11}. Let B be an integer alternating correction of the chart, retaining the two first digits, its zero row sums, three unit planes and no other plane modulo 3^e, and five unit planes and no other plane modulo 13^f. Write H=max|B−S|. No restriction on the number or positions of changed comparisons is made. For all positive e,f,
```
945(1+H)^5 >= 3^(2e).
```
If the rational rank is twelve, then also
```
10395(1+H)^6 >= 3^(3e) 13^f.
```
Thus the finite precision repairs cannot have bounded integer height, regardless of which comparisons move. The second estimate is a rank-sensitive branch, not an unconditional cost in both exponents. The only other possible rational rank is ten; it is attainable at every joint finite precision.

## Proof of the obstruction

The principal 10-Pfaffian on vertices 0 through 9 of S is 63, so the corresponding minor of B is a 13-adic unit and is in particular nonzero. The coordinates retaining the 3-adic condition have the form J_3 plus a block divisible by 3^e, after an invertible 3-adic congruence. In the fifth exterior Pfaffian power, at most three factors can come from the unit planes. Each 10-Pfaffian, including the named unit above, is therefore divisible by 3^(2e). A 10-Pfaffian has 9!!=945 matching monomials of degree five, giving the bound.

For the rank-twelve case, the constant vector is radical by score preservation. Replace the last basis vector by the all-ones vector, a unimodular operation leaving the 0..11 core intact, so that core has nonzero 12-Pfaffian. Its divisibility is 3^(3e) from the three-plane condition, and 13^f from the five-plane condition. Its degree is six with 11!!=10395 terms. The two valuations multiply by coprimality. Rational rank is at least ten from reduction mod 13 and at most twelve by skew-symmetry, proving the dichotomy.

## Finite joint existence, including fixed real arrow signs

On the 12-core of S, the principal 6-Pfaffian on 0..5 is −1. In a block partition with leading block A and cross block C, replace the bottom-right block by −C^T A^(−1) C. This is integer because det A=1, and gives exact rational rank six. Reduction mod 3 already has that rank, so the replacement agrees with the original first ternary digit. Restore score zero by taking the last column to be the negative row sums of the core. On the 13-adic side use the [score-preserving triangle repair](https://github.com/eliottcassidy2000/math/commit/79a6037f428ac702369703b0b8838067bdfd8145) with coefficient −39/7 at (0,1,2), which has five planes at every local precision.

Put M=3^e 13^f and combine the two core edits entrywise modulo M, choosing the corrections in [−floor(M/2),floor(M/2)]. Restore zero scores at vertex 12 by row sums; the remaining entries are then automatically correct modulo both moduli. This gives H≤11 floor(M/2). If retaining the real sign of every original arc is also desired, add 6M times S to the matrix. The local residue classes and scores are unchanged and every real sign is restored, since every entry had correction of magnitude at most 11M/2. This does not preserve weighted cyclic translation symmetry, nor promise rational rank ten.

There is also an **exact rational-rank-ten integer** construction at any joint finite precision. Over each of the two finite rings the local twelve-core is respectively a sum of three or five unit symplectic pairs. Express it as X J_5 X^T with a twelve by ten matrix X, using zero columns for missing pairs. Combine the entries of the two factors X by CRT and form the same integral product. Extend X by a last row equal to the negative sum of its other rows to preserve scores. This gives rational rank at most ten, and the mod-13 rank forces equality. Its height is O(M²); no sign condition is asserted on that construction.

## Direct replay checks

A Pfaffian can be evaluated by expanding on the first index with alternating signs. For S the 0..5, 0..9, 0..11 principal Pfaffians are −1,63,351. The centered CRT construction tested at (e,f)=(2,2),(3,2),(4,3) returned H=585, 2106, 158184, respectively. Unit-pivot elimination, searching only for unit entries of the local rings, gives exactly ranks 6 and 10 with all residual rows zero at each of those pairs.

This uses the old [marked score/circulation distinction](https://github.com/eliottcassidy2000/math/commit/a6d713ced06c0bacf535a273cf9a5d1407f32858) and strengthens the height objection beyond the [six named edges](https://github.com/eliottcassidy2000/math/commit/25fff00e05746fa6d6d3f147208aa529f2ecc677). It does not sharpen the sparse mod-27 cutoff or settle optimal integer heights. The [real three-plane weighted chart](https://github.com/eliottcassidy2000/abstract-structures/commit/fc4fdef13bef4edd5100f5173fe5891867df8c2c) preserves a different package of marks; neither local CRT existence nor the support-free obstruction implies its rational, translation-equivariant counterpart.
