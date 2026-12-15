# Table-free lifting for eight dyadic slips, and the sharp ninth-slip threshold

[The eight-slip decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) lifts mixed parity using 7,168 residues modulo 32. [Euler isolated their three-bit predicate](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md) using the finite certificate. Here the seeds are explicit and neither decision nor construction needs the table. The ninth coordinate removes the exceptional congruence altogether in the moment model.

## Exact image and its threshold

Write Z=Σz_i, W=Σz_i², U=Σz_i³. Over Z₂, the mixed-parity image for eight inputs consists exactly of
```
Z≡W≡U (mod 2), and
if 4|W then U−Z≡2+W/2 (mod 4).
```
For n≥9 inputs the image is exactly the equal-parity locus; padding by zeros suffices after nine. This threshold is sharp since (0,0,0) is outside the eight-input mixed image. A finite rectangular request is possible iff it has a completion in this low-bit predicate; lift that chosen completion, then truncate the input coordinates. This addresses mixed inputs only. Pure-parity branches of the full eight-slip decoder use the original parity recursion.

Necessity follows from reducing powers modulo 2. If W is divisible by four, the number of odd entries is divisible by four, hence is four for mixed eight-input tapes. With c even entries congruent to 2 mod 4, W≡4+4c mod 8 and U−Z≡−2c mod 4. This proves the extra rule.

## A unimodular lift in a named residue fixture

Prescribe residues r_i in {0,1,2,3}, with at least three distinct classes. Let (Z₀,W₀,U₀) be their moments. The exact image within this residue fixture is determined by:
```
Z=Z₀ mod 4,  W=W₀ mod 8,  U=U₀ mod 4,
2U−3W=2U₀−3W₀ mod 16.
```
Necessity follows by writing z_i=r_i+4v_i. After dividing the moment differences by (4,8,4), subtract three times the second scaled moment from the third and divide that last difference by two. The resulting integral-polynomial map has per-coordinate contributions
```
v,   rv + 2v²,   [3r(r−1)/2]v + (6r−3)v² + 8v³.
```
Freeze all but three v_i from distinct r_i classes. Over F₂ the function of these three variables is linear with columns (1,r,T(r)+1), T(r)=r(r−1)/2 mod 2. The derivative matrix has columns (1,r,T(r)), since the square derivative vanishes. Both are invertible: modulo 2 the four columns are all four points (1,a,b), and any three are independent. Choose the unique solution modulo 2, then ordinary one-bit lifting solves all named target digits. This proves sufficiency constructively and avoids both the old residue atlas and a singular Jacobian.

## Choosing the residue fixture without a search

Let k be the number of odd residue entries, c the number of entries 2, and l the number of entries 3. The three residues and extra phase are
```
Z₀ = k+2(c+l),   W₀ = k+4c+8l,   U₀ = k+8c+26l,
2U₀−3W₀ = −k+4c+12l mod 16.
```
* For W mod 4 nonzero the two possible odd counts are k=W mod 4 and k=(W mod 4)+4. The choice and how to lift each case are spelled out below.
* For W divisible by 4 choose k=4 and c=1 or 2 to match W mod 8. Both even residues occur. Choose l in 0,…,4 of the required parity. Then U mod 4 follows from the extra congruence, and l can vary by 2, changing the phase by 8. This matches either possible phase.

For the first bullet, use k in {1,5}, {2,6}, or {3,7}, respectively, not only the larger value. The formulas show U₀−Z₀≡−2c, so choose c parity from U−Z. Then the residue W mod 8 determines the unique k of the two choices. For the small k cases (1,2,3) one need not vary l by 2: c can instead vary by 2 or 4 within the available even slots. In fact c+=2 changes the phase by 8 and preserves the lower residues, provided that both choices have enough residue support. At k=1 take c=1,3 if odd or c=2,4 if even, so both even classes are present. At k=2 use c=1,3 if odd or c=2,4 if even, again both even classes present; l∈0,…,2 meets either parity. At k=3 use c=1,3 if odd or c=2,4 if even, and l∈0,…,3. In the large k cases take c=0 or 1 as fixed by W and pick l=1,3 or 2,4 according to the required parity. These alternatives fit since k≥5, and both odd residue classes occur. That l change of 2 changes the phase by 8. Thus every permitted lower triple has both compatible phases.

At n=9 the only missing classes are the four ruled out at eight. Take k=8 with c=0 or 1 according as W≡0 or 4 mod 8, and one even residue. Then U₀−Z₀≡−2c is precisely the other residue class from the k=4 choice. Using l=1,3 or 2,4 fixes its parity and supplies either phase. All three required classes occur.

## Relation to the wider seminar
The [uneven coset-jet calculation](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md) subtracts named overlapping coordinates and then counts residual numerator zeros over a field. Here preserving the marked rectangular precision requires a triangular row transform *and* one additional normalized phase before three named coordinates form an invertible lifting chart. The [axis-cap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2a95a0f2d26ac69e86e69a0124d42176b763b1b7/abstract-concepts/axis-clearance-two-axis-multiplier-frontier.md) gives the analogous warning about counting total degree rather than keeping the two individual directions. No conclusion about allowed slip multiplicities in the released terminal rows, higher elementary coefficients for nine input slips, or a cross-prime lattice.
