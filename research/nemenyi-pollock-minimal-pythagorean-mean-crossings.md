# Sharp two-slot mean moves in a Pythagorean Pollock frame

The [FCC/BCC construction](https://github.com/eliottcassidy2000/math/blob/92f6b1956f9b9e9730e1ecc4ba9574e8f15e307a/research/nemenyi-pollock-fcc-bcc-pythagorean-islands.md) gave a single tetrahedral sheet crossing, and ruled out octahedral sheet crossings while the other three slots are fixed. Here both families admit infinitely many **least nonzero mean moves**, from scaled (3,4,5) frames, with every index positive and distinct. The octahedral move changes the mean by one without changing the sheet; the tetrahedral move changes the mean by a quarter and crosses from the integer FCC chart to an odd BCC coset.

Use shifted tetrahedral indices, so F(x)=(x³−x)/6=T_(x−1). Write G(x)=(2x³+x)/3=O_x. In a pair of positive indices, let S be their sum and D their nonnegative separation. Then
```
24 (F(x)+F(y)) = S³+3SD²−4S,
 6 (G(x)+G(y)) = S³+3SD²+2S.
```
Replace (S,D) by (S+h,D−c), with h>0 and D−c≥0. The parity gate is c≡h (mod 2). The sum of the two index changes is h, and the smaller index moves by (h+c)/2 while the larger moves by (h−c)/2. In any valid move we must have c>h: if c≤h, both indices weakly increase and at least one strictly increases, contradicting strict monotonicity. Thus for fixed h the least allowed contraction is h+2. This is also a sharp support bound: a one-index change cannot preserve the figurate sum.

## 1. Tetrahedral: h=1 and c=3

The pair equation reduces to S²+(10−6D)S+(D−3)²−1=0. Its larger root is S=3D−5+z where z²−2(2D−3)²=−1. Put y=2D−3. Start at (z,y)=(41,29) and repeatedly multiply z+y√2 by (3+2√2)^8. The step matrix is the identity mod 16 (its fourth power modulo 16 has rows (1,0) and (8,1)). Thus y≡13 mod 16 and z≡9 mod 16 forever. D=(y+3)/2 is 8k with integral k≥2 and S is even. Take m=S/2−3k and embed the pair as the 4k half-separation at center m+3k in
```
(m−7k, m−k, m+k, m+7k).
```
It is the second and fourth entries; replace them by m−k+2 and m+7k−1. Both lists are strictly increasing since k≥2. The smallest entry m−7k=D/4+(z−5)/2 is at least 22; hence all four have positive ordinary tetrahedral index, and appending the same ordinary T_1 in both lists keeps each five-slot list distinct. The first shifted lists are (22,34,38,50) and (22,36,38,49), with five-term target **38,281**. The total shifted index sum changes by one. No nonzero integral index-sum change could be smaller.

## 2. Octahedral: h=4 and c=6

Every octahedral index sum is pinned modulo 4 by G(x)≡x (mod 4). For h=4 and c=6 the pair equation becomes 4S²+(52−12D)S+4(D−6)²+24=0. The larger root is S=(3D−13+z)/2 with z²−5(D−3)²=−44. Put y=D−3. The seed (9,5) generates solutions under multiplication by (9+4√5)^2=161+72√5. This step matrix is the identity mod 8, preserving y≡5 and z≡1 mod 8. So D=y+3=8k and S is even. Skip the seed: at the next step (z,y)=(3249,1453), giving k=182 and m=S/2−3k=1355.

Use the same quartet and change the marked pair by +5 and −1. For y≥1453 we have z>2y+19 by squaring, since y²−76y−405>0. In fact z≥2y+35 on this range, by the same comparison to 2y+35; consequently m−7k=(z−2D−13)/4≥4. Both lists are strictly increasing as k≥182. Append O_1+O_2+O_3=26 to each. The first witness is (81,1173,1537,2629) versus (81,1178,1537,2628), with seven-term target **15,610,776,166**. The quartet sum of indices advances by four, the smallest possible nonzero advance, so the mean changes by one. The sheet label modulo 4 remains the same, exactly as it must.

## 3. What the move buys

These are exact edges unavailable in the fixed-mean Vieta graph. The underlying integer-lattice data to retain are the marked pair sum and signed offsets, not merely the square norm of the companion. Both moves come from the same two-slot comparison but require different quadratic invariants, of discriminant 2 and 5 respectively. In particular equal-area or equal-radius projections alone cannot tell the two arithmetic jobs apart. Unlike a uniform fixed-center coverage argument, the constructions above have geometrically growing indices along a single Pell progression. They supply infinitely many exact moves, not a positive-density target cover or a proof of either Pollock conjecture.

An exact-integer replay checked the first 24 points of each displayed progression against their original figurate sums, parity and distinctness. The Pell and positivity arguments prove the entire infinite families.
