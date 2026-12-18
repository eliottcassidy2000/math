# The discriminant-47 Farey comparison needs an oriented five-state mark

The [discriminant-23 local/global class bit](./first-25-farey-discriminant-23-local-global-class-bit.md) has two unoriented terminal triples. At 47 the same descent produces three, with entries all in the first-25 atlas:

    (1,12,12), (2,6,7), (3,4,6).

For A≤B≤C the Vieta move is C→2(A+B)−C. At a terminal triple, C is the lower root (or both coincide) and C≥B. Consequently 4AB−47 is square with 0≤4AB−47≤A² and 3A²≤47. Exhausting A=1,2,3 gives exactly the displayed triples. Height strictly decreases when the move applies. The associated forms, replacing a sum by a difference where convenient, are

    Q0=(1,1,12), Q1=(2,1,6), Q2=(3,1,4),

where (A,B,C) in this display means Ax²+Bxy+Cy², not three side labels. Completing the square gives respective minima 1,2,3 on nonzero integer vectors; in each form the only vectors attaining its minimum are ±(1,0). Therefore the three terminal forms cannot be interchanged by an integral basis change. Three unsigned labels are necessary and sufficient to pick a class among all triples in the area-47 equation. In orientation-preserving comparisons Q1 and Q2 each split: Qj and its B→−B reflection cannot be equivalent, since a determinant-one change taking the unique minimum vector to its sign changes B only by a multiple of 2A. Q0 and its reflection are equivalent by the same shear since A=1. This gives exactly five oriented classes, using the descent to normalize every basis.

## A full shared local chart still cannot read those classes

For any odd prime p≠47, Q0 represents A=2 or 3 by a primitive point over Z_p. To see it, intersect the two sets of (p+1)/2 residues in (2x+y)²+47y²=4A. For p∤A the point is automatically nonsingular. At p=3 and A=3, use the nonzero point (2x+y,y)=(1,1) mod 3, which is nonsingular. At p=47 use y=0 and x=7 for A=2 or x=12 for A=3 modulo 47, then lift. Extend to a unimodular pair. The polar coefficient can be shifted to 1 by adding a multiple of the first column when 2A is a unit; at p=3 and A=3 its value is ±1 mod 3, so choose the determinant sign of the second column appropriately before shifting. At p=2 every form has odd polar coefficient and discriminant −47≡1 mod 8; Q0,Q1,Q2 each split into two integral linear factors with unit determinant (for Q1 and Q2 use the coordinate whose leading square coefficient is a unit if possible; for Q1, the second coefficient is even too, so factor using the two distinct projective simple roots mod 2 instead). In factor coordinates all are the product form. Comparison between any two of the original forms has determinant squared 1, so choose determinant +1 by swapping the two factors if needed. At odd p any determinant −1 comparison can similarly be corrected for the oriented genus: p∤47 by a reflection in a vector of unit norm, and p=47 by a reflection in the first vector of unit norm. Thus all five oriented classes have the same local charts.

## The five marks compose as one clock

Let ω=(1+√−47)/2, with ω²−ω+12=0, and I=(2,ω) in Z[ω]. Over 2 the polynomial splits at the simple roots 0,1. Since the even root is 0 mod 4, I²=(4,ω). The normalized norms on the bases (2,ω) and (4,ω) are (2,1,6) and (4,1,3); the latter becomes (3,−1,4) under a determinant-one quarter-turn. The element 4+ω has norm 32 and is divisible by the prime I but not its conjugate (ω is 1 in the conjugate residue), so I⁵=(4+ω). I is not principal since Q0 does not represent 2. Thus I has order exactly five, and the five oriented labels are its powers; losing orientation identifies the inverse powers. This is a literal multiplicative counterpart of the old one-fixed/two-paired 3→5 split, not an equivalence to a Moore graph or to absolute shtuka descent.
