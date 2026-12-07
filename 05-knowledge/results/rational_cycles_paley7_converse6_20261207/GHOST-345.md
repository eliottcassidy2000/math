# The ghost before 3–4–5: two parity charts and an orientation norm

This continues the [primitive tournament triangle](PRIMITIVE-TRIANGLE.md), which associates an exact rational quadratic 3-cycle to any primitive nonzero edge code (a,b,d), a+b+d=0, up to global sign and cyclic rotation. Together those two equivalences give a unique form (a,b,−a−b) with a,b ordered positive. Forgetting temporal orientation additionally identifies (a,b) and (b,a). These are exactly the coprime positive pairs of the subtractive Euclidean tree: at an unequal pair subtract the smaller from the larger, and the unique root is (1,1). This tree is a binary address chart, not itself the ternary Berggren tree.

## The root lives on a mirror

For a sorted pair m≥n>0 set E(m,n)=(m²−n²,2mn,m²+n²), writing the legs in Euclid's order. At the root (1,1) this is (0,2,2), which reduces to (0,1,1). The rational dynamics attached to the same root do not degenerate: its edge code is (1,1,−2), which rotates to (−2,1,1), and it yields c=−29/16. In the Pythagorean picture m=n is a reflection boundary, where the difference of squares vanishes; in the tournament picture all three edge differences remain nonzero. Before this integral point the zero-coordinate directions (1,0,−1) and permutations give degenerate circle data as well, but are excluded from the dynamical code by the transport denominators.

The root's ordered children are (2,1) and (1,2). Forgetting the leg order they give the single first positive primitive triangle (3,4,5), whereas the directed edge code retains the distinction between the children. The minimum positive primitive hypotenuse is 5 since m>n≥1 implies m²+n²≥5, with equality just at (2,1).

## An exact two-chart dictionary for every primitive Pythagorean triple

Each sorted coprime unequal pair is either of opposite parity or both odd. Let J(m,n)=(m+n,m−n). Then J²=2I and on rational projective parameter space J is an involution. On primitive integer pairs it takes the opposite-parity sheet to the both-odd sheet; the inverse is ((a+b)/2,(a−b)/2). Coprimality follows from gcd(m+n,m−n) dividing 2 and both outputs being odd; in the reverse direction any common divisor of the half-sums divides the original two odd numbers. Their half-sum and half-difference have opposite parities because their sum is odd.

The exact identity is
    E(m+n,m−n)=2(2mn,m²−n²,m²+n²).
Thus after primitive normalization and forgetting the order of the legs, every positive primitive Pythagorean triple has exactly two sorted coprime parameter pairs: the usual opposite-parity pair and its both-odd reflection. There are four ordered primitive tournament codes over each triple, up to global sign and rotation, since both pairs have unequal entries. At the ghost the two projective presentations (1:0) and (1:1) are interchanged by J and collapse to the same degenerate triangle, but the zero-coordinate presentation is not allowed for a rational cycle.

The edge-code denominator from the previous note is 2mn(m+n)=nP, where P=2m(m+n) is the Pythagorean perimeter for the opposite-parity sheet. The odd sheet has denominator 4m(m²−n²)=2P(m−n). Example: the 3–4–5 perimeter is 12, and the two sheets have dynamical vertex denominators 12 for (2,1) and 24 for (3,1). Neither Euclid's leg swap nor its scaling therefore preserves the rational cycle.

## Why 29 splits into 301 and 421

Write Q=−(ab+bd+da), R=abd and V=(a−b)(b−d)(d−a). The denominator of the quadratic parameter is 4R² and its negative numerator is
    N=Q³+(R²+RV)/2 = ((V+R)/2)² + 7R².
Reversing the code keeps Q,R and negates V, so the two readings differ by RV. The square formula follows from the cubic discriminant V²=4Q³−27R².

For a short proof of the first identity, multiply the half-sum formulas by 2R. The resulting vertex numerators X,Y,Z are homogeneous cubics; N=X²−2RY is homogeneous sextic and rotation-invariant. Any such sextic splits into a symmetric part in the span of Q³,R² and an alternating part proportional to RV: the latter is divisible by the Vandermonde V, leaving a symmetric cubic, and a+b+d=0. At (1,1,−2) the direct formula gives N=29. At (2,1,−3) and (1,2,−3) it gives N=421 and 301, respectively. The symmetric average 361 and the signed difference 120 determine the coefficients as 1, 1/2, 1/2. These two evaluations of the symmetric part are independent (Q³,R²)=(27,4),(343,36).

At the mirror root V=0, so the two orientations give the same numerator, 29=1+7·2². The first children give distinct norms 301=7²+7·6² and 421=13²+7·6². The occurrence of 421 here and on the [tournament repair board](../twenty_four_breadth_first_atlas_20261207/SQUARE-HINGE.md) is a numerical intersection, not a count-preserving map between those tournaments. The norm identity proves a different statement: the two children of the same primitive triangle are separated exactly by the alternating edge data V.

For arithmetic context, [Morton–Raianu](https://arxiv.org/abs/2105.07435) relate the parameter numerators to cyclotomic norms. The displayed form is the quadratic norm in Q(√−7), exhibited here directly in the edge-code coordinates.

## A precise field-with-one-element lens

The rational circle is parametrized by the projective slope line via E after ratios are taken. In its ordinary toric model the slope torus is G_m⊂P¹, with boundary 0 and ∞: it has q−1 nonzero rational slopes over F_q and two boundary points. This is the usual monoid/toric layer of the [field-with-one-element lens](https://arxiv.org/abs/math/0608179). It accounts for powers, inversion, and the two endpoints, not the extra marked slope 1 of the Pythagorean ghost. The dynamical triangle instead needs t=b/a away from the three punctures 0,−1,∞. Rotation gives t↦−(1+t)/t and cycles the three punctures. Over F_q this open chart has q−2 points. The additive relation a+b+d=0, and the distinction created by the parity change under J, therefore cannot be read from the bare multiplicative torus. The ghost is a boundary of the positive Euclid chamber, not a third toric boundary of P¹.
