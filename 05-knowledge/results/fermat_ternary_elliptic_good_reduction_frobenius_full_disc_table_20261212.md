# Exact good-reduction and Frobenius table over Q₃ for the j-readout discs

Proved December 12, 2026. This extends the [pointed twisted j-disc](fermat_semilinear_cross_ratio_elliptic_j_exact_image_and_two_torsion_20261212.md) and Euclid's unpointed cubic residue branches. Euclid independently found the ordinary j-disc by the oriented trace. The additions here are the actual good-reduction models, traces, and an exact obstruction to good reduction in the other supersingular chambers, independent of the marking. This is not a theorem identifying any of these models with absolute shtukas.

## The unpointed ordinary branch reads j without any extra digits

Over F_3 the twisted condition is t³(1−t)=1. Besides t=2, its roots form one cubic orbit with polynomial C=t³+t²−t+1 (irreducible: no root in F_3). For such a root, j(t)=1: modulo 3 the numerator after dividing by 256 is (t+1)^6, and subtracting the denominator t²(t−1)² factors as

    [(t³+1)−t(t−1)] [(t³+1)+t(t−1)],

with the second factor C. The derivative of j there is j(t)(−2/t−2/(t−1)), nonzero because t≠2. Thus for every rational J≡1 mod 3, Hensel uniquely solves j(t)=J in each of the three prescribed cubic residue disks over the unramified cubic. The arithmetic Frobenius and g(t)=1/(1−t) carry one disk to the same next disk and preserve j; uniqueness makes them equal on the lift. Hence modulo 3^a the unmarked twisted ordinary branch is exactly j≡1 mod 3, with a digits of j necessary and sufficient to recover the orbit at depth a (for a≥2). This is separate from the pointed branch, which has a five-digit surcharge.

## Good models on both unit j-discs

For every 3-adic unit J take the good integral Weierstrass model

    y²=x³+x²+b,     J=−256/[b(4+27b)].

Indeed c4=16 and Δ=−16b(4+27b). The equation b(4+27b)=−256/J has one unit lift with b≡−1/J mod 3, because its derivative is 4 mod 3. Direct counts on F_3 give:
- J≡1: b≡2, point count 3, trace +1 (unramified quadratic twist: trace −1). The 2-division cubic is irreducible; Frobenius cycles all three nonzero points.
- J≡2: b≡1, point count 6, trace −2 (unramified quadratic twist: trace +2). The 2-division cubic has one root and one irreducible quadratic; Frobenius is a transposition.

For the counts, the three values of x³+x²+b are (2,1,2) for b=2 and (1,0,1) for b=1. Both cases are ordinary. At these nonexceptional j values, any two geometric models over Q_3 differ by a quadratic twist (geometric automorphism group ±1), so the Galois action on 2-torsion is independent of the twist. The two good-reduction traces in each row come from the ordinary model and its unramified quadratic twist; ramified twisting cannot furnish another good trace because it changes the inertia action on any odd-prime Tate module away from 3.

## All possible good reduction with nonunit j

A good integral model at 3 can be completed in y because 2 is a unit. If its j reduces to 0 then c4≡a2² mod 3, so its x² coefficient a2 is divisible by 3. Translating x by a2/3 gives a short integral model y²=x³+A x+B with unit discriminant. Necessarily A is a unit (otherwise −16(4A³+27B²) would be nonunit). The formulas give

    v_3(j)=3,
    Y=(j−1728)/3^6 = −64 B²/(4A³+27B²).

In particular Y is zero or has nonnegative even valuation. Conversely every J=1728+3^6Y of this form has a good model. For nonzero Y choose A=±1 whose residue is minus the residue of the leading unit of Y. Then

    B² = −4 A³ Y/(64+27Y)

is a square in Z_3 by the even valuation and unit-square criterion; it gives a unit discriminant. If Y=0 take B=0, A=±1. Thus for any j of nonunit or negative valuation, good reduction is possible precisely on this specified subset; negative valuation is already excluded by j=c4³/Δ for good models. In particular j=0 and nonzero Y of odd valuation have no good model over Q_3. This necessity applies to every twist, not only to the displayed short models.

The exact good supersingular Frobenius alternatives (J≠1728) are:
- Y unit ≡1: A=−1 and B≠0 mod 3. The values x³−x+B are all B, so the two good twists have traces ±3. Their 2-torsion still has the same unramified cubic Frobenius 3-cycle as in the ordinary J≡1 disc.
- Y unit ≡2: A=+1 and B≠0. The map x→x³+x=2x on F_3 is a permutation; there are 4 points, trace 0, and exactly one rational nonzero point of order 2.
- v_3(Y)>0 even: B≡0. The trace is 0. For leading unit Y≡1 after stripping its valuation, A=−1 and all three nonzero points of order 2 are rational; for leading unit ≡2, A=+1 and the action is a transposition.

For each explicit model the nonzero 2-torsion over an algebraic closure comes from the roots of the separable reduced cubic, which lift uniquely over unramified extensions. At j=1728 the displayed A choices give trace zero and both 2-torsion types, so j by itself does not fix that marking at this exceptional automorphism value. This gives an exact separation: the ordinary and pointed supersingular cubic discs have the same marked three-point Frobenius permutation, but their actual good elliptic Frobenius traces are ±1 and ±3 respectively.
