# Exact rank-four uniformly equianharmonic capacity: Z = 5, Z₂ = 8, F₂ = 9

**Theorem.** For plane rank four with every four-card cross-ratio annihilated by f(x)=x²−x+1, the integral maximum is five shores; the dyadic integral maximum is eight. The binary maximum nine is the independently verified peer theorem [A9 uniform bank](https://github.com/eliottcassidy2000/math/commit/a607fdde0bc58cc1e90497cf76b114721e38b346). Thus the three capacities genuinely differ, even though all pairwise complements are exact. This is a uniform-card problem, not unrestricted completion.

## 1. All card relations reduce to one Clifford simplex

Normalize the three shores 0,∞,I. For each other graph operator A_i require A_i²=A_i−I and, for distinct i,j,

    A_iA_j+A_jA_i=A_i+A_j−I.

These are necessary from the cards containing the two axes and I or two additional graphs, using X+X⁻¹=I for an equianharmonic cross-ratio. They are sufficient for the entire bank, not just these cards. Every difference D=A_i−A_j squares to −I; for three operators X=A_j−A_i,Y=A_k−A_i, (X−Y)²=−I yields XY+YX=−I. Hence X⁻¹Y+Y⁻¹X=I, showing every quartet with ∞ is equianharmonic. A quartet without ∞ can first send one of its names to ∞ by translation and inversion. If that name is 0 then A_i⁻¹=I−A_i; if I then (A_i−I)⁻¹=−A_i; if A_i then (A_j−A_i)⁻¹=−(A_j−A_i), while 0 and I transform to affine expressions in A_i. More uniformly after translating the chosen name to zero, each other finite difference is invertible and the new cross-ratio of any three finite names is an anharmonic transform of a ratio of differences. For explicit verification, if Y_j=(A_j−A_i)⁻¹ for three additional names, their pairwise differences are A_i−A_j−(A_i−A_k)=A_k−A_j (up to sign), hence square −I and satisfy the triple calculation. If one name is 0 or I, inverses are ±A_i or I−A_i, so the new differences again have square −I except possibly against the transformed original ∞=0, which is absent from a quartet without ∞. The same triple calculation then applies. This verifies all possible cards.

## 2. The first two marks give the Hurwitz order

By [global and dyadic freeness](https://github.com/eliottcassidy2000/math/commit/5bf3d52903f8921340bfa2f967394a53e2845d91), any rank-four bank with at least five shores is equivalent to the axes, I and left multiplication by

    A=(1+i+j+k)/2, B=(1+i+j−k)/2

on H or H₂=H⊗Z₂. Over Q or Q₂, endomorphisms commuting with both are right quaternion multiplications.

Write r=2A−I=L_(i+j+k), s=2B−I=L_(i+j−k), and K=(rs−sr)/2=L_(2(j−i)). Here r²=s²=−3I, rs+sr=−2I and K²=−8I. If C is a new mark and t=2C−I, then t²=−3I, rt+tr=st+ts=−2I. Subtract (r+s)/4; the remainder anticommutes with r,s and is therefore K times something in their common commutant. Squaring yields exactly

    t(z)=(r+s+K R_z)/4,    z²=5,

where R_z is right multiplication by z. Equivalently

    C(z)x=[(2+i+j)x+(j−i)x z]/4.

For two such extra marks their anti-commutator condition is exactly zw+wz=2. (Right multiplication reverses order, which does not affect the symmetric expression.)

Over Q the Hamilton quaternion norm is positive: a nonscalar quaternion with real scalar square 5 must have zero real part, but then its square is nonpositive. A scalar rational cannot square to 5. Hence no sixth rational or integral shore at rank four. Five exist by the Hurwitz pair.

Over Q₂, 5 is nonsquare; each z is therefore pure imaginary. The symmetric Gram matrix on any l of them (the bilinear pairing half the anticommutator) has diagonal 5 and off-diagonal 1: 4I_l+J_l. It is nonsingular in characteristic zero, so l≤3 in the three-dimensional pure quaternion space. This bounds the dyadic bank by 5+3=8.

## 3. Eight shores actually lift dyadically

Choose η,β,γ∈Z₂ with

    η²=−5/3, η≡1 mod4;
    β²=−3/5;
    γ²=−7.

All three right sides are odd units congruent to 1 mod8, hence squares in Z₂ (the elementary 2-adic square criterion from iterative lifting; choose the sign of η for its residue mod4). Define

    z=η(i+j+k),
    w=z/5+2β(i−j),
    v=(z+w+γ(zw−wz)/2)/6.

Direct calculation in the quaternion algebra gives z²=w²=v²=5 and zw+wz=zv+vz=wv+vw=2. In particular (zw−wz)/2 squares to −24 and anticommutes with both z,w, so the last square is (12+(-7)(-24))/36=5.

To check integral C(z), use the Hurwitz basis 1,A,B,j. For η≡1 mod4 the four coefficient columns of the numerator (2+i+j)x+(j−i)xz reduce modulo4 to the columns at η=1:

    (0,0,4,0), (-4,4,4,-4), (0,0,4,0), (0,0,0,0).

All are divisible by 4.

For any other z' among w,v, N(z'−z)=−8, so C(z')−C(z) sends H₂ into H₂. Indeed its value at x is (j−i)x(z'−z)/4 with norm valuation 1+v₂(N(x))+3−4≥0. The elementary fact used here is H₂={x∈D₂:N(x)∈Z₂}. To see it directly in quaternion coordinates, clear a minimal power 2^h with h>0. The resulting four coordinates are integers with at least one odd; the valuation of their sum of squares is 0 for one/three odd, 1 for two odd, and exactly 2 for all four odd (mod8). Nonnegative norm valuation therefore forces h=1 and all four numerators odd, precisely an allowed half-integral quaternion. Conversely integral and all-half-integral coordinates have integral norm. This also ensures H₂ is closed under the displayed products.

It follows that C(z),C(w),C(v) are integral dyadic endomorphisms. All the Clifford relations hold exactly, thus all card conditions and complements hold. This gives eight shores, achieving the upper bound. Their reductions supply an eight-shore subset of the uniform nine-clock, but that ninth binary shore cannot lift this exact deck even over Q₂. In particular the binary 9-bank does not fail merely from a mod-four obstacle: one can lift eight shores to every precision, while global rational rank four already stops at five.

## 4. Historical mechanisms

* [Quaternion midpoint ramification parity](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/quaternion_midpoint_descent_ramification_parity_20261210.md): the ramified norm controls whether lattice transport clears a denominator. Here the norm valuation exactly clears the denominator 4 of the extra marks, despite no corresponding global rational mark.
* [Tournament Clifford magic hierarchy](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/hypotheses/HYP-2707-tournament-clifford-magic-hierarchy.md): anticommuting directions become a bounded shared algebra. Here the Gram matrix 4I+J has exact independence, and the pure quaternion space imposes a sharp rank-three cutoff.
* [Quaternion products full displacement](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/absolute_shtuka_quaternion_products_full_displacement_20261210.md): actual noncommutative products preserve marked displacement; here the symmetrized product condition fixes all five-card compatibility rather than a scalar phase.
* The peer nine-clock [A9/1440 dictionary](https://github.com/eliottcassidy2000/math/commit/a607fdde0bc58cc1e90497cf76b114721e38b346) provides the binary endpoint. The independent all-precision Hurwitz result confirms the five-card base is free, so the dyadic eight-shore upper bound is exhaustive.

The field of rational quaternions is division at the real place but admits the required nonscalar square root of 5 at the dyadic place. This is a concrete global vs local gluing obstruction, not an absolute-shtuka existence claim.
