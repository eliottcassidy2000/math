# Two unequal octahedral orbits give a 48-point spherical 9-design

The AIRR [7-design paper](https://airr.science/papers/ARR-2026-6MTXX8RVF581WV7R/) claims the unrestricted lower bound 24 via rank-20 projection, local three-point determinants and a near-antipodal certificate at N=23. The working-paper record and its scope were read; the real inequalities and geometry are not independently audited. The classical 24-point existence is known from [Hardin–Sloane](https://arxiv.org/abs/math/0207211). The following independent construction from the geometry pass concerns cube-rotation orbits.

Let p=x²+y²+z²=1, P=x²y²+x²z²+y²z², R=x²y²z². Invariants of the proper octahedral group with all exponents even are symmetric polynomials in the squares. The odd-exponent part is xyz times an alternating polynomial in the squares, first nonzero degree nine:
J=xyz(x²−y²)(y²−z²)(z²−x²).
Indeed proper sign flips require the exponents to have common parity, and a permutation of coordinates contributes its sign on the odd-exponent monomials.

For uniform sphere averages, the needed moments through seven are E(P)=1/5 and E(R)=1/105 from standard even sphere moments. Thus a single generic octahedral orbit of 24 points realizes them by taking its squares as the roots of t³−t²+t/5−1/105. Its degree-eight defect is E(P²)−(1/5)²=1/21−1/25=4/525. Reversing the chirality changes J but cannot repair this even defect.

For a degree-nine design using two equally weighted 24-point orbits choose
P_±=1/5±2/sqrt(525),
R_-=u, R_+=2/105−u.
Then all even invariants through degree eight (1,P,R,P²) have their required moments. To cancel J, choose opposite signs and match their squared magnitudes R D(P,R), where the cubic discriminant is
D(P,R)=P²−4P³+(18P−4)R−27R².

An exact intermediate-value bracket: P_-∈(112712/10^6,112713/10^6), P_+∈(287287/10^6,287288/10^6) by squaring the endpoints for δ. At u=1/10000, R_-D_- lies between 6.778·10^-7 and 6.780·10^-7, while R_+D_+ is between 3.538·10^-6 and 3.575·10^-6. At u=1/2000 the minus quantity is in (2.9919·10^-6,2.9922·10^-6), the plus in (2.285·10^-6,2.321·10^-6). These brackets follow by substituting the rational P endpoints (interval arithmetic in the displayed cubic discriminant). Both discriminants are positive throughout the interval since they are concave quadratics in u and their endpoints are positive. The intermediate value theorem produces equal magnitudes. Both cubics have three distinct real roots, all positive: if two were negative, their positive third root from sum=1 would force the sum of pair products negative. The two generic orbits are distinct because P differs. Choose chirality signs to cancel J, whose spherical mean is zero. Averaging any polynomial under rotations reduces to the listed invariants, so the 48 distinct points are an exact degree-nine equal-weight design.

This proves that two generic rotation orbits suffice and one does not (in that family); it does not establish the unrestricted minimum for 8 or 9 designs. The two orbit parameters are unequal, not just a reflected pair of the same snub-cube. It illustrates the need for both an even variance read and an oriented sign read, similar to the [cross-polytope square-incidence carrier](shannon-cross-polytope-40-contact-square-incidence-hamming.md) and [four-node phase Gram constraint](shannon-helson-four-tournament-unit-phase-gram-exact-threshold.md).