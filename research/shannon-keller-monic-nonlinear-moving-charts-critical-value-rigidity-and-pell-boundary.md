# Nonlinear monic moving Keller charts with unit-trivial critical components are classified

2026-12-22. Extend [Neményi's moving affine chart and finite-pole budget](https://github.com/eliottcassidy2000/math/blob/fcdd1b5ce910d002888f459ad40e83c632bb575d/research/nemenyi-keller-moving-affine-chart-finite-pole-budget-classification.md) in a different direction: arbitrary nonlinear monic y-charts, controlling the actual critical curves instead of an inverse coordinate.

Work over C. Let G∈C[x,y] be monic in y (constant nonzero leading coefficient is equivalent), positive y-degree d, A∈C[x] nonzero, B∈C[x], and H∈C[z] nonconstant. Put P=B+A H(G). Assume every irreducible component of G_y=0 has only constant units on its affine normalization. In particular this holds if each component's smooth projective normalization has just one point at infinity. It holds when G_y splits into polynomial linear factors, for arbitrary degrees and arbitrary polynomial movements of those roots.

**Theorem.** A polynomial Keller mate Q with {P,Q}=1 exists precisely as follows:
- if H is nonlinear, G(x,y)=G0(y+g(x)) for a fixed polynomial G0 and polynomial g, A is constant and B is linear;
- if H is linear and d>=2, G(x,y)=G0(y+g(x))+D(x), A is constant and B+A H'(z)D(x) is linear;
- if H is linear and d=1, A must be constant and there is no constraint on the remaining x-polynomial (the usual triangular case).

The conclusion for unit-trivial components applies to a broad moving nonlinear family, but not arbitrary planar Keller coordinates or arbitrary G with multiple infinity places.

## 1. A new critical-value rigidity lemma

Let Phi(x,y) be monic of y-degree n>=2. Suppose all its critical value differences, evaluated on any two roots of Phi_y in an algebraic closure of C(x), have growth at infinity at most O(x), in the sense of pole order / ramification index. Then
    Phi(x,y) = J0(y+g(x)) + D0(x)
for a fixed monic J0 and polynomials g,D0.

Proof: translate y by the y^(n-1) coefficient divided by n so the polynomial is centered. Work in a Puiseux field at infinity containing all n-1 derivative roots, counted with multiplicity. If a centered derivative root has positive growth exponent, let h be the largest such exponent. It is rational with denominator at most n-1 (the ramification index in its own degree<=n-1 extension), so h>=1/(n-1) and nh>1. Scale y=x^h z. The monic polynomial
    x^(-nh)[Phi(x,x^h z)-Phi(x,0)]
has a coefficientwise limit L(z): its derivative is n times the product of the scaled derivative roots, whose limits c_i exist. L is centered and monic, and not every c_i is zero by choice of h. But its critical value differences L(c_i)-L(c_j) are the limits of the original critical value differences divided by x^(nh), hence are all zero. If the distinct critical roots of L have multiplicities m_i in L', then L minus their common value has multiplicity at least m_i+1 at each. Their sum is (n-1)+number_of_distinct_critical_roots<=n, so only one distinct root is possible. Centering forces that root to be zero, contradiction. Thus all centered derivative roots are bounded at infinity. Their elementary symmetric polynomials are polynomials in x bounded at infinity, hence constants. Integrate with respect to y to obtain the assertion. The scaling uses actual algebraic branch valuations, not a generic-root distribution.

## 2. Apply to the Keller foliation

Set Phi=H(G), normalized by its constant leading coefficient. On an irreducible component of G_y=0, the Jacobian equation reduces to P_x Q_y=1; after passing to the normalization both factors remain regular units. Our hypothesis forces P_x to be a nonzero constant on each component. Along its generic branch y(x), dP/dx=P_x because P_y=0. Thus the critical value of P is affine in x on every branch from G_y, including ramified algebraic branches (the constant field of a finite extension of C(x) is C).

The other critical branches of Phi come from H'(G)=0. For each root c of H', the fiber G=c exists over every x by monicity. There P_x=B'+A'H(c) must never vanish, so it is a nonzero constant; consequently B+A H(c) is affine in x. This handles these branches without any assumption on their own infinity places.

Therefore every critical value of P over C(x) is affine. The difference of any two critical values of Phi is the difference of those affines divided by A, up to the fixed normalization of H. It has growth <=1 at infinity. The preceding lemma gives H(G)=J0(y+g(x))+D0(x). Differentiate in x and y:
    H'(G)(G_x-g'G_y)=D0'(x).
If H nonlinear, H'(G) has positive y-degree and cannot divide a nonzero x-only polynomial. Hence D0'=0, G_x=g'G_y, and G=G0(y+g(x)). If H linear, the same equation yields G=G0(y+g(x))+D(x). In either case the chart change y+g(x) is a triangular polynomial automorphism, reducing P to Neményi's completely separated constant-chart theorem. For the reduced nonlinear function of y, A constant and the remaining x-only term linear are necessary and sufficient. For a linear y term the coefficient must be a nonzero constant, and the x-only term is arbitrary. Explicit mates are the corresponding translated y coordinate divided by the linear x slope in the nonlinear cases, or a constant multiple of -x in the linear case.

Thus the nonlinearly moving chart itself has been forced to be a fixed polynomial in a triangular coordinate; no degree guess about Q is required.

## 3. The cubic critical curve gives a Pell boundary rather than the same argument

For H(z)=z and G=y³+a(x)y+b(x), put U=B+A b and E=(2/3)A'a+A a'. On 3y²+a=0,
    P_x = U'+E y.
Any Keller mate requires its inverse in C[x,y]/(3y²+a), so taking the determinant norm over C[x] gives the necessary equation
    U'^2+(a/3)E² = nonzero constant.
For a nonconstant a of odd degree, the irreducible quadratic critical curve has one point at infinity (after normalization), so the preceding theorem excludes a mate. For square a, the components are polynomial sections, also excluded unless a constant. The even-degree nonsquare regime can support nonconstant units: this is a precise polynomial Pell boundary, not a sufficient mate condition.

Example:
    P=y³+3(x²−1)y+i(2x³−3x).
Here U'=3i(2x²−1), E=6x, and U'^2+(a/3)E²=-9. It is smooth: at every P_y=0 the two branch values of P_x have product -9, and elsewhere P_y≠0. Its leading cubic is (y+i x)^2(y−2i x), not a proper power. If a polynomial Q had bracket one, its highest homogeneous term Q_m would have zero bracket with P_3; Euler's homogeneous identities imply Q_m^3 is a scalar multiple of P_3^m. The simple factor y−2ix then forces 3|m and Q_m is a scalar multiple of P_3^(m/3). Subtract that scalar times P^(m/3) to lower the degree without changing the bracket; repeat until constant, contradiction. So the Pell unit condition alone is strictly weaker than possessing a mate. This example does not depend on any general low-degree Jacobian classification.

## Three fresh archive connections
- [August cubic multiple-infinity unit-ideal obstruction THM3965](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/01-canon/theorems/THM-3965-unit-ideal-two-parameter-cubic-multiple-infinity-places.md): multiple normalized places can survive even a unit-ideal condition. The critical-curve unit gate here explicitly separates single-place from possible Pell units.
- [Dyadic Pell boundary blow-up](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/05-knowledge/results/pell_norm_dyadic_boundary_blowup_and_resultant_budget_20261210.md): a root invisible on an affine chart becomes visible at the projective boundary. Our centered critical-root scaling also retains the actual leading branch at infinity; the cubic norm exhibits the Pell boundary directly.
- [August two-term critical-value collision wall THM4143](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/01-canon/theorems/THM-4143-two-term-collision-wall-critical-boundary-monodromy-exclusion.md): the actual critical-value packet is stronger than a single critical-point count. Here a limiting packet with one value forces the entire centered derivative root geometry to collapse by degree, without a monodromy lookup.

The open next step is controlling units on multi-place critical components, especially the nonconstant polynomial Pell solutions. The present result supplies a proved nonlinear moving-chart class, not an assertion about arbitrary JC(2).
