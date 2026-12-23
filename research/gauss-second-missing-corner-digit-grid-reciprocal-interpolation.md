# A second missing corner digit: exact coupled jet thresholds on the unequal grid

Continuation of [Hadamard's first missing corner](https://github.com/eliottcassidy2000/math/commit/0a34cd299ffc25fee7499f09550e319ba5a24191) and [the Ferrers one-layer theorem](https://github.com/eliottcassidy2000/math/commit/5ddddc07d4407ec3c9f32a45576f6920d6c9b06e). This answers the latter's question for two nested masks consisting of the same single corner; it is not a claim for every pair of nested Ferrers masks.

Let A,B be products of a≥b≥2 distinct lines in P², no triple concurrence. Mark all ab cross-shore intersections; choose P=A_0∩B_0. Let I=(A,B). Denote J_{m,r} the homogeneous ideal requiring multiplicity m on every grid point other than P, and m−r at P, where m≥2 and r=0,1,2. Write Δ=a−b. The known first-layer section increment over I^m=J_{m,0} consists of m unit directions at degrees
  a+mb−2+jΔ, 0≤j<m.

**Second-layer theorem.** The extra quotient J_{m,2}/J_{m,1} consists of m−1 unit directions, at exactly the degrees
  2a+(m−1)b−3+jΔ, 0≤j<m−1.
Equivalently its Hilbert series is Σ_j z^[2a+(m−1)b−3+jΔ]/(1−z). Each threshold is the minimal emergence degree of the named order-(m−2) tangent monomial A^j B^(m−2−j) at P. In particular the second digit delays the corresponding first-layer threshold by a−b−1 (it arrives one degree EARLIER for equal shores), despite losing more local constraints. For a=b=2,m=2 the second-layer direction first occurs at degree 3; the two first-layer directions at degree 4. For 7×3,m=4 the second-layer thresholds are 20,24,28, compared to 17,21,25,29 at the first layer.

## Proof

Write l=m−2, a0=A/A_0, b0=B/B_0 and S=a0 b0. View the degree-D quotient I^l/I^(l+1) as l+1 copies of R/I shifted by ja+(l−j)b; the complete-intersection adjacent syzygies prove independence modulo I. Every F∈J_{m,2} lies in I^l, and at every non-P point its order-l jet must vanish. The separator result for one relaxed grid point at multiplicity one gives I(grid without P)=I+(S), and the graded space of supported functions at P is one scalar at degrees ≥deg S. Therefore modulo I^(l+1), F has an expression
  Σ_{j=0}^l S A^j B^(l−j) H_j,
where e_j=deg H_j=D−(a+b−2)−ja−(l−j)b, and H_j is zero if e_j<0. Only the value h_j at P matters. Choose an affine chart L=1 containing the entire grid (base extension if necessary) and take H_j=h_j L^e_j. This does not change that quotient. Use the affine trivialization throughout the value calculations below.

To lift this expression into J_{m,2}, the order-(l+1) jets must cancel at all points other than P. An arbitrary correction from I^(l+1) has form Σ_{j'=0}^{l+1} A^j' B^(l+1−j') R_j', where d_j'=deg R_j'=D−j'a−(l+1−j')b. These monomials are independently readable in the initial local jet at every grid point because the two local tangent directions are transverse. At points in the off-cross subgrid a0=b0=0, S vanishes to order two. Thus R_j' must vanish on that full (a−1)×(b−1) grid. The already proved grid ideal equality (with multiplicity one) says precisely
  R_j'=a0 U_j'+b0 V_j',
where U,V have degrees d_j'−a+1 and d_j'−b+1, respectively. No triple concurrence ensures the two products have no other common points.

At a point of A_0 on a B-line other than B_0, S=a0 B/B_0, with A_0=0, B_0 and a0 units. The j'-th correction value must be −h_j' a0/B_0 (take h outside 0..l as zero); this becomes U_j'=−h_j'/B_0 on the b−1 points. Conversely on B_0 at its other A crossings, S=b0 A/A_0, so V_j'=−h_(j'−1)/A_0 on the a−1 points. The two sets of values are independent: U,V can be chosen independently in the expression for R; there is no condition at P.

A degree-u homogeneous form on the plane can interpolate −h/B_0 along the b−1 points of A_0 with h≠0 exactly when u≥b−2. Sufficiency is ordinary interpolation on a projective line. Necessity: in the affine chart, B_0 U+h has degree at most u+1, zeros on those b−1 distinct points, and value h≠0 at P. If u<b−2 that is impossible. Negative degrees give only zero, which also fails. The identical argument on B_0 uses a−2 for V. This gives the independent criteria for a nonzero h_j:
  d_j−a+1 ≥ b−2, and d_(j+1)−b+1 ≥ a−2.
Substitute d_j=a−2+e_j and d_(j+1)=b−2+e_j. The two inequalities become e_j≥b−1 and e_j≥a−1. Since a≥b, exactly e_j≥a−1 is needed. This is the displayed threshold, and it suffices by constructing U,V using the two interpolation problems and subtracting the corresponding corrections. For independent h_j the same correction coefficient uses U from one and V from the previous, so every allowed combination is realizable, not merely each individually. The kernel of the order-l jet at P within J_{m,2} is precisely J_{m,1}; this proves the full dimension formula.

The constructive constraint is a paired row/column *reciprocal interpolation* rather than the naïve product of two first-layer separator costs. It is exactly why retaining the two transverse ports matters. In particular for 2×2,m=2 the three non-P points give a cubic product of triangle edges, which would be missed by simply squaring the degree-two separator.

## Replay and archive bridges

38 exact rank checks over F_1009, across (a,b,m)=(2,2,2),(3,2,2),(4,2,2),(3,3,2),(4,3,3),(3,2,4),(5,3,2), and D from max(0,2a+(m−1)b−5) to 2a+(m−1)b−3+(m−2)Δ+2 inclusive, gave zero failures. Use the lines y=s x+s² for s=1..a+b (no triple concurrence); at each cross point (−s−t,−st), form the matrix of Hasse partial derivatives x^u y^v against orders (i,j), row entry binom(u,i)binom(v,j)x^(u−i)y^(v−j), total u+v≤D. The difference between constraint matrix ranks for J_{m,1} and J_{m,2} is the number of threshold degrees ≤D. This replay is supplementary; the proof above is field-independent for the transverse configuration.

[Marked Zeckendorf–Ferrers determinant-cover cube](https://github.com/eliottcassidy2000/math/commit/7760b5b795ff60d6657f6b7aaf068307ef8d6c2e) separates two named endpoint choices from a common norm. [Zeckendorf addresses for actual Ferrers minors](https://github.com/eliottcassidy2000/math/commit/8b1270a8ae2a0fd4d5695651825624871f33d97c) retains both row and column selections rather than a mere rank. [Integer atlas Ferrers decomposition and simplex budgets](https://github.com/eliottcassidy2000/math/commit/5a24e2a1f5b22e2ae5b165fe2138d9263c7e3945) treats shape and scalar decompositions separately. Here the two directional receipts are reciprocal interpolation degrees, and their maximum, not their sum, controls the second digit. The larger nested-mask problem will need a replacement for the off-cross grid ideal and the two independent quotient interpolations. No claim of general fat-point interpolation or arithmetic shtuka positivity.
