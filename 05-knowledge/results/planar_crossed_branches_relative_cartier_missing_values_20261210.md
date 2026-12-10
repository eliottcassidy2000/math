# Three pinned branches need an extra register beyond ordinary Cartier

December 10, 2026. [Euler's crossed-branch comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796907675485749) gives the exact one-digit Cartier law for two identity branches, comparing with the ordinary closed-form register. The law does not extend unchanged to three branches. We give a complete obstruction in the exact, first-resonance sector and count its rank. This is a pinning problem: although the bare identity boundary itself always extends, the chosen mod-p map must also be retained.

## The relative potential test

Fix distinct lines through the origin over F_p and compatible lifted slopes modulo p². Let Δ be the product of their defining linear forms. Let h be homogeneous of degree N=pm, with p not dividing m, and suppose α=dh has both coefficients vanishing on every marked line. Then α lifts to a closed form mod p² whose two coefficients still vanish on the lifted lines **if and only if** the values of h on the marked lines can be canceled by a homogeneous Frobenius form, i.e. by an element of F_p[x^p,y^p] of degree N.

Necessity: for a closed lift β of the same homogeneous degree, write R=xβ_x+yβ_y for its radial contraction. Euler's identity for a homogeneous closed form is dR=Nβ. Since R mod p is the radial contraction of dh, it vanishes mod p. Write R=pS mod p². On each lifted line R=0, hence S mod p vanishes on the line. The derivative identity gives dS=m dh over F_p. Thus S−mh is a Frobenius form. If the lift is not homogeneous, project to its coefficient degree N−1; closure and vanishing on linear branches descend to that degree.

Sufficiency: replace h by h+F in its Frobenius class so it vanishes on all lines. Its differential still vanishes there. A local linear coordinate transverse to a given line shows that this potential is divisible by the square of that line's equation: the constant and linear transverse terms are both zero. Over F_p the lines are distinct factors, so the potential is divisible by Δ². Lift the polynomial quotient times the square of the product of lifted lines, then take its exact derivative. This works even over Z_p.

The exact form's ordinary Cartier image is zero throughout this test. The additional register is the vector of potential values modulo the image of the Frobenius forms on the marked slopes.

## First explicit failure and sharp rank

Use p=5 and the three lines x=0, x=y, x=2y. Take

    h = (1/4)x^4 y − x³ y² + x² y³.

On y=1 its derivative with respect to x is t(t−1)(t−2). The other component automatically vanishes at these roots, since the mod-5 radial contraction of dh vanishes. The potential values are (0,4,0); no affine polynomial in t^5 takes those values. Thus α=dh is a closed relative form with Cartier image zero, and it extends over every pair of the lines, but it cannot lift relative to all three mod 25.

For s distinct finite slopes and N=p, the rank of the extra register is

    max(p−1−s,0) − max(p−2s+1,0),      2≤s≤p.

Proof: the map h↦∂_t h(t,1) identifies potentials modulo homogeneous Frobenius forms with the polynomials of degree ≤p−2. Relative closed data are precisely the polynomials vanishing on the s slopes, with dimension max(p−1−s,0). The liftable subspace is the image under d of the multiples of Δ² in degree p, with dimension max(p−2s+1,0): d is injective on that subspace because no nonzero degree-p Frobenius form vanishes on two distinct marked lines. Subtracting gives the formula, independent of the slope positions.

## Formal determinant-one interpretation

In mixed coordinates (x,z) with z=Y, use the one-form (y−z) dx+(X−x) dz; closure is the determinant-one equation whenever the formal inverse from (x,z) to (x,y) exists. Our examples have no constant or linear term in their coefficients, so the inverse exists. Identity on any marked line is exactly vanishing of both coefficients there; these lines remain the same in mixed coordinates since z=y on the boundary. Thus the obstruction gives genuinely pinned determinant-one formal boundary data, not just an isolated differential computation. No polynomial Jacobian claim is made.
