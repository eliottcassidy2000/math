# Distinct Pollock targets through the power 1/11 by phase-lattice strips

Use the quarter-pair family with A=16, B=9 and a fixed dyadic layer s∈{3,5,6}, as in the [marked-height asymptotic](https://github.com/eliottcassidy2000/math/commit/f697c77a36b1a777329964449fe62f0649e808a0). Let Y=X^η. For every fixed 0<η<1/11, the number of **distinct scalar targets** arising from M≤X and h≤Y equals the marked-pair count to leading order. This applies both with and without multiples of 3. In terms of the first phase moment constant C_s of the chosen slice, the asymptotic is

    6 C_s 2^(s−2) (4/25)^(1/6) (XY)^(1/6).

The targets are 5F(M)+16M+9 and are strictly increasing in the positive integer height M. Thus it suffices to forget the mean-drop label h without changing the main term. The bound below uses the residue phases on *both* planes, rather than just rational spacing after erasing those phases.

## A thin lattice strip on each phase pair

In a height shell M∈[T,2T], put L_h=(Th)^(1/6) and x_h=|z_h−5h/6| on the branch realizing the height on drop h. Uniformly when T is much larger than Y⁵, the sextic expansion gives

    x_h=(4hM/25)^(1/6)+O(h²/L_h).

Indeed the centered sextic has no degree-five term, and its first correction at |w| comparable to L_h is O(h²L_h⁴) in the numerator. The radius must be comparable to L_h and far larger than h, since the height at any radius O(h) is O(h⁵). This proves the displayed estimate by the mean value theorem.

Fix h<g, choose a sign branch on each plane, and choose one admissible phase per plane. In absolute centered coordinates their parameters can be written x_h=a_h+d_h n, x_g=a_g+d_g m, with integers n,m and periods d_h=8h/2^s, d_g=8g/2^s. At a common height let γ=(h/g)^(1/6). The collision lies in

    |x_h−γ x_g| ≪ h²/L_h + γg²/L_g  ≪ T^(−1/6) h^(1/6) g^(5/3).

In the integer coordinates (m,n), the length of the m interval is O(T^(1/6)g^(−5/6)), and the transverse width of the affine strip, in the coordinate n−γd_g m/d_h, is O(T^(−1/6)g^(5/3)h^(−5/6)). Their product is O((g/h)^(5/6)). This is the bound obtained by using the moduli of both phase coordinates.

Partition the m interval into O(1+(g/h)^(5/6)) pieces so that each resulting parallelogram has area less than 1/2; the shear defining the width has determinant one. Any three noncollinear integer lattice points span a triangle of area at least 1/2. Hence on each piece all collision points are collinear.

## No collision line is an identity

A line with constant m or constant n has at most six collision points since the other variable satisfies a nonconstant sextic. Any remaining line gives, in the two signed centered coordinates, an affine relation w_h=a w_g+b with a≠0. For an identity of the two height polynomials, leading terms force a^6=h/g. The absent degree-five terms then force b=0. The quartic coefficient of M_h is −10P_h/(4h), where P_h=64+5h²/12, so matching this next term would require

    P_h/h^(1/3)=P_g/g^(1/3).

But h↦64h^(−1/3)+(5/12)h^(5/3) is strictly increasing for h≥8 (its derivative is (25h²−768)/(36h^(4/3))). No identity is possible. Every line therefore supplies at most six lattice points, and each phase pair contributes O(1+(g/h)^(5/6)) collisions, including all four branch combinations up to an absolute factor.

## Removing the mark

The census gives R(h)≪_ε h^ε. Summing over the phase pairs and over h<g≤Y bounds the number of cross-drop collisions per shell by O_ε(Y^(2+ε)), since Σ_(h≤g) h^(−5/6)≪g^(1/6). Multiplicities do not cause an extra factor: if a height occurs at k distinct drops, the loss in erasing labels is k−1≤binom(k,2).

Choose κ with 5η<κ<1. The marked-height asymptotic applied at cutoff X^κ already bounds the whole lower portion by O((X^κY)^(1/6)), negligible against the main term. On X^κ≤M≤X, sum the collision bound over O(log X) height shells. The result remains lower order for η<1/11, since 2η<(1+η)/6. This proves the asymptotic after erasing h on the full height range, with the same constant as before. No conclusion is made about all Pollock representations or the endpoint η=1/11.
