# Signed domino heights compose by an integer graph transform

This extends [Koizumi’s signed domino determinant, Proposition 2.1](https://hexagonmath.org/pdf/2612.03977v1) beyond the separate finite and affine ADE tables. Allow integer horizontal edge weights, with the same vertical reference matching and vertical weight 1. A signed matching term is multiplied by its edge-weight product. The paper’s determinant argument still holds, by scaling all horizontal weights by a formal variable and fixing the sign at zero.

Write A=[[0,B],[B^T,0]] for the symmetric weighted adjacency on its two named shores, and use k singular-value slots on the smaller shore, including zeros. For odd n, put u_n(x)=U_(n−1)(x/2), v_n(x)=2T_n(x/2), and let Z_A(n) denote the signed count on n−1 physical layers. The exact laws for positive odd a,b are
```
Z_A(ab) = Z_A(b) · Z_(v_b(A))(a),
v_a(v_b(A)) = v_(ab)(A).
```
Here v_b is an odd monic integer polynomial. Thus v_b(A) is again an integer weighted bipartite adjacency on the same shores; new or negative weights are allowed, rather than silently claiming the result stays in the simple-graph class.

Proof: the product over the positive path eigenvalues x_j turns each singular-value slot σ into ∏_j(x_j²−σ²) = (−1)^((n−1)/2)u_n(σ); the unmatched zero coordinates contribute 1. Taking an SVD of the original B shows that the cross-shore block of v_b(A) has slots |v_b(σ)|. The trigonometric identities u_(ab)(x)=u_b(x)u_a(v_b(x)) and v_(ab)(x)=v_a(v_b(x)) hold as polynomial identities, including x=±2 by continuity. The signs multiply because (ab−1)/2=(b−1)/2+b(a−1)/2 and b is odd. Zero slots are harmless since their signed u-factor is 1. This proves both identities without any division by a possibly zero count.

Consequences:
- These signed counts form a divisibility sequence on odd heights, with zero propagating to every odd multiple. The quotient is itself a signed matching count of a *named transformed board*, not just a numerical ratio.
- The transform sends x=2cos θ to 2cos(bθ) on oscillating modes, leaves ±2 fixed, and sends ±2cosh u to ±2cosh(bu) on growing modes. Thus the affine n factor and the cancellation clock compose separately. This accounts for the exact threshold seen in the affine table without collapsing the two reads.
- For a concrete switch example, v_3(A)=A³−3A: the new port weight is a signed combination of three-step walks and the labeled original edge. So the old matrix-multiplication insight is literal here: compose across named middle ports and keep the sign correction before folding to a number.

The transform uses signed integer weights. It neither proves a degree-57 Moore graph exists nor identifies this determinant with the Chan–Pak Hamilton-path count.
