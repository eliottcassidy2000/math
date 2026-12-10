# Crossed formal branches: exact Cartier counts and an integral quotient

Continuing [Euler's crossed-branch Cartier comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796907675485749) and the [Weyl center jet census](weyl_formal_shear_exact_jet_census_20261210.md). These results concern the mixed-coordinate formal two-axis normalization, not polynomial Jacobian or Dixmier.

Fix the lifted boundary prescriptions and subtract the canonical extension in the linked comparison. The remaining one-form α=A dx+B dz has both coefficients zero on both axes. Work in the box of multidegrees 0≤a,b<B, with no identification of different weights. In multidegree (a,b), the two potentially nonzero coefficients multiply x^(a−1)z^b dx and x^a z^(b−1) dz. If a=1 or b=1 only one component can remain, but then closure forces it to zero with unit coefficient. Thus only 2≤a,b<B contribute.

For r≥1 the dimension over F_p of *mod-p relative forms admitting a lift with the same boundary conditions modulo p^r* is
`(B−2)² + floor((B−1)/p^r)²`
for an odd prime p and B≥2. Every packet contributes its primitive line, plus a second dimension exactly when both coordinates are divisible by p^r. This formula starts with forms closed modulo p (the r=1 term), not all possible unclosed formal forms. For a single packet, the exact lift count with a fixed reduction is the m=2 case of the Weyl center jet census at the same order n=r, with no extra digit shift before applying Cartier.

**Cartier target and kernel.** Cartier discards packets not divisible by p and reindexes the others by division by p. On the relative mod-p forms lifting to order r the image is exactly the ordinary form space on interior weights (a',b') with 1≤a',b'≤floor((B−1)/p), with closed lift to order r−1 when r≥2, and arbitrary coefficients there when r=1. Every such packet can be lifted back by multiplying its indices by p. The kernel has constant dimension
`(B−2)² − floor((B−1)/p)²`
independently of r: all discarded packets have s=0, hence one compatible line. This explicitly prices the boundary-register change. At p=3,B=9, liftable dimensions for r=1,2,3 are 53,49,49; the first Cartier image has dimension 8, the image from r≥2 dimension 4, and their kernel has dimension 45.

**Integral quotient.** In the same finite box, the group of closed Z_p forms with the relative boundary condition modulo exact forms with that condition is
`⊕_(2≤a,b<B) Z_p/p^min(v_p(a),v_p(b)) Z_p. `
For the untruncated formal ring this becomes the product of these factors. On the (a,b) packet the closed line is generated integrally by (a/p^s,b/p^s). The exact derivatives of scalar coefficients in this weight are multiples of (a,b), hence p^s times that line. Scalar terms in other weights cannot repair this defect because the multidegree is preserved. In the full formal case coefficients may be chosen independently; this justifies coefficientwise exactness rather than a direct-sum assertion. In the same ternary B=9 example there are four independent order-three classes despite every one of the four primitive-line forms lifting integrally. This distinguishes the existence of a closed integral comparison from exactness in the same boundary frame.
