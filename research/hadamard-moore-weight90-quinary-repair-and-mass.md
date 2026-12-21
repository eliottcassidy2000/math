# The weight-90 Moore shadow has quinary lift costs

Condition on a degree-57 Moore graph and on Lagrange's [weight-90 equality diagram](./lagrange-moore-odd-support-90-leaf-budget-equality.md), neither asserted to exist. Normalize its marked vector s to opposite unit values on two 45-site shores. Each shore induces cycles. Outside sites see no marks, one opposite pair (one site for each cross pair), or five same-shore marks (ten such slots per mark). Let t be the signed indicator of the 180 pure exterior sites.

## The fixed two-rail plane

The adjacency equations give As=2s+5t and At=10s−3t by A²=56I−A+J. The primitive eigenvectors in the marked plane are 2s+t and s−t. They are orthogonal because ||t||²=2||s||², and their sum is 3s; the plane splits with index three, not five. Neither one reduces to s up to scalar mod five, so ambient transport matters despite that integral plane being split at five.

## Mod 25: at least 18 new sites on either rail

Call exterior coordinates nonzero modulo 25 repairs. Each is a multiple of five. Before repairs, a cross witness reads the sum of its two lifts, which must be opposite modulo 25 if the cross witness is untouched. A repair can account for at most one failed cross cell in any named row or column: labels of adjacent cross witnesses do not share a mark by no squares, and if the repair itself is a cross witness its own label is disjoint from its neighbor labels by no triangles. The self-term is included in this capacity.

If there are at most 22 repairs, any two rows in the 45×45 cross grid have a common zero: each row has at least 23 zero entries before repairs. Therefore the lifts are constant a and −a on the whole shores. For either λ in {7,−8}, the marked equation before repairs reads ±(2−λ)a, nonzero mod 25. Hence every mark needs at least one adjacent repair. Each repair touches at most five marks, so at least 18 are required. If there are exactly 18, all are pure sites and their blocks partition each shore into nine quintets. Their entries are forced to (λ−2)a times their shore signs. This is just a necessary condition, not an ambient lift.

## Integer costs, measured in shares per side

Normalize the shadow to s. For an exact integer eigenvector w, write u=w on the support, v=w outside, and B0=A[S]. At the marks, A[S,outside] v=(λI−B0)u. Therefore 5||v||₁≥||(λI−B0)u||₁, since a repair column touches at most five marks, and ||v||₁ is a multiple of five. The integer eigenvector is centered.

For +7, pairing the residual with the signs of u gives ||(7I−B0)u||₁≥5||u||₁, since the support graph is 2-regular. If any mark differs from s then ||u||₁≥93 and ||v||₁≥95, giving mass at least 94. If all marks agree with s, the lower bound would be 90 shares; at equality v=5r where r is the signed unit selector of two quintet partitions, nine per shore. Indeed no cancellation or low-incidence column is allowed and each mark needs precisely one normalized unit of input. The exterior equation is then (A−7I)r=s−t. Pair with r: rᵀAr=7·18−18=108. This is impossible: on the 18 selected sites, the induced graph has girth at least five; if its adjacency total were at least 108 then average degree at least six would give Σd(d−1)≥18·30>18·17, violating the unique common-neighbor count. The bound 90 is therefore strict in the unchanged-mark case. In that case the exterior norm is a multiple of ten (signed exterior sum zero and coordinates multiples of five), so the next possible total mass is 95. To rule out 94 as well, the generic bound ||v||₁≥||u||₁ forces ||u||₁≤94. The only changed possibility is one sign flip from unit magnitude to four, giving marked norm 93. For this single flip the marked residual has magnitudes 30 at the flipped vertex, 10 at each of its two neighbors, and 5 at the other 87 marks, totaling 485. That exceeds the capacity 475 of the exterior norm 95 needed for mass 94. Thus **95 shares** are necessary in every case.

For −8 put F equal to the number of marked entries with the wrong real sign. The magnitude of a correctly signed entry is at least one, and that of a wrong-sign entry at least four. The support edges connect marks of the same original shore. Pairing (8I+B0)u with the signs of u costs at least 900+30F minus 2 times the sum of endpoint magnitudes across wrong-sign edges, evaluated at the respective lower magnitudes 1 and 4. This evaluation is valid because after collecting coefficients each magnitude has coefficient 10−2d_opposite≥6. Each wrong-sign edge costs 10 at the lower magnitudes, and there are at most 2F of them. Hence ||(8I+B0)u||₁≥900+10F, so mass is at least **135 shares**. A wrong real sign raises this to at least 139 because ||u||₁≥93 and ||v||₁≥185. At mass 135 the only possibility is u=s and v=−5r for a signed nonnegative multiselector of pure sites with normalized degree two at every mark. The remaining exact requirement is (A+8I)r=2s+t. Its existence is not settled by the degree-two cover alone.

These bounds distinguish a sparse mod-25 lift, a minimum integer mass, and global lift existence, which the visible real-plane decomposition does not decide.


## The negative equality cover also fails

At 135 shares, each selected pure site has selector magnitude 1 or 2 and each shore of selectors has weight 18. Let D_+ and D_- count magnitude-two sites, D their sum, and W be the sum of products of the magnitudes on **opposite-sign** edges among selected sites. Pairing (A+8I)r=2s+t with r yields rᵀAr=36−8(36+2D), so W≥126+8D by dropping all same-shore edges. But no two opposite-shore vertices have two common neighbors. If d_i is the total neighboring negative selector weight at positive site i, Cauchy gives
$
 W^2\le (18+2D_+)\sum_i d_i^2
 le (18+2D_+)\big(324+(17-D_+)(18+2D_-)\big).
$
The last bound expands the square: the diagonal contribution is at most (18−D_+)(18+2D_-) and the ordered off-diagonal contribution is at most 324−(18+2D_-). In particular the upper bound is at most (18+2D)(630+34D). The alleged lower bound squared exceeds it by at least 4536+144D−4D²>0 for 0≤D≤18, a contradiction.

Thus unchanged marks need at least 190 exterior mass (the next multiple of ten after 180), giving 140 shares. A wrong sign already gives 139. If all signs are correct but a magnitude changes, the baseline lower-bound formula rises by at least 6·5=30, and in fact by 10·5=50 since there are no mixed-sign edges. The marked norm also rises by at least five, so the mass exceeds 139 in that case. **The uniform negative-leg mass floor is therefore 139**, not 135. The selected-cover obstruction uses the same four-cycle exclusion as the ambient Moore problem, not a mod-five determinant.
