# An explicit sufficient cutoff for the triangular local-model parity formulas

The [exact eventual parity formulas](https://github.com/eliottcassidy2000/math/blob/e9d5fc2cd384ee4b145ab432430a8307c3707fb4/research/triangular-halting-clock-exact-parity-local-model-order.md) apply whenever L≥10000 and L is at least the longest defining relator in any fixed presentation of the nonhalting seed on the two supplied marks. The cutoff is deliberately conservative, not claimed minimal. The second condition is a single computable constant: change generators in the direct product of the two standard semidirect-product presentations by word searches using exact equality.

Here are bounds that make the localization and eventual comparison effective. The elementary candidate m=h=L+1 gives order at most (9/2)(L+2)^3. From the lower bounds m≥L−5 and h≥L−6, each minimizer has m,h<L+30 for L≥10000: the inequalities
    (L+30)(L−6)^2 > (L+2)^3,
    (L−5)(L+30)^2 > (L+2)^3
follow by expansion. Writing v=h−2y, the norm bound then gives
    v² ≤ 3[(L+2)^3/(L−5) − (L−6)^2] < 100 L.
The last inequality follows by multiplying by L−5 and expanding. Thus |v|< L/10, and L large implies y,h−y>0.44L. All ideal elements of nonunit multiplier have norm at least 1.5h>L. With two b-letters, the unwanted dihedral coordinates y and h−y are below m; only h can equal m. With four b-letters, the cases excluded in the linked minimum calculation cannot compete: the pure unwanted choices cost at least 2h, and the mixed unwanted middle/sign choices always cost at least 1.3L. To see the latter, symmetry exchanges the two outer middle choices h and 0 when reversing d; for d=+m the retained middle coefficient 0 gives s=m−h−y, while middle h gives s=m+h−y≥1.4L and middle y gives s=m−h+y>0.4L. In either positive-s case F(s)=h+y+3s>1.3L. For negative d reverse all counts, or apply the same calculation with the negative coordinate: middle 0 gives s=−m−h−y<−2.4L; middle h gives s=h−m−y (retained); middle y gives s=−m−h+y<−1.4L, so F(s)=−h−y−3s>1.3L. The bounds use |m−h|<36.

Finally set a=L−m, b=L−h. We have |a|,|b|≤30. After dropping the nonnegative imbalance term, the normalized cost (scale 3/2 removed) is
    3L³−3(a+2b)L²+3(2ab+b²)L−3ab².
Its last two terms have absolute value at most 8100L+81000. A competitor losing even one unit of a+2b therefore loses to the displayed candidates for L≥10000: the candidate linear coefficient and constant are each bounded in absolute value by 1000, and 3L²>9100L+82000 in this range. The even tie is resolved by the exact polynomials from the parity proof. This gives a usable cutoff without asserting that the asymptotic formula is already correct at the first presentation depth.
