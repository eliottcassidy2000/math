# Terminal mixed-layer transpose digits in all balanced ranks

For B=(Z/p^b)^R, R≥2, odd p and 1≤j≤p−2, normalize an order-p^d output change as p^(Rb−d−h)y_C in the **transpose** angular lattice. Here h is the number of digits saved relative to each singleton threshold. This generalizes the [rank-two endpoint](https://github.com/eliottcassidy2000/math/blob/05e412fa50a468d5e0dcb4448d440eb28f943ffe/research/ramanujan_angular_transpose_terminal_mixed_layer_digit.md).

If changes are confined to orders ≤p^D, the last h with a primitive change is exactly **(R−1)D**. At that h, each layer d≤D independently has the homogeneous degree-j evaluation code on P^(R−1)(F_p), repeated constantly along the level-one reduction fibers of P_d (after normalized generator choices). Its dimension is binom(R+j−1,j), and its exact leading support distance on layer d is

    p^((R−1)(d−1)) · (p+1−j) p^(R−2).

Thus at the full cutoff a primitive digit on a shallow layer can be the only primitive layer, but some top-layer mark must change at a higher digit. The claimed distance does not count those additional corrections. For p=3, R=3, b=2 the last relaxation is four digits; a codeword supported primitively only on order-3 marks can use six primitive marks, with hidden changes forced on order-9 marks.

## Inverse and truncation

In normalized coordinates the read is M=(X_(ω^(p−1−j))^(dual B))^T Δ^(-1), where Δ_CC=p^(d_C−1). Reciprocity gives M^(-1)=p^(1−Rb) Δ (X_(ω^j)^B)^T. For a nonzero pairing at output depths d,e, necessarily d+e≥b+1; the entry has valuation d+e−Rb−1. Therefore N=p^((R−1)b) M^(-1) is integral. Mod p only the blocks e=b+1−d remain; in each such block the final pairing digit is the ordinary mod-p pairing of projective directions. The admissible y at h=(R−1)b are exactly im N, and at larger h they are divisible by p. Homogeneous powers of linear forms span the degree-j forms by polarization (j<p), and no nonzero such form vanishes on the entire projective space, by uniqueness of polynomial evaluation of coordinate degrees <p. This gives the leading image and its dimension.

For the restriction d≤D, rows of depth r≤b−D vanish. For larger r, replace r by r'=r−(b−D). The only seen quotient depth is r+d−b=r'+d−D≤r'. Each reciprocal row is therefore a repeat of its reduction to depth r', and every row of the smaller balanced chart is obtained. The normalized conditions coincide with those for ambient depth D, proving that the cutoff is (R−1)D. At full cutoff, a leading word confined to d<b can be produced by a reciprocal vector supported at e=b+1−d, but it must change the top layer by the cutoff for D=b−1.

## Elementary distance and sharpness

Write m=R−1 and π_m=1+p+⋯+p^m (π_−1=0). A nonzero homogeneous degree-j form on P^m has at most j p^(m−1)+π_(m−2) zeros. For m=1 this is the projective root bound. If a hyperplane is all zeros, its linear form divides the polynomial: on that hyperplane, degree <p implies that zero as a function is zero as a polynomial. Outside it the remaining affine polynomial has degree ≤j−1, so at most (j−1)p^(m−1) zeros by the elementary grid bound. Adding π_(m−1) gives the claim. Otherwise every hyperplane restriction is nonzero. Counting incidences of zero points with hyperplanes and using induction yields at most (j p^(m−2)+π_(m−3))·π_m/π_(m−1); this is at most j p^(m−1)+π_(m−2) since π_m=pπ_(m−1)+1 and the hyperplane zero bound is at most π_(m−1). Equality is attained by a product of j distinct linear forms in a common pencil, for example x_0 times j−1 different x_1−a x_0. The complement gives distance (p+1−j)p^(R−2); each level-one fiber at depth d has p^((R−1)(d−1)) points.

This is a terminal leading-code result on the original marked scalar lattice, neither a matched-Fourier-flag calculation nor a projective Lean solution.
