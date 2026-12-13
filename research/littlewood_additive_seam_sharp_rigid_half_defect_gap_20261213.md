# The sharp next seam cost above a rigid half is 6r higher

A binary additive seam on 16r rows has an affine half of 8r rows whose bad mask is the eight-fiber pullback (r is a power of two, r≥2). Assume that 8·binom(r,2) is also a lower bound on the opposite half; this holds for r=4 and r=8 by the exact 32- and 64-row results. Then the minimum and the next distinct possible total **among such seams** are

    8r(2r−1),  8r(2r−1)+6r.

Consequently an optimal 32-row half inside 64 forces either **224 or at least 248**; an optimal 64-row half inside 128 forces **960 or at least 1008**. Both gaps are sharp under the indicated hypothesis. This does not raise the unrestricted lower bound at 128, where nonoptimal halves remain the live obstruction.

## The closest affine words are all optimal or already cost 6r extra

Use the [rigid-half normalization](https://github.com/eliottcassidy2000/math/commit/94ea61d69056a21195ae0c7bdd45b4941b417a42) and [translation equality](https://github.com/eliottcassidy2000/math/commit/df579691a2e7b306dc18b9409ca55a99429de0e0). On the rigid half H the eight fibers F_a have common kernel K and size r. The error word from an opposite row of address a is b+δ_a+f_x with f_x affine. Write d_a=dist(b+δ_a,RM(1,H)). Pair distances satisfy d_a+d_c≥2r; d_a have common parity, because both the indicators and all affine words have even weight.

If some d_a=r, rename that address 0 and absorb its closest affine word into b. The support Q of b+δ_0 has size r. Any other address a with d_a=r has a unique correction f_a, and the support U_a of δ_0+δ_a+f_a contains Q and has size 2r. As in translation equality, either f_a=0 and U_a=F_0∪F_a, or f_a is a balanced affine word whose support is a quotient affine plane containing 0,a, and U_a is its other two fibers. If Q meets two fibers including F_0, only one nonzero a can work (the other fiber). If Q meets two nonzero fibers F_i,F_j, then any working a must complete {0,a,i,j} to an affine plane, hence a=i+j. If Q meets more than two fibers no nonzero a works. Therefore three distances equal to r already force Q to be a whole fiber and all eight distances to equal r.

If min d_a=r−k<r, the pair inequalities give Σd_a≥8r+6k. If min d_a>r, the sum is at least 8r+8. If min d_a=r but not all eight attain it, at most two attain it and common parity gives Σd_a≥8r+12. Thus in any unbalanced case the cross errors, with r rows per address, exceed 8r² by at least 6r.

## Perturbing the unique aligned join

When all d_a=r, the unique closest affine words give the translated fiber pairing of the equality theorem, and an optimal internal opposite half as well. One can check the latter without using any bound on the actual opposite half used: after absorbing the common affine term, the minimizing word at a has linear part y↦det(j,a,addr(y)), where j is the translation (the determinant is over the three-bit F₂ quotient). This is zero at a=0,j; otherwise its affine support is the plane {0,a,j,a+j} in the quotient. As a function of a and addr(y) the term is alternating bilinear, so it changes no comparisons within H'. The errors are precisely the eight internal fiber cliques.

Now let k rows on H' differ from that closest-word baseline. Every differing affine word flips either 4r or 8r cross bits, so the cross excess per changed row is at least 2r. If k≥3 this suffices, since the opposite half cannot improve below its known minimum. If k=2 and one difference is constant, that row alone spends 6r cross errors. Otherwise each of the two nonzero linear parts flips 4r internal comparisons at its row before accounting for the second changed row. Excluding their common edge leaves at least 4r−1 per row, of which at most r−1 were bad. The net internal increase is at least 2(2r+1)−1=4r+1, even if the common edge improves. Together with the cross excess this is more than 6r.

If k=1 and the difference is constant one, it flips no internal comparisons and changes r cross errors to 7r, attaining excess 6r. If its linear part is nonzero on K, then it splits both the r-point old cross error fiber and the r-point internal fiber exactly in half. The cross and internal increases are each 3r. If its linear part annihilates K, it flips no previously bad internal comparison, so the internal increase is 4r and the cross increase at least 2r.

Changing only a single opposite row's normal covector coordinate realizes the constant-one case, proving sharpness. In particular any below-optimum candidate on 128 rows must already avoid optimal halves; moreover any contained 64-row half with an optimal 32-row quarter would have to cost at least 248 on its own.
