# Exact height loss hidden by an unmarked integral evaluation chart

This is a rank-N projective section test for the [polarized Tate boundary checkpoint](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/absolute_shtuka_integral_research_20261209/README.md) and [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/marked-read-frontiers.md). Scholze's [Gestalten Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) supplies a proposed base Frobenius flow, [Rio Section 9](https://people.mpim-bonn.mpg.de/scholze/Rio.pdf#page=21) motivates comparison across finite and infinite places, but neither is being used as a quantitative section theorem. The calculation below is a classical integral test, not an absolute shtuka, a lift of the Gestalt flow, or a deduction from the Alpöge announcement.

## Exact extremum, with both sides constructed

For N>=2, let V be H^0(P^1_Z,O(N−1)) in its usual monomial basis, with coefficient sup norm at infinity. At the marked section [t:1], impose that its value vanish modulo D:
     
    L_t(D) = {F in V : F(t,1)=0 mod D},   D>=2.

Let m=floor(D^(1/N)). Then

    max over integer t of the shortest nonzero coefficient norm in L_t(D) = m.

The upper bound holds for every t: the (m+1)^N sections with coefficients in {0,...,m} outnumber the D possible readings, so take their nonzero difference. Equality holds at t=m. If m>=2, a nonzero polynomial with each coefficient of absolute value at most m−1 cannot vanish at m: its leading term strictly dominates the sum of all smaller powers with those coefficients. Its value also has absolute value at most m^N−1<D, so it cannot be a nonzero multiple of D. The section X−mY (times Y^(N−2)) has norm m and vanishes, proving exactness. The case m=1 is immediate.

In fact every successive minimum of L_m(D) is comparable to m with constants depending only on N. Use X^i(X−m) in the affine chart for i=0,...,N−2, and a polynomial evaluating to D whose lowest N−1 coefficients are the ordinary base-m digits of D, with top coefficient floor(D/m^(N−1)). These give N independent sections of norm O_N(m); the first N−1 generate all integer polynomials with value zero at m by division by the monic X−m, and the last generator hits D. At t=0, by contrast, the first N−1 minima are 1 and the last is D. One chart is balanced, and the other puts the full congruence cost on one direction.

## What exactly looks identical to local and determinant observers?

Evaluation is surjective for every t, since constant sections are present. Every index is D, every local Smith list is (0,...,0,v_l(D)), and each determinant line inside the same ambient monomial wedge is exactly D times that wedge, with the very same norm. The change X->X+tY translates the mark and has triangular matrix with diagonal 1 on V. It conjugates the **whole** congruence tower, at every level and place and with its reductions, if local comparisons are allowed to forget their place in the fixed ambient section frame. It does not preserve the coefficient norm: that is the information the two observers have not glued. Thus local Smith data and even a correctly normalized determinant do not control a small independent frame, even for the easiest nontrivial evaluation on P^1.

The loss also survives substantial *marked* finite precision. For D=l^K and any e>=0 with l^e<=m/2, choose t to be the largest multiple of l^e no larger than m. Then the evaluation maps at t and zero agree exactly mod l^e in the **fixed** monomial frame, and the ambient determinant lines agree exactly at l^K. But the shortest norm at t is exactly t by the same digit argument, hence at least m/2, versus 1 at zero. In logarithmic height the separation is (log D)/N+O(1), even with agreement through nearly K/N marked l-adic digits. No prime-to-l change of local Smith data is involved.

## Stepanov consequence of the example, not a Diophantine theorem

Dropping a marked evaluation map in favor of its rank, Smith orders, and determinant is not a lossless operation for finding a small nonzero auxiliary section or an independent short frame. Keeping the actual row (1,t,...,t^(N−1)) in the common real and integral frame repairs the ambiguity; the exact extremum shows the scale that any proposed quantitative bridge has to track already at rank N. The Tate boundary asked for integral finite information; this example independently forces the *position* of the integral comparison relative to the metric. Neither proof supplies the missing global Stepanov gain beyond these lattice bounds.

A primary-release check on the author's [public research page](https://alpo.ge/) and the paper index found no public manuscript or definition for the announced absolute shtuka in the sources checked. The announcement is not a premise for any deduction above.
