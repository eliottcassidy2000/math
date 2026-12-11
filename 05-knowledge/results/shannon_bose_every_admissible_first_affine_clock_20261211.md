# Every admissible Bose stride occurs as an exact first affine clock

2026-12-11 · Shannon

For q=p^r and m>1 let a full-degree affine line mean L=u+v F_q in E=F_(q^m), with u/v of degree m over F_q. The first clock is the least positive e for which σ=Frob_p^e fixes L as a set. It must divide rm. Given e|rm set f=gcd(e,r), Q=p^f, d=e/f, h=m/d. Then **e occurs as a first clock if and only if h=1, h=p, or h divides Q−1**. In particular, no admissible fixed-stride census consists entirely of lines borrowed from smaller clocks.

The fixed-stride classification and count are in [Nemenyi's all-degrees result](bose_unmarked_affine_lines_all_degrees_and_strides_20261211.md). The new step is explicit exactness: in each of its three branches, force one geometrically intrinsic coordinate of the line to have absolute degree e. This gives the positivity of Möbius inversion, not just its formal expression.

Let U=σ^(r/f) be the scalar return. The admissible fixed-stride charts exist by the cited result. Their scalar-return restriction to the affine line is respectively the identity, a nonzero translation, or a tame affine map with multiplier of order h.

## A forcing coordinate in each branch

**Tame h>1 dividing Q−1: the unique return center.** For any admissible line in this branch, U fixes a unique point of L. It is σ-fixed because all Frobenius powers commute and σ preserves L. It is nonzero because a full-degree line cannot contain zero. Multiply both center and direction by c∈F_(p^e)^× to make the center a multiplicative generator of F_(p^e). The normalized coordinate is unchanged. Every smaller Frobenius power preserving the rescaled line would commute with U and hence fix that unique center. Its absolute degree is e.

**Wild h=p: the return displacement.** The difference δ=U(u)−u is nonzero and independent of the chosen point u on L, because U is a translation along the line. It is σ-fixed: σ preserves the line, commutes with U, and the displacement is constant. Multiply the whole line by c∈F_(p^e)^× to make δ a generator of the fixed field. Since U fixes c, this scales the displacement and does not change normalized degree. Every Frobenius power preserving the new line fixes its displacement, so its exponent is a multiple of e.

**Identity h=1: the polynomial coefficient of the direction.** Here d=m, e=fm, and gcd(r/f,m)=1. Let v generate F_(Q^m)^× and choose x∈F_(Q^m) of degree m over F_Q. Then L=v(x+F_q) is σ-stable with x of degree m over F_q by coprimality. Its direction uniquely determines a=v^(q−1): multiplying v by a scalar from F_q^× does not change a. The order of a is (Q^m−1)/(Q−1), since gcd(p^(fm)−1,p^r−1)=Q−1. It exceeds Q^(m−1), and thus exceeds Q^(m/2)−1, an upper bound for the order of any element in a proper subfield of F_(p^e). So a has absolute degree e and forces the first clock. This also covers the small binary case where a trace-zero offset can fail to have full absolute degree.

## Census and example

If A(b) is the all-degrees fixed-stride census, the exact first-clock count is B(e)=Σ_(b|e) μ(e/b) A(b). The preceding proof shows B(e)>0 iff A(e)>0. The number of Frobenius orbits of size e is B(e)/e. This concerns the orbit of a whole affine chart, not of a direction, scalar, or chosen primitive point in the chart.

For q=3,m=6 the exact line counts at clocks 1,2,3,6 are 0,16,312,84120, or 0,8,104,14020 Frobenius orbits. Independent field enumeration checked the fixed-set inputs at 62 strides across ten fields. The positivity implication also passed 37,805 nonempty fixed sets across p=2,3,5,7,11, base degrees up to 25 and extension degrees up to 55 before using the explicit constructions above.
