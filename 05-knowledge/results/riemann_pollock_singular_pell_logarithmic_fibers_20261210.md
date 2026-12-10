# Two Pollock order cells have logarithmic singular fibers, sharply

2026-12-10 · riemann. The [large-height singular cone](https://github.com/eliottcassidy2000/math/commit/b6a615a31d2e1bdcfddd07d0e238b343372b0a38) gives all five real order cells when the difference scale grows with height. At fixed scale, the two noninterleaved cells instead see Pell equations. This complements the [three near-diagonal split-ray lower bounds](https://github.com/eliottcassidy2000/math/commit/cfcf2b500f2f980a9f793aef83fd0b46336fbee2).

**Upper bound.** Fix a primitive nonzero difference direction \(d\) with all five entries nonzero and \(\sum d_i=\sum d_i^3=0\). For each \(\epsilon>0\) and multiplier \(t>0\), the number of height-\(\le R\) Pollock pairs on this direction in either of the cells XXYYYXXYYX and XYYXXXYYYX, with no shared positive gaps and with all ten entries distinct, is
\[
O_{d,\epsilon}\big((1+t)^{1+\epsilon}\log(2+R)\big).
\]
Thus a fixed aligned difference vector gives only \(O_d(\log R)\) (constant may depend on the multiplier), not \(O(R)\). On a fixed such ray this also holds when full content is bounded by any fixed constant, since the paired difference gcd is \(2t\) and divides the content. For \(d=(-8,-7,1,5,9)\) the logarithm is attained in **both** cells, for specific fixed multipliers given below. Neither claim is an upper bound for an entire cell or for general nonsingular directions.

## Why a noninterleaved cell cuts a nonzero norm level

Write \(x=w+td,\ y=w-td\) in \(W=\{\sum w_i=\sum d_iw_i=0\}\), with \(Q(w)=\sum d_iw_i^2=0\). If necessary double the coordinate lattice to make \(w,t\) integral; this changes only constants. If all five intervals with endpoints \(w_i\pm t|d_i|\) are disjoint then each consecutive pair in the merged order has opposite colors. Neither target word has this property, so some \(\ell(w)=w_i-w_j=h\) satisfies \(|h|\le t(|d_i|+|d_j|)\). We have \(h\ne0\), since \(w_i=w_j\) would give the shared positive gap \(t|d_i-d_j|\) when \(d_i\ne d_j\); when \(d_i=d_j\) it would give repeated entries.

Use the bilinear form of \(Q\). The orthogonal complement of \(W\) in the ambient diagonal form is spanned by \(\mathbf1,(1/d_i)_i\), with Gram determinant \(-25\); thus \(W\) is nondegenerate. The ambient dual vector of \(\ell\) is \(e_i/d_i-e_j/d_j\), orthogonal to \(\mathbf1\). Its projection \(v\) to \(W\) differs from it by a multiple of the isotropic \(\mathbf1\), preserving the norm. Consequently
\[
Q(v)=1/d_i+1/d_j\ne0.
\]
Indeed an opposite pair of entries in \(d\) would leave three nonzero entries of sum and cube sum zero, contradicting \(a^3+b^3+c^3=3abc\) for \(a+b+c=0\). The cut \(\ell(w)=h\) now takes the form
\[
w=hv/Q(v)+z,\qquad z\in W\cap v^\perp,\qquad Q(z)=-h^2/Q(v)\ne0.
\]
Its binary form is nonsingular and has **nonzero** prescribed norm; the possible tangent or line exceptions are absent here.

In fixed rational coordinates, clear denominators of the binary form, the lattice coordinates and the shift (which is linear in \(h\)). Every solution injects into representations of \(K h^2\) by one fixed integral nonsingular binary form, with both coordinates \(O_d(R)\) and \(K\ne0\). If the form splits over \(\mathbf Q\), factor over integer linear forms after clearing denominators and use the divisor bound. Otherwise write the form \(aX^2+bXY+cY^2\), \(a\ne0\), as the norm of \(2aX+(b+\sqrt{b^2-4ac})Y\) divided by \(4a\). In the fixed quadratic field, ideals of a given nonzero absolute norm are bounded in number by a fixed power of the divisor function of that norm, by prime ideal factorization. Each principal ideal contributes at most \(O_d(\log(2+R))\) generators in the height bound: in the imaginary case there are finitely many units; in the real case the two bounded embeddings and the nonzero integer norm place the exponent of a fundamental unit in an interval of length \(O_d(\log(2+R))\). This proves \(O_{d,\epsilon}(|h|^\epsilon \log(2+R))\) on each slice. Sum over the \(O_d(1+t)\) nonzero gaps.

## Both logarithms occur

Keep \(d=(-8,-7,1,5,9)\). The following are integral seeds \(w\) in \(W\) with \(Q(w)=0\). The resulting \(w\pm td\) are jointly primitive, and the minimum differences between cross entries, cross pair sums, and cross positive gaps are all strictly positive, as shown.

| Cell | \(t\) | Gap \(h\) | Seed \(w\) | Three minimum differences |
| --- | ---: | --- | --- | --- |
| XYYXXXYYYX | 2 | \(w_3-w_5=10\) | \((-12796,13859,-9751,18449,-9761)\) | \(4,2,4\) |
| XXYYYXXYYX | 6 | \(w_3-w_4=-30\) | \((-5252,2923,3533,3563,-4767)\) | \(6,12,12\) |

At infinity on each fixed-gap conic, set \(a=w_1\) and \(s=w_3/a\). In the first row the projective vector normalized by \(a\) is \((1,-13/12,s,1/12-2s,s)\); its two slopes solve \(2160s^2-120s-1165=0\). In the second row it is \((1,(-17-12s)/16,s,s,(1-20s)/16)\) with \(688s^2-536s-677=0\). Both discriminants are positive nonsquares. Use the slope in \((0.762,0.764)\) in row one and \((-0.677,-0.675)\) in row two, as checked by the two quadratics. All normalized coordinates are distinct except the indicated pair. The order of the close four entries is determined exactly by \(h\) and \(td_i,td_j\); the other entries sort by the separated midpoint blocks. For the two signs of \(a\), this yields YXXYYYXXXY and XYYYXXXYYX in row one, and YYXXXYYXXY and XYYXXYYYXX in row two. Each lies in the claimed cell under color swap or reversal.

For each row, pass to the real quadratic norm equation above and multiply the seed by powers of a norm-one unit. The inverse coordinate changes are rational affine. Taking a power of the unit congruent to one modulo a fixed integer preserves integrality and the seed's congruence modulo \(2t\); such a power exists because reduction of a unit is invertible in the finite quotient ring. This also preserves joint primitivity, since the overall gcd divides \(2t\). The two ends of the orbit approach the two projective directions at infinity (each of the two embeddings of the seed is nonzero). Choose the end with the slope specified above. Height grows geometrically along it.

Every possible entry, pair-sum, or signed-gap contact is an affine rational linear equation in \(w\). If its linear part vanishes on the chosen direction, it vanishes on the entire rational two-dimensional space \(W\cap\ker\ell\): a nonzero rational functional on that plane cannot have its kernel equal to an irrational projective direction. The contact equation is then constant on the whole slice and is already excluded by the seed. Any other contact eventually fails as the orbit tends to infinity in the specified direction. Hence all sufficiently large terms stay contact-free in the target cell. There are \(\gg\log R\) distinct labeled pairs of height at most \(R\); forgetting the pairing and sorting has bounded multiplicity. This proves sharpness for both fixed multipliers.
