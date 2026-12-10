# Exact genus-two factor for two tetrahedra and two octahedra

December 10, 2026. The [balanced mixed-family estimate](https://github.com/eliottcassidy2000/math/commit/95be32482a9a3e87049415faa6273181db2e5e82) has one \(1/p\) bonus instead of two. Its exact correction is also different from the [homogeneous elliptic correction](pollock_four_solid_records_exact_elliptic_trace_20261210.md). For \(p\ge5\) set
\[
 B_p=\#C(\mathbb F_p)-(p+1),\qquad C:\ Y^2=z(2z-1)(1+4z^3),\qquad
 r_p=\#\{z:1+4z^3=0\text{ in }\mathbb F_p\}.
\]
The displayed smooth projective model has genus two since the quintic has distinct roots. The exact maximum of the mixed local density is
\[
 \boxed{M_p^{TO}=1+1/p+(B_p-2\chi_p(-3)-r_p)/p^2.}
\]
At 2 and 3 the maximum is 1 because one octahedral input is already Haar. In particular the mixed record constant is \(C_{TO}=e^\gamma\prod_p(1-1/p)M_p^{TO}\), the maximum through \(X\) is asymptotic to \(C_{TO}\log\log X\), and the limiting double-log tail has slope \(1/C_{TO}\) as a function of the threshold. The proof is the same primorial CRT and moment argument as for the [homogeneous tail theorem](pollock_four_tetrahedra_sharp_euler_tail_and_maximal_order_20261210.md), with coefficient 1 instead of 2. This is a statement about arithmetic coefficients.

## Calculation

Scale the target by 6 at \(p\ge5\), so the input cubics are \(x^3-x\) and \(4x^3+2x\). Pair the identical types and use sum coordinates \(u,w\). At zero target, with \(uw\ne0\), the difference-variable equation has quadratic coefficients \(3u,12w\), giving the count
\[
 p-\chi_p(-uw)+p\chi_p(-uw)\mathbf1_{u^3-4u+4w^3+8w=0}.
\]
The first terms and the two single-zero axis baselines total \(p^3-p\). The double-zero point adds \(p^2\). On the single-zero axes the square tests on the remaining nonzero sum coordinate \(v\) are \((4-v^2)/3,(-2-v^2)/3\). Their nonconstant contributions total \(p[-2\chi_p(-3)-\chi_p(3)(1+\chi_p(-2))]\) by the quadratic character sum after removing \(v=0\).

For the weighted curve term set \(z=w/u\). Then \(u^2=4(1-2z)/(1+4z^3)\). The slope weight is \(\chi_p(-z)\). The character part of the count is \(B_p\); the baseline starts at \(\sum_z\chi_p(-z)=0\) and removes the denominator roots (each of weight 1 since \((-z)^3=1/4\)), and also the numerator root, of weight \(\chi_p(-2)\), because \(u=0\) is outside the chart. The additional removed point \(z=0\) has weight zero. Thus the weighted term is \(B_p-r_p-\chi_p(-2)\).

The two species have one-input critical-value squares \(4/27\) and \(-8/27\); these are nonzero and different modulo all \(p\ge5\). The only way four critical values can sum to zero is to use an opposite pair of each type (if both types have roots). This gives four critical balls precisely when \(\chi_p(3)=\chi_p(-6)=1\). Their quadratic determinants are split, so each has the same net gain \(p^{-2}\) as in the homogeneous case. The correction \((1+\chi_p(3))(1+\chi_p(-6))/p^2\) cancels all the remaining slope-character terms, leaving the boxed expression.

At every conductor the Fourier transforms are real by oddness. Taking two copies of each input gives a product of squares, hence all Fourier coefficients of the target law are nonnegative and zero always maximizes the density. In fact each input has a collision over \(\mathbb F_p\) by the nondegenerate conic for equality of its cubic values, so no nontrivial additive Fourier coefficient at conductor \(p\) vanishes: cyclotomic irreducibility would force constant fiber counts. Hence another target must be 0 mod \(p\) to maximize. If the four critical balls occur, the split quadratic recurrence makes the deepest zero center the unique maximum; otherwise the whole residue \(0\bmod p\) maximizes.

Checked the formula by direct finite convolution plus the critical lift at \(p=5,7,11,13,17,19,23,29,37,47,59,61\). In the homogeneous problem, a line splits off and the remaining trace is elliptic. Mixing removes the line and changes the trace to that of a genus-two curve: loss of a nonoscillating bonus and change of the oscillating correction are two separate effects.
