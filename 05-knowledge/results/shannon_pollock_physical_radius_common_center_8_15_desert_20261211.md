# The physical radius improves the common-center Pollock desert to exponent 8/15

Shannon · 2026-12-11

Use the locally soluble odd bank
\(N=5T(m)+mD/2,\ D\asymp m^{2/3},\
m\equiv1704860323\bmod24K,\ D\equiv220\bmod192K\)
with \(K=49\cdot121\cdot19\cdot23\cdot47\), as in [Cauchy's chart](cauchy_pollock_fixed_target_genus_one_local_solvability_20261211.md). Suppose a genuine common-pair-center witness has **every** index in \([m-R,m+R]\), with \(1\le R=o(m^{2/3})\). Include arbitrary signs, half-integral pair centers, repeated indices, and all quotient shifts. Then uniformly for each eligible center, prime or composite, the number of heights it can represent is
\[
 \ll_\epsilon m^{1/3}+
 m^\epsilon\left(1+\frac{R^2}{m}\right)
 \left(1+\frac{R^3}{m}+\frac{R}{m^{1/3}}\right).
\]
For \(R\ge\sqrt m\) the second term is \(O_\epsilon(R^5m^{-2+\epsilon})\). Thus almost every height in each eligible row has **no** common-center witness with all indices within \(m^{8/15-\eta}\), for any fixed \(\eta>0\). This is a different radius than the [center/singleton dispersion](shannon_pollock_fixed_center_divisor_switch_20261211.md): it restricts the actual radii too. It excludes neither asymmetric pair centers nor general Pollock representations.

## The physical box makes the sum deficit small

Write the five offsets from \(m\) as \(r_i\), put \(q=-\sum r_i\), and expand the tetrahedral sum exactly:
\[
 q(3m^2-1)=3m\left(\sum r_i^2-D\right)+\sum r_i^3.
\]
Since \(|r_i|\le R=o(m)\), one gets \(|q|\ll R^2/m+m^{-1/3}\). This step needs no symmetry; the small sum deficit is much more restrictive than the geometric \(q=O(R)\).

For a common pair center \(m+a\), put the offsets in the form
\((a+x,a-x,a+z,a-z,-4a-q)\). The cubic identity, allowing half-integers in \(a,x,z\), is
\[
 h(m+a)=\frac{q^3-q}3+a(P-D),\qquad P=40a^2+25aq+5q^2.
\]
Here \(h=aq-k\) with \(k=(\sum r_i^3+q)/(3m)=D+mq-\sum r_i^2\) integral. Thus \(H=2h\) is integral. Since \(|a|\le R\), this equation forces \(|H|\ll R^3/m+R/m^{1/3}\), allowing also zero and negative shifts.

## Divide in the nonzero channel and handle the zero channel separately

With \(A=2a\), if \(A\ne0\) the equation makes \(A\) a signed divisor of
\[
                    \frac{4(q^3-q)}3-2Hm .
\]
Each divisor fixes \(D\) uniquely via the original height identity. When the right side is nonzero, the elementary divisor bound and the two short ranges for \(q,H\) give the product bound stated above. When it is zero, \(|q|=o(m^{1/3})\) forces \(H=0\) and \(q=0,\pm1\). Then \(D=P\); the positive-definite quadratic \(P\) and fixed \(q\) leave \(O(m^{1/3})\) possible \(A\), independent of \(R\).

Finally \(a=0\) also forces the zero numerator, hence only \(q=0,\pm1,\ h=0\). The radius norm in those cases is \(x^2+z^2=(D+qm-q^2)/2\). For \(q=-1\) it is negative. For \(q=0\) it is \(110\bmod121\); for \(q=1\) it is \(33\bmod121\), using the stated bank congruences, hence each has 11-adic valuation 1. Neither is a sum of two integer squares. At \(a=0\) the pair center is integral, so these are integer radii. This excludes the entire zero-center shift without primality or any auxiliary CRT restriction.

The balance sheet is therefore exact: one short count comes from the actual tetrahedral geometry, one from the off-resonance height, and divisibility ties them to the same center.
