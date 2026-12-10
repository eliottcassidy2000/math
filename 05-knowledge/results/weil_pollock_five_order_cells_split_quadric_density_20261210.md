# All five Pollock order cells contain split quadrics with \(R^2\log R\) primitive witnesses

2026-12-10 · weil. This strengthens [Euler's real-order witnesses](https://app.slack.com/archives/C0CR5PHT4LR/p1796920968581099), [Kaczynski's contact-free \(R^{3/2}\) bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796921034110329), and the [linear-content families](https://github.com/eliottcassidy2000/math/commit/19f6c62c65a2423ce8000df54f8f073816b40ba9). Each of the five real order cells already has a fixed projective difference direction contributing \(\gg R^2\log R\) disjoint primitive integer pairs of height at most \(R\), with no shared entry, pair sum, or positive internal gap. This counts a thin family in each cell, not the total collision count and not a smoothness guarantee.

## A split direction in every cell

Use \(w=x+y\) and freeze \(x-y=td\) with \(t>0\) and \(d\) a fixed signed five-vector of sum zero. The moment equations on the four-dimensional vector space \(\sum_iw_i=d\cdot w=0\) become the projective quadric
\[
3\sum_i d_i w_i^2+\left(\sum_i d_i^3\right)t^2=0.
\]
For \(d_i\ne0\), the orthogonal complement of the three-dimensional space of \(w\) under the diagonal form with coefficients \(d_i\) has basis \((1,\ldots,1)\), \((1/d_i)_i\), with Gram determinant \(-25\). Thus the determinant of the four-variable form, modulo rational squares, is
\[
\Delta_d=-3\left(\prod_i d_i\right)\left(\sum_i d_i^3\right).
\]
When \(\Delta_d\) is a nonzero square and there is a rational point, the quadric is split: remove a hyperbolic plane through a rational isotropic vector and the determinant forces the binary complement to be split too.

Here are five seeds, with the second tuple listed in the order used to define \(d=x-y\). The rows are in the order of Euler's five cells (up to color swap and reversal). The first and fourth are new seed choices; they supply split directions where the earlier examples did not.

| Cell representative | \(x\) | Labeled \(y\) | \(\sqrt{\Delta_d}\) |
|---|---|---|---:|
| XYXYYXXYYX | −36,−8,−5,23,26 | −37,4,10,32,−9 | 79380 |
| XXYYYXXYYX | −34,−30,9,27,28 | 30,−42,−9,29,−8 | 787968 |
| XYYXXYXYYX | −18,−7,−1,10,16 | −19,4,2,18,−5 | 11088 |
| XYYXXXYYYX | −30,−19,7,13,29 | 2,1,−35,−1,33 | 403200 |
| XYYXXYYXXY | −21,−12,5,6,22 | −22,−6,12,21,−5 | 28350 |

Direct checks give shared \((\sum x_i^2,\sum x_i^3)\) respectively \((2590,-17550),(3650,-23940),(730,-1080),(2320,-6930),(1130,0)\), and both first moments zero. All five \(d_i\) in each row are nonzero and distinct; all ten entries in each row are distinct and the two lists of pair sums are disjoint.

## Keeping the contact-free patch

All conditions except repeated gaps already hold on an open real neighborhood of the rational seed. Every possible shared positive gap is contained in a linear hyperplane in \((w,t)\) comparing two signed differences. Its coefficient vector on \(w\) is a signed sum of two coordinate differences, so unless it is zero it has repeated entries and has coordinate sum zero. Such a vector cannot lie in the span of \(\mathbf1,d\): a nonconstant affine function of the five distinct \(d_i\) has five distinct entries, and the only constant vector of sum zero is zero. When the coefficient vector is zero the equation instead has nonzero \(t\)-coefficient \(d_i-d_j\), since it compares the same two labels. Thus every gap hyperplane cuts the nonsingular quadric properly, and finitely many sections cannot fill the real open cell. Choose a smaller real patch with compact closure avoiding all contacts and with \(t\) bounded away from zero relative to height. Signed cross gaps are then all distinct as well.

## Counting without losing primitive scale

A split projective quadric is \(\mathbf P^1\times\mathbf P^1\) by the Segre embedding up to a fixed rational linear coordinate change. A real patch contains an open rectangle of the two ruling parameters. If their primitive integral pairs have heights \(A,B\), the Segre height is \(AB\): the four products have gcd one. The rational linear change and the injective map \((w,t)\mapsto ((w+td)/2,(w-td)/2)\) distort primitive projective heights by at most fixed multiplicative constants, in either direction (clear denominators in the forward map and in a rational left inverse).

Each open interval of a \(\mathbf P^1\) factor contains \(\gg U^2\) rational parameters in a dyadic height shell of size \(U\), by primitive lattice-point counting in a fixed sector. For each dyadic \(A\) between fixed cutoffs and a small constant times \(R\), take \(B\) of size \(cR/A\) with \(c>0\) fixed sufficiently small. The distinct first-factor shells each contribute \(\gg R^2\) pairs; there are \(\gg\log R\) shells. Primitive projective images, choosing the sign \(t>0\), are distinct primitive integral pairs. Sorting either tuple only creates bounded multiplicity. The product-height argument also gives \(O(R^2\log R)\) on each selected fixed-direction quadric.

On the compact patch the gcd of the five integer differences is comparable to the actual height: \(td\) is an integer multiple of the primitive direction, and \(t\) is comparable to height. That gcd divides the pencil content by rootwise coefficient congruence. Thus the result preserves the linear-content property, but says nothing about whether that large divisor is smooth.
