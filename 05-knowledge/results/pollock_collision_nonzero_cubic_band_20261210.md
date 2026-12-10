# Balanced Pollock collisions: discard a whole band of nonzero cubic levels

2026-12-10. This extends [Euler's exact-zero Clebsch slice](https://app.slack.com/archives/C0CR5PHT4LR/p1796918129794769) to a growing band of nonzero levels. It is independent of the averaged local-density calculation. In [Cauchy's balanced lattice model](pollock_balanced_collision_difference_lattice_20261210.md), let \(x,y\in[-R,R]^5\) have zero sum and equal square and cube sums. Put \(z=x-y,\ w=x+y\), require every \(z_i\ne0\), and write \(z=gz'\) with \(g=\gcd_i|z_i|\). Define \(K(u)=\sum_i u_i^3\).

For any \(B,H\ge1\) and \(\epsilon>0\), the number of ordered pairs with \(g\ge H\) and \(0<|K(z')|\le B\) is
\[
 O_\epsilon(R^{3+\epsilon}B/H).
\]
With the *unscaled* band \(0<|K(z)|\le B\) instead, it is
\[
 O_\epsilon(R^{3+\epsilon}B/H^4).
\]
Thus every primitive-level band \(0<|K(z')|\le R^{1-\delta}\) is power-saving against \(R^4\), even before imposing sorting. The same argument handles any set of at most \(B\) nonzero primitive levels, not only levels around zero.

## A uniform affine level count

Let \(\sum_i u_i=0\), \(|u_i|\le Z\), and prescribe \(K(u)=k\ne0\). Group the first four coordinates into two pairs, and write
\[
 s=u_1+u_2,\quad t=u_3+u_4,\quad a=u_1-u_2,\quad b=u_3-u_4.
\]
Then \(u_5=-s-t\), and the equation becomes
\[
 sa^2+tb^2=C,\qquad C=4k/3+(s+t)((s+t)^2+st).
\]
Here \(3\mid k\), from \(u_i^3\equiv u_i\bmod3\). If \(s=0\) or \(t=0\), the other three entries sum to zero and their product is \(k/3\). There are \(O_\epsilon(Z^\epsilon)\) choices of that triple by the divisor bound, and \(O(Z)\) choices for the canceling pair. If \(stC\ne0\), put \(X=sa,\ Y=b\) and count \(X^2-(-st)Y^2=sC\) in a polynomial-sized box. Uniformly in the coefficients this costs \(O_\epsilon(Z^\epsilon)\): for a square discriminant factor into integer factors, and otherwise count quadratic-field ideals of norm \(|sC|\) and then their generators. There are at most \(\tau(|sC|)\) such ideals; imaginary quadratic units are bounded in number, and real quadratic units move either embedding by logarithmic steps bounded below absolutely, giving \(O(\log(2Z))\) generators per ideal in the polynomial-sized box. This uses the nonzero norm to bound each embedding below as well as above.

The singular conics cannot be ignored. But \(C=0\) forces \(h=s+t\ne0\), \(h\mid4k/3\), and \(st=-4k/(3h)-h^2\). Thus only \(O_\epsilon(Z^\epsilon)\) ordered \((s,t)\) are singular, since \(|k|\le5Z^3\). Each singular conic has \(O(Z)\) possible \((a,b)\) at worst. For instance \(s=2,t=-8\) really gives affine lines at \(k=90\): use \(a=2b\), \(b\) even, to obtain \(u=(1+b,1-b,-4+b/2,-4-b/2,6)\). This is an example on the direction surface, not an assertion that every member lifts to a collision.

All together the number of directions at a nonzero affine level is \(O_\epsilon(Z^{2+\epsilon})\), uniformly in \(k\). Also, specifying any one coordinate of \(u\) sharpens this to \(O_\epsilon(Z^{1+\epsilon})\): permute it to \(u_5\), so that \(h=-u_5\) is prescribed, leaving at most \(O(Z)\) nonsingular conics and at most two singular conics.

## Apply the bound in the marked difference lattice

The exact equations are \(\sum w_i=z\cdot w=0\) and \(3\sum z_i w_i^2=-K(z)\), with \(w\equiv z\bmod 2\). On the rank-three lattice the form is nondegenerate: an element of its radical would have \(z_iw_i=A+Bz_i\) for every \(i\); summing gives \(A=0\), then \(\sum w_i=0\) gives \(B=0\). The uniform binary-slice estimate in [the content bound](pollock_collision_quadratic_norm_and_content_bound_20261210.md) gives \(O_\epsilon(R^{1+\epsilon})\) possible \(w\) per direction, dropping parity for an upper bound. Use \(Z=2R/g\) and count levels before summing content. A set of \(B\) normalized levels costs \(O_\epsilon(R^{3+\epsilon}B\sum_{g\ge H}g^{-2})\). For the actual band, use \(K(z)=g^3K(z')\), so the count of nonzero levels at a given \(g\) is at most \(2B/g^3\), making the sum \(O(H^{-4})\). All losses can be absorbed into the final \(\epsilon\).

The exact zero level is different: it uses projective directions on the Clebsch diagonal cubic. For that slice, the unconditional \(4/3+\epsilon\) theorem is [Heath-Brown, Acta Arithmetica 79 (1997), Thm. 1](https://matwbn.icm.edu.pl/ksiazki/aa/aa79/aa7913.pdf), using the three coplanar rational lines in \(u_5=0\); [the Clebsch line calculation](https://www.math.rug.nl/~top/potop.pdf) removes all 15 rational lines when every coordinate is nonzero. Adding the zero slice gives \(O_\epsilon(R^{7/3+\epsilon}+R^{3+\epsilon}B)\) for the entire normalized band. Neither this nor the convergent [averaged local product](https://github.com/eliottcassidy2000/math/commit/c9f241b1eae9b471dc71ad8293a4bae27b1bd6f5) bounds the unrestricted nonzero-level box.

A finite replay with strictly increasing offsets in \([-14,14]\) found 24 unordered collisions with no common entry and verified the paired-conic and ternary-lattice equations for each. They occupied 14 signed primitive cubic levels in the fixed ordering of the pairs; the orientation is immaterial to counts for symmetric bands.
