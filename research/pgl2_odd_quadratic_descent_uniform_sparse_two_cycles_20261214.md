# The odd quadratic descent census is sharp down to two cycles

Let \(q\to\infty\) through odd prime powers, \(B=(q^2-1)/4\), and let \(O_s\) count projective \(s\)-banks on \(\mathbf P^1(\mathbf F_{q^2})\) that are fixed as a class under \(x\mapsto x^q\) but have no invariant representative. If \(s=4m+r\) with \(r=0,1,2\), then
\[
 O_s=\binom Bm
 \left[\frac{\binom2r}{2(q-1)}+
 \frac{\mathbf1_{r=0,2}}{2(q+1)}\right](1+O(q^{-1}))
 \qquad (2\le m\le B-2)
\]
uniformly in \(m,r\). In particular sizes 8 and 10 each have asymptotically \(q^3/32\) obstructions, and size 9 has the same leading count. This extends the [sharp dense odd-field count](https://github.com/eliottcassidy2000/math/blob/52bbf59ab7510360bf53ae268048e077636e2d18/research/pgl2_odd_field_frobenius_descent_obstruction_sharp_dense_census_20261214.md) to the first two-cycle layer. For the exceptional one-cycle layer, see the [exact five-point classification](https://github.com/eliottcassidy2000/math/blob/496c900f7a24a3720f330e9fab0f66852f6baffa/research/pgl2_quadratic_frobenius_first_chart_obstruction_odd_five_even_eight_20261214.md). The residue \(r=3\) never obstructs.

## Both order-four lifts have the same generic sparse stabilizer

Use the two quadratic semilinear classes whose square is a projective involution (see the [coset cycle index](https://github.com/eliottcassidy2000/math/blob/8e8dc747f0a547afff07898e8a53aab2653e2462/research/pgl2_quadratic_frobenius_coset_cycle_index_all_fields_20261214.md)). Normalize the eigenpoints of the square to \(0,\infty\), so the square is \(t(x)=-x\). In the split class the lift is \(x\mapsto a x^q\) and fixes the eigenpoints separately. In the nonsplit class it is \(x\mapsto a/x^q\) and swaps them. Each remaining cycle is \(\{\pm z_i,\pm w_i\}\), where \(w_i=a z_i^q\) or \(w_i=a/z_i^q\), respectively.

For fixed \(m\ge2\), use the [binary cross-ratio support argument](https://github.com/eliottcassidy2000/math/blob/8da4bfcda0cf4f871e6fcc66c6bbf76872f348ac/research/pgl2_quadratic_descent_obstruction_sparse_two_cycles_20261214.md) with negation instead of translation. If \(z_i=x_i+y_i u\), \(u\notin\mathbf F_q\), then \((z_i,z_i^q)\) on the sampling grid is an invertible formal linear change of \((x_i,y_i)\). Replacing the second coordinate by \(a\) times it, or \(a\) divided by it, is birational. Hence the \(2m\) pair variables \(z_i,w_i\) are formally independent in either class.

The cross-ratio of four distinct points depends on exactly the pair variables used. A variable occurring once gives a nonconstant fractional linear function; for a variable occurring twice, put its two entries first and vary
\[
 \frac{(z-c)(-z-d)}{(z-d)(-z-c)}.
\]
For distinct finite \(c,d\), the same leading coefficients and the nonzero difference \(2(d-c)z\) rule out constancy. One infinite entry gives a nonconstant ratio of linear terms. Each formal pair is therefore fixed setwise by any permutation preserving all ordered cross-ratios: label \(i\) occurs in every four-subset containing a given point exactly when it belongs to pair \(i\). The two possible constant eigenpoints do not affect that argument. A nonidentity projectivity has at most two fixed points and must swap at least two pairs; hence it agrees with \(t\) on four finite points and is \(t\).

For each other permutation, one cross-ratio identity gives a nonzero polynomial of bounded degree after clearing the finitely many denominators, including the nonsplit inverse. For fixed \(m\), the union bound and Schwartz–Zippel on the \(\mathbf F_q\)-grid give an \(O_m(1/q)\) fraction of exceptional selections. Choosing independent uniform nonzero seeds and conditioning on distinct cycles recovers uniform choices; collisions and zero seeds have probability \(O_m(q^{-2})\). On the generic banks the only lifts are the chosen order-four element and its cube, so they are genuinely obstructed. In particular this works even when neither eigenpoint is retained.

## The two other ranges and higher square orders

For \(7\le m\le16\log q\), consider any extra projectivity \(g\notin\{1,t\}\) acting on a bank sampled from a fixed order-four lift. The finite-cycle graph from the binary argument has \(O(q)\) singleton vertices and all other components have size at least two; the at most two short sites change the bound only by a constant. This follows from the \(2,q+1,2,q+1\) bounds for agreements of \(g\) with the four powers of the lift. Counting at most \(i\) selected singleton vertices and \(j\) other selected components with \(i+2j\le m\) gives error at most \((m+1)^2 q^6(Cm/q)^m=O(q^{-1})\), after conditioning on the size and summing projectivities. Complement allows \(m\le B/2\). For \(m>16\log q\), the independent-bit bound is \(C\sqrt{m+1}q^6\exp(-(1-o(1))m/2)\) there, again \(O(q^{-1})\). This establishes the relative lower bound from the two order-four types alone.

For the upper bound pure lifts and lifts with odd square order are excluded by descent. A remaining square order greater than two gives cycles of length at least eight away from the two eigenpoints. The sum of weights of these higher types is at most one. If \(2\le m\le16\log q\), their fixed-lift coefficient is at most \(4(m+1)B^{\lfloor m/2\rfloor}\), by selecting at most \(\lfloor m/2\rfloor\) long cycles and at most two eigenpoints. Dividing by the order-four contribution, which is at least \(c\binom Bm/q\), gives \(O(q^{-1})\) uniformly: use \(\binom Bm\ge(B/m)^m\), and \(B\asymp q^2\), so the bound is at most \(C(m+1)q(C'm/q)^m\) and decreases from \(m=2\) for large \(q\).

For larger \(m\le B/2\), set \(\rho=m/B,\ x=(\rho/(1-\rho))^{1/4}\). Weighting by \(x\) and using that \((1+x^\ell)^{1/\ell}\) decreases for positive \(\ell\), a higher type has long-cycle weight at most \((1+x^8)^{B/2}\) instead of \((1+x^4)^B\). The ratio is \((\rho^2+(1-\rho)^2)^{B/2}\le e^{-m/2}\). Short-site choices cost at most 4. The coefficient conversion, using Stirling for the four-cycle central binomial weight at mean \(m\), adds at most \(Cq\sqrt{m+1}\, x^{-r}\le C' q^2\sqrt{m+1}\), so the ratio is \(O(q^{-1})\) already at the lower edge \(16\log q\). This establishes the uniform upper bound. Complement changes \(r\) to \(2-r\) and preserves the displayed expression.

## The one-cycle distinction

For one cycle \(B_0=\{\pm z,\pm w\}\), the inversion \(g(x)=zw/x\) preserves \(B_0\) and also preserves the eigenpoints if both are retained. For a split lift \(h(x)=a x^q\), \(gh(x)=c/x^q\) with \(c=zw/a=z^{q+1}\in\mathbf F_q\), so \(gh\) is an involution. For a nonsplit lift \(h(x)=a/x^q\), \(gh(x)=c x^q\) with \(c=zw/a=z/z^q\) of norm 1, giving the same conclusion. Thus one cycle with zero or two eigenpoints always descends. Exactly one eigenpoint is possible only in the split type, and inversion is unavailable. This explains why odd fields already obstruct at size five whereas the binary version first obstructs at eight. No arithmetic-shtuka or open Erdős problem is resolved by this calculation.
