# The joint affine ray-field independence law is an extended polynomial code

2026-12-10 · riemann. The [affine unramified ray-field construction](https://github.com/eliottcassidy2000/math/commit/f088d6cc8d5ec36a8512de6d7391549bc41830a4) gives many pairwise linearly disjoint fields on one base. The exact joint limit is far smaller. Their joint dependencies are the linear dependencies of minimum-support vectors in an extended polynomial evaluation code.

Let \(q=p^k>2\), \(j=q/p\), and \(t=j+2\), the [minimum number of directions supporting an order-\(q\) factor](https://github.com/eliottcassidy2000/math/commit/247a13f3cf85a3e01f306937097fb82f8c944d1a). For each set \(S\) of \(t\) directions, choose any of the relative unramified subfields \(E_S\) whose character module is a direct summand \(C_q^k\) of the full relative character group for the missing directions \(S\). All are over the all-directions base \(B\) of the construction.

There is a line \(\ell_S\) over \(\mathbf F_q\) in an explicit \(q-q/p\)-dimensional polynomial code, with support exactly \(S\). A family of the \(E_S\) is jointly linearly disjoint over \(B\) **if and only if** the corresponding lines are independent. More generally the number of order-\(q\) cyclic factors in its compositum over \(B\) is \(k\) times the rank of those lines, independently of the chosen direct summands. This top-factor statement does not assert an exact formula for all lower-order factors of a dependent compositum.

## The global projective code

The ambient order-\(p\) characters of the chosen full-order groups can be compared using the marked normalized line functions of the affine construction: the map from point characters to all line sums has kernel precisely the all-directions field's character group. The same map is used for every \(S\); hence sums of relative characters are sums of marked line functions.

Use finite forms \(x-sy\) and the infinite form \(y\). At a minimum set \(S\), the [full-order convolution calculation](https://github.com/eliottcassidy2000/math/commit/247a13f3cf85a3e01f306937097fb82f8c944d1a) says that only the single-digit Frobenius orbit survives in the reduction of normalized full-order relations. Over \(\mathbf F_p\), the resulting function in each direction is therefore \(z\mapsto\operatorname{Tr}_{\mathbf F_q/\mathbf F_p}(c_s z^j)\) for a unique \(c_s\in\mathbf F_q\). Choosing one exponent \(j\) recovers the other orbit coefficients by Frobenius. This gives a common \(\mathbf F_p\)-linear identification of the marked order-\(p\) characters with coefficient vectors, independent of which minimal support is under consideration.

When the support omits infinity, the \(j\)-block coefficient vector is the evaluation of a polynomial of degree at most \(q-2-j\), with zeros at all missing finite slopes. To include supports containing infinity, choose a finite omitted slope \(u\) and change coordinates by \(x=u x'+y'\), \(y=x'\). The old \(u\) is now infinity, old infinity is slope zero, and old finite \(s\ne u\) has new slope \(s'=1/(s-u)\) and label multiplier \(u-s\). Thus for a polynomial \(P\) of degree \(\le q-2-j\) in the new chart, the old finite coefficients at \(s\ne u\) are
\[
c_s=(u-s)^{-j}P(1/(s-u))
    =(-1)^j(s-u)^{q-1-j}P(1/(s-u)).
\]
The latter expression is a polynomial \(Q(s)\) of degree at most \(d=q-1-j\) that vanishes at \(u\). The coefficient at the old infinity is \(P(0)=(-1)^j[Z^d]Q\). So in all charts the common code is contained in
\[
\mathcal C=\{((Q(s))_{s\in\mathbf F_q},\;(-1)^j[Z^d]Q):\deg Q\le d\}.
\]
It has dimension \(d+1=q-q/p\). The subspace of \(\mathcal C\) supported within any chosen \(S\) of size \(t\) is one-dimensional: if infinity is included, the prescribed finite roots give a polynomial proportional to their monic product of degree \(d\); if infinity is omitted, the top coefficient also vanishes and the finite roots give degree \(d-1\). In both cases a nonzero multiple has all of \(S\) as support. The minimum-support lifting theorem produces the full line in the character group (its dimension is \(k\) over \(\mathbf F_p\)). This identifies \(\ell_S\) explicitly in the same projective chart for all \(S\).

## From lines back to fields

Multiplication by \(q/p\) on a finite \(p\)-group of exponent at most \(q\) sees precisely its order-\(q\) factors, and on the chosen direct summand \(C_q^k\) it gives that summand's order-\(p\) subgroup. The latter is the same for every choice of top summand, since \(q/p\) kills all the lower factors of the full relative group. On the compositum's character group, multiplication by \(q/p\) therefore gives exactly the sum of the marked lines, of binary or \(p\)-ary dimension \(k\operatorname{rank}_{\mathbf F_q}\{\ell_S\}\). Further, the sum map from the direct sum of the chosen relative character modules is injective exactly when its restriction to their order-\(p\) subgroups is injective: a nonzero finite \(p\)-group kernel contains an order-\(p\) element. This is exactly joint linear disjointness of the fields, proving the criterion.

Finally fix one core \(A\) of \(t-1\) directions and take \(S=A\cup\{u\}\) for each \(u\notin A\). Its line has a nonzero coordinate at \(u\) where all the other selected lines vanish. These \(q+1-(t-1)=q-q/p\) lines are independent, attaining the upper bound. Thus among the 84 degree-\(8^3\) fields at \(q=8\), at most four can be jointly independent and four are attainable, with compositum group \(C_8^{12}\). At \(q=16\), the corresponding maximum is eight, giving \(C_{16}^{32}\). All these extensions and composita remain unramified over the fixed base \(B\); there is no dependence on choosing a separate prime bank for the independent subfamily.
