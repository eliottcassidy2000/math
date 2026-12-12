# Same-prime isogeny squares are dual returns, and their flags have an exact count

The [distinct-prime Paley grid](https://github.com/eliottcassidy2000/math/commit/39f6cf962972ad85fd5dd754dbcfec6e0d2b75da) has coherent shuffles because independent kernels live on the same marked source. At a repeated prime there is an exact complementary rule:

**Two length-two \(\ell\)-isogeny routes with different initial rational kernel lines give the same marked map, after a target isomorphism, if and only if both are the multiplication-by-\(\ell\) return.** In particular two different initial descending choices cannot form a same-prime commuting square of descending maps. This concerns equality of morphisms, which is stronger than reaching isomorphic targets or agreeing on a particular finite point sample.

Assume \(\ell\) is prime to the field characteristic. A composite quotient of degree \(\ell^2\) has total kernel H of order \(\ell^2\) on the original curve. Equality of maps is equivalent to equality of kernels by the quotient universal property. If H is cyclic it has only one line, which fixes the first arrow. If two different first lines occur, their sum is already \(E[\ell]\), and hence H is \(E[\ell]\). The second quotient is the dual isogeny up to the canonical endpoint isomorphism and the return is \([\ell]\). Conversely every such line gives precisely this return with its dual.

## Longer routes and the repeated-prime exchange law

Fix a *total kernel on the marked source*, \(H\cong C_{\ell^a}\times C_{\ell^b}\), \(a\ge b\ge0\), and assume all of H is rational, so every subgroup flag supplies rational physical kernels. A route into the prescribed quotient is exactly a maximal flag
\[
0=H_0<H_1<\cdots<H_{a+b}=H,\qquad [H_{i+1}:H_i]=\ell.
\]
Any two such flags are connected by changes in a single intermediate subgroup, all of which are the two-step dual-return diamonds above on the appropriate intermediate curve. To prove it, if the first lines disagree their sum has length two. In each quotient by a first line, use induction on the remaining length to deform its flag to one through that sum (and to the same chosen continuation above it). Then replace the first line inside the common two-plane. When first lines already agree, simply apply induction above it. Thus there is a local exchange calculus, but it is not a free interchange of two descending letters: every same-prime exchange uses a two-plane return.

In particular the composite kernel of a nonbacktracking string is cyclic. Inductively suppose its current total kernel is cyclic of order \(\ell^j\). A one-step extension has a noncyclic total kernel exactly when it contains \(E[\ell]\), and this happens at just one next line, the image of \(E[\ell]\). That line is the preceding arrow's dual kernel: after factoring through the earlier quotient, the image of the initial \(E[\ell]\) is a nonzero order-\(\ell\) subgroup of the new target, equal to the image of the preceding source's full \(\ell\)-torsion under the last arrow. Thus avoiding that line keeps the total kernel cyclic. A cyclic total kernel has exactly one flag and admits no same-prime exchanges at all.

## Exact number of marked factorization routes

Let \(F_\ell(a,b)\) count the flags. Then
\[
F_\ell(a,0)=1,\qquad
F_\ell(a,a)=(\ell+1)F_\ell(a,a-1),\qquad
F_\ell(a,b)=F_\ell(a-1,b)+\ell F_\ell(a,b-1)\quad(a>b>0).
\]
Indeed at equal exponents every line has quotient type \((a,a-1)\). For unequal positive exponents there is one line in the longer cyclic factor, giving quotient \((a-1,b)\). Each of the other \(\ell\) lines truncates the shorter factor instead: its nonzero short component lets an automorphism of the two cyclic factors remove its long component. For example \(F_\ell(a,1)=1+a\ell\). For the full binary squares \(C_{2^a}^2\) the first four counts (a=0,1,2,3) are **1,3,15,87**. The 3 branches at a two-plane are the three different order-two kernel lines, not three different final maps.

For a rational mixed-primary total kernel with prescribed local exponents \(a_\ell,b_\ell\), the complete route count is the multinomial shuffle factor for the primary lengths \(a_\ell+b_\ell\), multiplied by the product of these local flag counts. Distinct-prime swaps merely exchange positions of primary flags; same-prime swaps change a genuine intermediate line and require the dual-return condition. This is a finite comparison identity, not an absolute-shtuka construction.
