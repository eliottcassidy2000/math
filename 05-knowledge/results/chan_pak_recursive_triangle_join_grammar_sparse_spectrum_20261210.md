# Unlimited triangle closure and joins still give a sparse Hamiltonian-path spectrum

2026-12-10. Uses the [closed Rédei–Berge register](chan_pak_triangle_closure_redei_berge_register_and_unbounded_rank_20261210.md). This is a quantitative obstruction to a fully recursive construction family, stronger than bounding a fixed transitive template.

Start from singleton tournaments and allow any iterations of ordinal join and triangle closure \(\mathcal C(A)\), with \(A\) nonempty and \(\mathcal C(A)\) formed by attaching the two returning singleton vertices \(A\to u\to v\to A\). Start size, recursion depth, and join multiplicities are unrestricted. Let \(\mathcal H\) be the resulting Hamiltonian-path counts. Then
\[
                 |\mathcal H\cap[1,X]|\ll X^{9/10}.
\]
Thus these two construction operations alone cannot prove the Chan–Pak spectrum, even with all the path-cover information retained. It is a barrier for this grammar, not for other substitutions or nonmodular gadgets.

## A cost paid by every triangle node

Let \(F_A(m)=\sum_r(m)_r P_r(A)\) be the colored path-cover register. For nonempty \(A\), \(F_A(3)\ge(3/2)F_A(2)\) term by term, and \(F_A(1)\le F_A(2)/2\). The closure identity therefore yields
\[
 F_{\mathcal C(A)}(2)=4F_A(2)+2(F_A(3)-F_A(1))\ge6F_A(2),
 \qquad H(\mathcal C(A))\ge F_A(2).
\]
An ordinal join multiplies the register, and a singleton has \(F(2)=2\). Also a nonempty closure always has \(H\ge3\).

Since multiplication is commutative, to count possible registers it suffices to use an unordered forest of closure blocks, with isolated singletons at the top ignored (they do not affect \(F(1)\)). Within a closure block its input consists of a multiset of child closure blocks plus \(a\ge0\) singletons, with the forbidden case \(a=0\) and no children. Thus a block code is a rooted unordered tree with an integer padding at each node, and positive padding at leaves. If \(K\) is the number of nodes and \(M\) the sum of their paddings, its \(F(2)\) is at least \(6^K2^M\), while the block's \(H\) is at least \(6^{K-1}2^M\). The latter loses the single factor six only at the outermost closure.

## Summable tree codes at exponent 9/10

Put \(s=9/10\), \(x=6^{-s}\), \(q=2^{-s}\). Let \(T(x,q)\) be the total mass of these tree codes with weight \(x^Kq^M\), first defined by bounded height. The multiset product yields
\[
 T=x\left[\frac{\exp\bigl(\sum_{j\ge1}T(x^j,q^j)/j\bigr)}{1-q}-1\right]
\]
when the sums converge, and the same recurrence with the previous-height series on the right for height truncations. The \(1/(1-q)\) counts padding, and subtracting 1 excludes an empty input.

For \(j\ge2\) overcount by plane trees. With \(X'=x^j,\ Q'=q^j\), their recursion is
\[
 T_{\rm pl}=X'\left[\frac1{(1-Q')(1-T_{\rm pl})}-1\right].
\]
The height iteration is bounded by \(2 X'Q'/(1-Q')\), since substituting that value gives no increase whenever \(2X'(1+2Q')/(1-Q')\le1\). Here \(x<1/5,\ q<27/50\), so the condition holds with room to spare for every \(j\ge2\). Therefore uniformly over truncations,
\[
 c:=\sum_{j\ge2}\frac{T(x^j,q^j)}j
 \le\frac{(xq)^2}{(1-q^2)(1-xq)}<0.019 .
\]
For the main iteration, \(t=1-x\) is a supersolution: the required inequality is \(x e^{1-x+c}/(1-q)\le1\). The left side is increasing in \(x\) on this range and is less than \((10/23)e^{0.819}<1\). By monotone iteration \(T(x,q)<\infty\).

It follows that the sum of \(H(B)^{-s}\) over all **block codes** \(B\) is at most \(6^s T(x,q)<\infty\). Since each block has \(H(B)\ge3\), the Euler product \(\prod_B(1-H(B)^{-s})^{-1}\) converges. It sums the weights of all root multisets, whose counts are the products of their block counts by ordinal join. Every distinct attained integer \(\le X\) accounts for at least one term of weight \(\ge X^{-s}\), giving the claimed bound. Coinciding code values can only make the count smaller.

The key gain over the finite-width argument is that the same return block can be nested indefinitely, yet its second-color cost multiplies by six at each step. The unordered-tree entropy is not large enough to overcome that cost. A successful recursive construction therefore needs a genuinely different return operation or a family outside this grammar.
