# The bicyclic coefficient localization kernel is exactly one line

This extends [Euler's elementary abelian lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796930183607359) to arbitrary unequal prime-power axis lengths, with an explicit cocycle. Over \(k=\mathbb F_p\), take
\[
 E=\langle g\rangle\times\langle h\rangle,\quad |g|=m=p^a,\quad |h|=n=p^b,\qquad a,b\ge1.
\]
Let \(P\) be the sum of the regular orbit modules of the two quotients \(\langle g\rangle,\langle h\rangle\), each inflated to \(E\), and let \(C=P/k\) by the diagonal constant vector. Write \(D=C\otimes_k C\) with diagonal action. Then
\[
 \dim_k\ker\left[H^1(E,D)\longrightarrow
     \prod_{\text{cyclic }L\le E} H^1(L,D)\right]=1.
\]
In fact the same kernel is obtained by testing only the two axes. This computes the coefficient localization kernel, not the value of the Habiro repair square.

## The axes give the upper bound

Identify the two orbit images in \(C\) with \(A=k[x]/x^m\) and \(B=k[y]/y^n\), with \(x=g-1\) and \(y=h-1\) on their respective orbit modules; the other generator acts trivially. The images intersect in a fixed line \(ks\), with \(s=x^{m-1}=-y^{n-1}\). On \(D\) write \(X=g-1\), \(Y=h-1\).

An axes-locally trivial cocycle can be normalized to \(f(g)=0\) by subtracting a coboundary. It has \(f(h)\in\operatorname{im}Y\cap\ker X\), by the \(h\)-axis test and commutation. Conversely each element of that intersection gives such a cocycle, since the \(h\)-norm kills \(\operatorname{im}Y\), the \(g\)-norm condition is vacuous, and commutation is the remaining presentation relation. The residual coboundaries are \(Y\ker X\). Hence the dimension in question for the axes equals
\[
 \operatorname{rank}X+\operatorname{rank}Y-\operatorname{rank}XY
       -\operatorname{rank}\begin{bmatrix}X\\Y\end{bmatrix}.
\]

Put \(u=m-1,\ v=n-1\). As a \(g\)-module \(C\) is one regular module and \(v\) trivial dimensions. A regular group module tensored diagonally with any module is free, by the usual change \(e_g\otimes z\mapsto e_g\otimes g^{-1}z\) on the group-element basis. Thus \(D\) has \(m+2v\) regular summands and \(v^2\) trivial dimensions for \(g\), giving \(\operatorname{rank}X=u(u+2v+1)\); symmetrically \(\operatorname{rank}Y=v(2u+v+1)\).

The map \(XY\) is zero on \(A\otimes A\) and \(B\otimes B\), and on the cross tensors its image is
\[
 (xA\otimes yB)+(yB\otimes xA).
\]
The two terms intersect in \(k(s\otimes s)\), so its rank is \(2uv-1\).

Finally take a vector-space complement \(B_0\) to \(ks\) in \(B\). Under \(C=A\oplus B_0\) the \(g\)-invariant part of \(D\) is \((A\otimes A)^g\) plus \(s\otimes B_0\), \(B_0\otimes s\), and \(B_0\otimes B_0\). The latter three form a complement to \(k(s\otimes s)\) in \(B\otimes B\), on which \(g\) acts trivially. The first entire summand is fixed by \(h\), so the simultaneous invariant part is \((A\otimes A)^g+(B\otimes B)^h\). Its dimension is \(m+n-1\), again by freeness, with the shared fixed line counted once. This gives stacked rank \((u+v+1)^2-(u+v+1)\); substituting all four ranks gives exactly 1.

## An explicit class passes every cyclic test

Take \(a_0=x^{m-2}\in A\), \(b_0=-y^{n-2}\in B\), so \(X a_0=Y b_0=s\). Set
\[
 f(g)=0,\qquad f(h)=v_0=a_0\otimes s-s\otimes a_0 .
\]
The value \(v_0\) is invariant under both generators and is \(Y(a_0\otimes b_0-b_0\otimes a_0)\). It therefore defines an axes-trivial cocycle. It is not a coboundary: \(Y\ker X\) is contained in \(B\otimes B\) by the displayed description of \(\ker X\), whereas \(v_0\in A\otimes A\) is not in their intersection \(k(s\otimes s)\). This also holds in characteristic 2, where the two tensor basis terms are distinct and their sum is nonzero.

For an arbitrary element \(g^i h^j\), the cocycle value is \(j v_0\). If \(i=0\) in \(\mathbb Z/m\), the restriction is already handled by the \(h\)-axis. Otherwise write \(i=p^\ell i_0\) with \(p\nmid i_0\) and \(\ell<a\). On the free \(\langle g\rangle\)-module \(A\otimes A\), \(g^i-1\) is \(X^{p^\ell}\) times a unit and hence its image contains every \(g\)-invariant vector, which lies in the image of \(X^{m-1}\). On that summand \(g^ih^j-1=g^i-1\). Thus \(jv_0\) is in the required image. The cocycle is a coboundary on every cyclic subgroup, attaining the axes upper bound.
