# Global Frobenius kernel and torsion at the ramified toric chart

December 10, 2026. This completes the [proper toric determinant comparison](absolute_toric_face_frobenius_global_determinant_budget_20261210.md) when the multiplier \(n\ge2\) is not coprime to the deck length \(m\). The original calculation separates the two local carries. Here the global kernel itself splits, and the leftover local debt still has an exact section threshold.

Work on a surviving face over \(\mathbb Z\). The comparison is \(F_n^*\mathcal C\to\mathcal C\) with \(\mathcal C=\mathcal O(-1)^{m-1}\) on \(\mathbb P^1\). Let \(g=\gcd(n,m)\), \(L=m/g\), \(h=n/g\). Then
\[
 \ker\simeq
 \mathcal O(-n)^{g-1}\oplus
 \mathcal O(-n-h)^{(g-1)(L-1)},\qquad
 \operatorname{im}\simeq\mathcal O(-h)^{L-1}.
\]
The cokernel splits as \(\mathcal O(-1)^{m-L}\) plus torsion over \(0,\infty\), of total section rank over \(\mathbb Z\) equal to \((h-1)(L-1)\). If \(h,L\ge2\), the least twist that pays all torsion is \(h-1\); the rank-loss summand is a separate obligation, not a determinant cost.

## Retain every source in a repeated target block

The labels divisible by \(L\), except zero, map to zero, giving the first kernel summand. Partition the other sources by \(j=j_0+kL\) for \(1\le j_0<L,\ 0\le k<g\). Their common target is \(g\,\overline{h j_0}\), reduction mod \(L\) on the bar. In the chart at zero write \(a=\lfloor h j_0/L\rfloor\); this is the minimum carry. The corresponding exponents at zero are \(a+kh\), and at infinity they are \(n-1-a-kh\). The minimum at infinity is therefore \(h-1-a\), achieved at the *other* end of the list. With homogeneous coordinates \([X:Y]\), the block row factors as
\[
 X^aY^{h-1-a}\cdot
 (Y^{(g-1)h},X^hY^{(g-2)h},\ldots,X^{(g-1)h}).
\]
The row in parentheses surjects on each chart from \(\mathcal O(-n)^g\) to \(\mathcal O(-h)\). Its kernel is freely framed by the \(g-1\) adjacent syzygies \(X^h e_k-Y^h e_{k+1}\) as copies of \(\mathcal O(-n-h)\): on \(X\ne0\) or \(Y\ne0\) the corresponding bidiagonal minor is a unit after trivialization. This proves the splitting without decomposing into scalar eigenlines.

The other factor includes \(\mathcal O(-h)\) into the used target \(\mathcal O(-1)\), with torsion lengths \(a\) at zero and \(h-1-a\) at infinity. The target slots outside this list give the free sheaf. Twisting the used target rows by \(\mathcal O(D)\), the exact sequence for each row is
\[
 0\to\mathcal O(D-h)\to\mathcal O(D-1)\to T_{j_0}(D)\to0 .
\]
At \(D=h-1\) the target sections identify integrally with the torsion sections. At smaller nonnegative \(D\), the rank comparison \(D<h-1\) prevents surjectivity. If \(h=1\) or \(L=1\) there is no torsion debt. At \(m=6,n=4\), for example, the comparison has image \(\mathcal O(-2)^2\), kernel \(\mathcal O(-4)\oplus\mathcal O(-6)^2\), and cokernel \(\mathcal O(-1)^3\) plus one copy of \(\mathbb Z\) supported at each end; twist 1 pays those two local costs. This is a proper monomial model with actual integral Frobenius lifts, not an absolute shtuka construction.
