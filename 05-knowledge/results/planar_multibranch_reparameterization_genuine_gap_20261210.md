# Reparameterization genuinely changes a multi-branch equivalence test

December 10, 2026. A single third branch [can keep its parameter when matched to another](https://github.com/eliottcassidy2000/math/commit/16afc781988c34cec5e020aefe0a3fa3e5efdc4c). The same assertion is false for banks with two or more additional branches, even when the linear part of the comparison is the identity. This is a formal local characteristic-\(p\) example, not a polynomial Jacobian claim.

Fix \(p\ge5\), work over \(\mathbb F_p\), and mark the axes and the two graphs
\[
 g_1(x)=x+x^{p-1},\qquad g_2(x)=2x .
\]
Apply the axis-preserving determinant-one map \(X=x/(1-x),\ Y=(1-x)^2y\). Its derivative in \(x\) on the first coordinate is \((1-x)^{-2}\); the second coordinate scales \(y\) by the inverse. The image graphs are
\[
 h_1(X)=X/(1+X)^3+X^{p-1}/(1+X)^{p+1},
 \qquad h_2(X)=2X/(1+X)^3 .
\]
Thus these banks are equivalent as unparameterized sets. But there is **no** axis-preserving determinant-one map carrying both graphs parameterwise, i.e. mapping \((x,g_i(x))\) to \((x,h_i(x))\) for each \(i\).

## Closed area form detects the forbidden parameter-preserving comparison

Suppose the latter map exists and write \(\beta=F^*(X\,dY)-x\,dy\). It is closed, and pulls back to zero on both axes. On the source graph \(i\), parameter preservation gives \(\beta=x\,d(h_i-g_i)\). Look at its coefficient of \(x^{2p-1}dx\), of total weight \(2p\).

A homogeneous closed component of \(\beta\) of weight \(N'\) prime to \(p\) is exact by radial contraction divided by \(N'\), so its pullback contributes zero at weight \(2p\). The only lower weight divisible by \(p\) is \(p\). On \(g_1\), substitution into that component changes weights by multiples of \(p-2\), and \(2p-p=p\) is not such a multiple for \(p\ge5\). On \(g_2\) the substitution is homogeneous. Therefore only the tangent-line evaluation of the weight-\(2p\) component contributes at the target weight. For this component the closed condition forces the radial polynomial into \(\mathbb F_p[x^p,y^p]\). The axis restrictions eliminate the pure radial terms. It is therefore a multiple of \(x^py^p\), which gives a vector proportional to \((1,2)\) on the two slopes.

On the other hand, the coefficient of \(X^{2p-1}\) in \(X/(1+X)^3\) is \(\binom{2p}{2}=0\bmod p\). In the second term of \(h_1\), use \((1+X)^{-(p+1)}=(1+X)^{-1}(1+X^p)^{-1}\); its coefficient of \(X^p\) is \(-2\). Neither source graph has a term at degree \(2p-1\). Thus the required vector from \(x\,d(h_i-g_i)\) is a nonzero multiple of \((1,0)\), not proportional to \((1,2)\). Contradiction.

## A bank whose other rays are fixed pointwise as sets

The phenomenon does not require changing the other straight directions as sets. Mark all \(p-1\) nonzero prime-field slopes; only the slope-one branch is curved, with \(g_1(x)=x+x^{p-1}\). Send the bank by \(X=xf(x),Y=yf(x)\), \(f(x)^2=1+x^{p-2}\), \(f(0)=1\). This map has determinant \(f^2+xf f'=1\) in characteristic \(p\) and preserves every straight slope as a set. With \(U=X^{p-2}\), \(H=x^{p-2}\), one has \(U=H(1+H)^{p/2-1}\), so
\[
 U=H/(1+H)+\tfrac12 H^{p+1}+O(H^{p+2}),\qquad
 H=U/(1-U)-\tfrac12 U^{p+1}+O(U^{p+2}).
\]
The image of the curved graph is \(Y=X+XH(U)\). Its coefficient at degree \(p(p-1)-1\) is \(1/2\); the other graphs remain linear. In the same area test, only the lower resonant weight \(p\) could reach the target weight \(p(p-1)\) by curvature shifts. That component of \(\beta\) is exact: in the mixed weights its primitive relation permits integration, and the axis restrictions kill both pure (nonexact) coordinate terms. Thus only the tangent evaluation at \(p(p-1)\) survives. The allowed radial evaluations are in the span of \(t,t^2,\ldots,t^{p-2}\) on \(t\in\mathbb F_p^\times\), hence have sum zero. The actual single supported coefficient has nonzero sum. Again the set equivalence is genuine, but preserving the named parameter is impossible. The other rays are fixed setwise, not pointwise.
