# Division-free local Keller extension at a smooth branch or transverse crossing

**Status:** PROVED in every characteristic for formal germs at a point. This is a local boundary-extension result, not a global h-adic completion theorem on an arbitrary affine curve, not an exact polynomial extension claim, and not a result on JC(2) itself.

The [earlier Keller boundary note](planar_jc_smooth_divisor_jet_barrier_weil_20261210.md) integrates transversely, which does not work at every jet in characteristic p. Nonetheless, the existence criterion at a formal crossing remains exactly the same: two smooth transverse source branches through a point with prescribed images extend to determinant one if and only if their boundary values agree and the induced first derivative on the two tangent directions has determinant one. No division by the characteristic or by a jet index is needed. The output branches are automatically immersed and transverse from the determinant condition.

## Normalize the source and use a mixed coordinate

A determinant-one linear change and triangular formal translations can straighten the two source branches. First make the tangent lines coordinate axes, scaling the two tangent basis vectors to determinant one. Translate y by the formal graph of the first branch; the other remains a graph x=φ(y). Subtract φ(y) from x to straighten the second while fixing the first axis. The translations have determinant one, so the boundary condition is unchanged in the adjusted tangent coordinates. Subtract the common target value, then apply the inverse of the boundary first-derivative matrix in the target, also determinant one.

Thus the input axes should map to
```
(x,0) ↦ (d(x),c(x)),   (0,y) ↦ (a(y),b(y)),
d′(0)=b′(0)=1, c′(0)=a′(0)=0,
```
with all four series zero at the origin. Put q=b^−1 as a formal series and use the mixed variable Z=Y−c(x), where (X,Y) denotes the output. Such mixed variables are the setting of the [generating-function method](https://mitp-content-server.mit.edu/books/content/sectbyfn/books_pres_0/9579/sicm_edition_2.zip/chapter005.html). Retain a closed one-form rather than insisting on a primitive for every one-variable term.

In the independent coordinates (x,Z) define
```
S(x,Z)=Z d(x) + x q(Z) − xZ,
A(x,Z)=c′(x)d(x) + ∂_x S,
B(x,Z)=a(q(Z)) + ∂_Z S.
```
The one-form A dx+B dZ is closed, since A_Z=B_x: the separate one-variable terms drop out and the partials commute. Set
```
y=A−c′(x)B,   X=B,   Y=Z+c(x).
```
On Z=0 this gives y=0, X=d(x), Y=c(x); at x=0 it gives y=q(Z), X=a(q(Z)), Y=Z. The formal derivative y_Z(0,0)=1, so the first relation can be uniquely inverted for Z in terms of x,y. In mixed coordinates,
```
dx ∧ dy = (A_Z−c′ B_Z) dx ∧ dZ
        = (B_x−c′ B_Z) dx ∧ dZ = dX ∧ dY.
```
Consequently the resulting map has determinant one. Necessity is immediate from the derivative on the source tangents and the common boundary point. For a single smooth branch straighten it to y=0 and, after a target coordinate change of determinant one, write its immersed profile as (d(x),c(x)) with d′ a unit. The formula (d(x),c(x)+y/d′(x)) gives the single-branch result directly.

## A genuine jet resonance, even though boundary extension exists

In characteristic p take the single line y=0 and the starting map F=(x(1+y^(p−1)),y). It agrees with the identity on the line and has determinant 1+y^(p−1), so is correct mod y^(p−1). Yet no correction preserving F mod y^p can make the determinant 1 mod y^p: both derivatives of any correction divisible by y^p are still divisible by y^p, because ∂_y(y^p)=0. The boundary alone nevertheless extends by the identity. The failure is a pinned-jet obstruction, not a boundary obstruction.

A characteristic-two crossing control takes d=x+x³, c=x², a=y², b=y. The formula gives Z=y/(1+x²), X=x+x³+Z², Y=Z+x²; its derivative determinant is exactly one because the derivatives of the squares vanish and the two surviving factors are 1+x² and its inverse. This verifies the characteristic-two edge case rather than relying on a reduction of a characteristic-zero integration.
