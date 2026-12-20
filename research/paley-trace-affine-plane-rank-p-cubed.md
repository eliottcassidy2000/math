# Exact fixed-edge Paley trace rank on every affine plane over F_(p³)

[Euler's proper-flat result](https://github.com/eliottcassidy2000/math/blob/dd3b8f59a12ea094e67ea56a2fcdce458154ca14/research/euler-paley-exception-invisible-on-proper-affine-flats.md) identifies when the global defect can be corrected without changing a flat. In degree three the *size* of the flat image can now be computed. Put h=(p−1)/2 and normalize the two endpoints to 0 and 1.

* For p≥7, on **every** affine F_p plane of F_(p³), the allowed rows have rank **3h²+3h+1 = (3p²+1)/4**, even when both named endpoints are removed.
* For p=3, an affine plane **omitting the midpoint** 2 has rank 7. A plane containing 2 has rank 6, except for the **absolute trace-zero plane** Tr_(27/3)(x)=0, where the rank is **5** after removing the endpoints 0 and 1.

Ranks are in characteristic p. This is a local finite evaluation result, not a global elliptic rank.

## An exact graded calculation on a plane

Work over F_(p³), which preserves rank. First use the full digit box, before imposing the exceptional functional. The polynomial box is invariant under x↦ux+v for u≠0, since in each Frobenius variable this substitution is affine and preserves the digitwise degree cap. Every affine plane is carried to absolute trace zero by such a map (use the nondegenerate trace pairing).

On trace zero set X=x, Y=x^p. The third digit variable is −X−Y. Thus the restrictions are spanned by
```
X^i Y^j (X+Y)^k,      0 ≤ i,j,k ≤ h .
```
Every such polynomial has degree at most 2h=p−1 in each variable; they can be counted as *ordinary* polynomials. Indeed the p² monomials X^aY^b, 0≤a,b≤p−1, evaluate independently on the plane: their distinct univariate degrees are a+pb ≤ p²−1, and the plane contains p² distinct x.

For total degree s≤2h they span the complete binary homogeneous degree-s space. When s≤h this is immediate. For h<s≤2h, k=0 gives the middle monomials (X-exponents s−h through h). For lower exponents add X^iY^h(X+Y)^(s−h−i) in descending i: the new lowest exponent has coefficient one. By swapping X,Y do the same at the upper end. This argument is valid in characteristic p.

For s=2h+d, 1≤d≤h, each i,j,k is at least d. Factor X^dY^d(X+Y)^d and apply the previous s≤2h statement with cap h−d and residual degree 2(h−d). The degree-s dimension is therefore 2(h−d)+1. Summing the complete lower triangle and this descending odd list gives
```
Σ_(s=0)^(2h) (s+1) + Σ_(d=1)^h [2(h−d)+1] = 3h²+3h+1.
```

## Endpoints and the characteristic-three seam

For r=3, the rank-one exceptional condition is 2³≡−1 mod p, so it occurs only at p=3. For p≥7 the full-box line above is already the trace image. In ordinary F_p coordinates on a plane, every listed function has total degree ≤3h. Its reduction modulo the two coordinate identities z^p=z and w^p=w does not increase total degree. A nonzero function of this form has at least h+1 nonzero values: for a leading monomial z^a w^b in the reduced polynomial (lexicographic order), at least (p−a)(p−b) grid values are nonzero by the two univariate root bounds. Under a,b≤2h and a+b≤3h this product is at least h+1. Consequently removing up to two rows cannot affect the rank.

In characteristic 3 the exceptional functional is [evaluation at the midpoint](https://github.com/eliottcassidy2000/math/blob/d5c6ae882c8389547f6e40471c247971d6c0a869/research/paley-trace-exception-formal-integral-and-line-rank.md). It lowers the full-plane rank 7 to 6 when the plane contains the midpoint, and leaves rank 7 otherwise. The same footprint argument (h=1) rules out any codeword supported at a single plane point. So removing endpoints can matter only when both are present, i.e. on a plane through the whole line F₃ and through the midpoint.

For such a plane write x=u+bv with u,v∈F₃ and b∉F₃. Its full-box functions contain all polynomials of physical degree ≤2 and just one extra direction given by the norm N_(27/3)(u+bv). Indeed the homogeneous pieces of degrees zero to two have full dimension as above, while the sole cubic box monomial is the norm. In reduced physical coordinates the cubic part of that direction is
```
Tr(b) u²v + e₂(b) uv²,
```
where e₂ is the second elementary symmetric function of the conjugates; the pure cubes reduce to degree one.

A function supported only on (u,v)=(0,0),(1,0) has the unique grid-polynomial form
```
(1−v²)[A(1−u²)+B(1−(u−1)²)].
```
To have degree ≤3 requires A+B=0. For a nonzero such word the cubic part is a nonzero multiple of uv². It is in the box image exactly when Tr(b)=0: in that case e₂(b)≠0, since otherwise the degree-three minimal polynomial of b would be inseparable. All lower-degree corrections are available. The resulting word already vanishes at the midpoint, so it survives the global exceptional constraint but is killed when the endpoints are removed. It is the only lost direction. The condition Tr(b)=0 is precisely that the plane through F₃ is the absolute trace-zero plane. Hence that one plane drops from 6 to 5; every other midpoint plane stays at 6.

This is a marked-flat analogue of the [digitwise functional](https://github.com/eliottcassidy2000/math/blob/d5c6ae882c8389547f6e40471c247971d6c0a869/research/paley-trace-exception-formal-integral-and-line-rank.md): the graded count determines generic local information, while the named endpoints expose **one additional norm-dependent seam**, not a uniform rank decrement.
