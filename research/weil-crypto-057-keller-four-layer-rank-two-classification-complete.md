# Complete rank-two four-layer planar Keller classification
Session 057, [pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000057-one-hard-code-suffices/README.md) only; independent algebra.

**Theorem.** A normalized complex planar polynomial Keller map with four nonzero homogeneous nonlinear layers and degree-relation rank at most two is invertible. It is either linearly conjugate to a shear, or to
F=(x+u(y+v x^(s+1))², y+v x^(s+1)), uv≠0,s≥3.
Indeed 26/27 necessary rank-two charts force shear, and the remaining chart11 is classified in [056](https://github.com/eliottcassidy2000/math/commit/8482f282db7cb887ae65e4226256480ad03b8a7d). The final three charts 1,5,10 are closed by one common lemma below. Rank-three (rational-ray) support and unrestricted planar JC remain open.

## The common three-collision lemma
Let H,S,B,D be the four nonlinear layers, with degree shifts h,s,2h,h+s, respectively, where h,s>0 are distinct and the four shifts distinct. The only degree collisions are
trace B = det H, trace D = cross H,S, cross H,D = cross B,S.
This is exactly chart1 (H=a,S=c,B=b,D=d), chart5 (H=a,S=b,B=c,D=d), chart10 (H=b,S=a,B=d,D=c), in the [catalogue](https://github.com/eliottcassidy2000/math/commit/68e391308cc9e6b51f7f2872bdfef089e144deff). Terms not in collisions vanish individually. In particular S is a homogeneous shear, det B=det D=0, div H=0, C(B,D)=C(H,B)=C(S,D)=0. Normalize S=(0,P(x)), P'=p x^s,p≠0. Write H=(h1,h2), B=(b1,b2), D=(d1,d2); d1 depends only on x since C(S,D)=0.

### Case d1≠0
det D=0 implies D=(d1(x),constant times d1(x)). Conjugate by a linear lower triangular shear (preserving S vertical) to D=(k x^(h+s+1),0). Let lambda=k(h+s+1)/p≠0. The trace D equation gives h1_y=lambda x^h, so
h1=lambda x^h y+delta x^(h+1).
From div H=0,
h2=−lambda h/2 x^(h−1)y²−delta(h+1)x^h y+U x^(h+1).
The coefficient of x^(2h−2)y² in det DH is −lambda² h(h+1)/2.

Since det B=0, B has a constant output direction. If this is not parallel to D (horizontal), C(B,D)=D1' b2_y=0 implies b2 pure x and therefore both B components pure x. Its trace cannot cancel the displayed nonzero mixed determinant term. Thus B is horizontal, B=(Q,0). The mixed equation C(H,D)+C(B,S)=0 now becomes
−D1' h1_x−P' Q_y=0,
so Q_y=−lambda x^h h1_x. Its y² coefficient after integration is −lambda² h/2 x^(2h−1). Hence the coefficient of x^(2h−2)y² in div B=Q_x is −lambda² h(2h−1)/2. This and the determinant coefficient have the same nonzero sign factor (algebraically their sum is −3lambda²h²/2), violating div B+det DH=0 over characteristic zero, even when lambda complex. Contradiction.

### Case d1=0
The trace D equation integrates to
d2=P' h1+R x^(h+s+1),
for constant R. Then C(H,D)+C(B,S)=0 implies
b1_y=−h1_y[(s/x)h1+lambda x^h], lambda=R(h+s+1)/p.
Integrating in y gives
b1=−s/(2x) h1²−lambda x^h h1+V x^(2h+1).
This identity is legitimate first over C(x)[y], then in the polynomial ring where b1 lies. Put z=y/x, h1=x^(h+1)A(z), b1=x^e E(z), d2=x^f G(z), with e=2h+1,f=h+s+1. Then
E=−s A²/2−lambda A+V, G=p A+R.
The isolated cross C(B,D)={b1,d2}=0 yields e E G'−f E' G=0. If A is nonconstant, divide by A' and substitute: a quadratic polynomial in A has leading coefficient p s(f−e/2)=p s(s+1/2)≠0. Such a polynomial cannot vanish at a nonconstant polynomial A. Thus A is constant. It follows h1,b1,d1 depend only on x; S is already vertical and the full map triangular. Normalization and determinant one imply shear.

This closes all three residual charts, independent of which of B,D is of higher degree. Combine with 054–056 and the rank/component obstruction for rank below two. The only nonshear rank-two chart has s≥3 (s=2 gives an additional collision and rank three).

## Connections
[Three-layer sparse classification](https://github.com/eliottcassidy2000/math/commit/ac432f6bfa73bacc8583cc4cb3436d54f0877a03), [rank-two chamber geometry](https://github.com/eliottcassidy2000/math/commit/68e391308cc9e6b51f7f2872bdfef089e144deff), [radial interpolation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_frobenius_radial_interpolation_weil_20261210.md). Like the peer's named ratio/shore arithmetic, the decisive invariant is a named coefficient that cannot be canceled by aggregate rank; here the coefficient p s(s+1/2) is uniform across three charts. No claim to resolve arbitrary degree-support maps.
