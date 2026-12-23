# Complete classification of normalized planar Keller maps with three nonlinear homogeneous layers
Session 052: [pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000052-one-way-actions-not-enough/README.md) only; independent pure algebra.

**Theorem.** Over C, any normalized planar polynomial map with constant Jacobian determinant one and exactly three nonzero homogeneous nonlinear layers is linearly conjugate either to a shear or to the composition of two transverse quadratic shears
F(x,y)=(x+a y², y+u(x+a y²)²), au≠0.
In particular every such map is invertible. The same is true with at most three nonlinear layers by the previous two-layer theorem. This is not the unrestricted planar Jacobian conjecture; no priority claim.

By [050](https://github.com/eliottcassidy2000/math/commit/74d45da4672409c41eaff063b3f9130691dcf991) and [051](https://github.com/eliottcassidy2000/math/commit/caf490956390ede5ef29343da672959ac1c4f8bf), the only remaining nonshear pattern has shifts (r,2r,3r). Set d=r+1,e=2r+1,f=3r+1. Write F=id+H+K+L, with degrees d,e,f, and use a linear conjugacy to get L=(0,P) because det DL=0. The equations are
div H=0; div K+det DH=0; div L+C(H,K)=0; det DK+{h1,P}=0; {k1,P}=0,
where C is the polarized determinant, H=(h1,h2), K=(k1,k2).

## 1. The middle layer must be vertical
Suppose k1≠0. Since gcd(e,f)=1, the last bracket forces k1=b M^e,P=c M^f, bc≠0, M linear. Put lambda=cf/(be).

If M is not proportional to x, conjugate by (x,y)↦(x,M), absorbing nonzero scales in b,c. Thus k1=b y^e,P=c y^f. The det DK equation gives k2=lambda y^r h1+V y^e. Write h1=y^d A(z),h2=y^d B(z),z=x/y. From div L+C(H,K)=0, cancel y^(3r):
lambda r A A'+Ve A'−be B'+cf=0.
Integrate to obtain B=(V/b)A+D0 A²+lambda z+D, D0=lambda r/(2be)≠0.
Meanwhile det DH=d(A'B−AB')y^(2r), and div K+det DH=0 gives
−dD0 A² A'+lambda r (z A'+A)+dD A'+Ve=0.
If deg A=m≥1, the first term has degree 3m−1>m and cannot cancel. Thus A is constant, but div H=A'+dB−zB'=0 contradicts the nonzero coefficient r lambda of z. This case is impossible.

If M is proportional to x, normalize k1=b x^e,P=c x^f. Then k2=lambda x^r h1+V x^e. Let h1=x^d A(z),h2=x^d B(z),z=y/x. Since div L=0, C(H,K)=0 gives
(lambda r A+Ve) A'+be(dA−zA')=0.
If deg A=m≥2, the degree 2m−1 term is isolated. If m=0, A=0, and div K=be x^(2r) cannot be canceled by det DH=0. If m=1, write A=a z+A0, a≠0; comparing z coefficients gives a=−be/lambda. Then div K=(be+lambda a)x^(2r)=0, so det DH=div H=0, forcing H a homogeneous shear. But its first component x^(d−1)(a y+A0 x) is not a pure power of a linear form (two distinct factors). Contradiction.

## 2. Vertical K
Now k1=0. If h1=0, triangularity forces a shear. Otherwise det DK=0 implies {h1,P}=0. Since gcd(d,f)=gcd(d,2), either h1=a M^d, P=c M^f with one linear form M, or d=2m even and h1=a q^m,P=c q^(f/2) with a nonsquare binary quadratic q.

### Linear form
If M=x, div L=0 and C(H,K)=h1_x k2_y=0 force div K=0. Then det DH=0 and div H=0; H is a homogeneous shear, but h1=a x^d is incompatible with trace zero for a shear (the output direction must be annihilated by x).

Otherwise conjugate to M=y, so h1=a y^d,P=c y^f. The trace equations yield h2=U x^d, k2=a U d x^(d−1)y^d+V x^e. Now div L+C(H,K)=0 is
cf y^(3r)−a²U d²(d−1)x^(d−2)y^(2d−1)−a V d e x^(e−1)y^(d−1)=0.
If d>2 the pure y monomial is isolated, impossible. For d=2, V=0,c=a²U. The resulting map is exactly the displayed quadratic composition with u=U, which is invertible by reversing the shears. Direct substitution verifies Jacobian one.

### Nonsquare quadratic
Over C a nonsquare binary quadratic has two distinct linear factors. Let d=2m,r=2m−1. From div L+{h1,k2}=0 we get {q,k2}=−C q^r q_y, where C=cf/(ad)≠0. Since {q,x q^r}=−q_y q^r, and a homogeneous odd-degree polynomial commuting with q is zero by homogeneous dependence, k2=C x q^r. The equation div K+det DH=0 and div H=0 now imply
h2_x=−am q^(m−1) q_x²/q_y + Cr/(am) x q^(m−1).
Because q nondegenerate, its two partials are nonproportional linear forms. Polynomiality requires q_y to divide q (or is immediately impossible for m=1). This forces q=A x²+Bxy, B≠0: coefficient y² vanishes since a linear factor q_y dividing q is repeated as a root of the quadratic in y unless the y² coefficient is zero. More directly if q_y is not proportional to x, its vanishing in q gives a nonzero multiple of x² by nonzero discriminant. Conjugate by (x,y)↦(x,Ax+By); redo the equations with q=xy, new constants. Then
h2_x=−am x^(m−2)y^(m+1)+Cr/(am)x^m y^(m−1).
For m=1 this is nonpolynomial. For m≥2 integrate in x:
h2=−am/(m−1)x^(m−1)y^(m+1)+Cr/[am(m+1)]x^(m+1)y^(m−1)+U y^(2m).
The coefficient of x^(m−1)y^m in div H is am[1−(m+1)/(m−1)]≠0. Contradiction. All cases exhausted.

## Structural bridges
The exact exponent separation replaces a rank heuristic, like the peer's all-choice mate-core obstruction in the Andrica discussion. The archive roots are the two-degree shear theorem, three-line Frobenius resonance, radial interpolation (all linked by 050). The new result isolates one explicit noncommuting quadratic composition as the entire nonshear family at this sparsity; extending to four layers would require new coupled degree resonances.
