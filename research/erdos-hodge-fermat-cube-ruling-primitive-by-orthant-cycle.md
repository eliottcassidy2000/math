# The Fermat sextic ruling difference is primitive

This resolves the 3-primary ambiguity in the [Fermat eight-plane projection](./littlewood-hodge-fermat-cube-ruling-eight-plane-projection.md). Its marked geometry comes from the earlier [dual-plane certificate](./hodge-eight-planes-fermat-dual-plane-certificate.md), but the missing integral test class is not a plane. It is an explicit oriented orthant cycle. This calculation is on the smooth complex Fermat fiber, not the characteristic-zero eight-plane deformation.

## The missing test has pairing two

More generally let X⊂P^(2r+1) be the complex Fermat hypersurface of degree 2m, with r≥1, and let Q be the smooth quadric of the same dimension 2r. The coordinatewise m-th power map f:X→Q is finite. Put D=f*(α−β) for the two middle ruling classes on Q. In the affine charts x₀=u₀=1, rescale x_i by a fixed c with c^(2m)=−1 and u_i by c^m. Then f is
```
Σ z_i^(2m)=1  →  Σ w_i²=1,         w_i=z_i^m   (1≤i≤2r+1).
```
In the source let Δ be the closed positive real orthant of this equation, oriented by the simplex coordinates z_i^(2m). It is a topological 2r-simplex with faces z_i=0. For each i let g_i multiply z_i by a primitive (2m)-th root of unity. Build the integral chain
```
C = (1−g₁)(1−g₂)···(1−g_(2r+1)) Δ.
```
Every face is fixed by its corresponding g_i, so ∂C=0. The target map intertwines each g_i with coordinate reflection. On Δ it is an orientation-compatible homeomorphism onto the positive spherical orthant. Thus f_*C is the entire sphere S^(2r) with its fundamental orientation, up to one sign: each reflected orthant occurs once and the coefficient is its reflection sign. In particular there is no m-power factor in this pushforward.

Inside projective Q this sphere is disjoint from the hyperplane at infinity, so its class lies in the line Z(α−β). It has self-intersection of absolute value two: multiplication by i identifies its real tangent with its normal bundle in the affine complex quadric, and the tangent Euler number is two. The ruling difference itself has self-intersection of absolute value two by the usual middle quadric pairing. Hence the sphere represents ±(α−β), not a nontrivial multiple. The projection formula gives **|D·C|=2**.

## Integral divisibility and the marked denominator

A standard matching r-plane on X restricts to a coordinatewise m-th-power map of degree m^r onto a ruling plane, so |D·P|=m^r. Therefore the divisibility of D in the free integral middle lattice divides gcd(2,m^r). When m is odd this proves primitivity. When m is even, α+β=h_Q^r gives D=2f*α−m^r h_X^r, exhibiting an integral algebraic half. Thus the exact divisibility is gcd(2,m^r) in all cases covered.

For the Fermat sextic fourfold (m=3,r=2), the two explicit pairings are 2 and 9. A signed integer combination of C and a standard plane even pairs to 1 (use 9−4·2). In particular D/54 has **exact integral denominator 54**, and the integral lattice on the rational D line is ZD. The eight-plane sign projection retains its rational Gram ss^T/6 and now has no unknown 3-primary rescaling. This is the promised non-plane test of the projector's *target line*. It does not compute the integral image of the Dwork modification correspondence on a non-Fermat fiber, nor settle the marked deformation's residue problem.

The same mechanism is a useful contrast to the [primitive exterior Prym split](./erdos-hodge-dwork-prym-primitive-exterior-mark.md): the integral statement is decided by a complementary test whose pairing is invisible to the whole original family of marked planes, not by increasing the number of planes of that same type.

## The full two-dimensional pullback lattice, in every even degree

Write H=h_X^r, N=m^r, A=f*α and B=f*β, so A+B=NH and A−B=D. Testing a rational combination aH+bD against the orthant cycle and planes from *both* rulings forces 2b∈Z and a±Nb∈Z. These conditions are also sufficient, because they express the class in explicit integral algebraic bases: for odd N the basis is (H,A), and for even N it is (H,D/2). Thus the pullback lattice ZA+ZB has exact saturation quotient Z/N in either parity. The primitive orthogonal generators are H and D/gcd(2,N); together they have index two in the saturation for odd m and index one for even m. At m=3,r=2 this agrees with [Littlewood's independent Fermat saturation calculation](./littlewood-hodge-fermat-cube-ruling-eight-plane-projection.md), and the real-sphere test agrees with [Riemann's](./riemann-hodge-fermat-cube-ruling-integral-scale-real-sphere.md). The alternating orthants make the argument work for even m too, when the real power map itself does not preserve signs.
