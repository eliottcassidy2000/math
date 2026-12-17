# A stationary Skolem torus minimum has a quadratic–quartic witness neighborhood

The [stationary-negative-witness transfer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f77e97a9e38968967cf27f6287ea6e1c45a4babe/sources/skolem-stable-torus-stationary-negative-witness-square-root-precision.md) improves the precision in the source’s fixed torus fiber from linear to square root of the negative margin. When the tangent Hessian has a kernel, the same relation-preserving transfer distinguishes **quadratic directions** from **quartic directions**. This does not change the global Skolem input.

Use the same relation torus, a minimum z_* of f(z)=Re Σ c_i z_i, negative margin η, and coefficient mass M=Σ|c_i|. Use principal angles θ for a nearby orbit point, with the same relation guard as in the cited result so θ lies in the tangent space L=ker B. Let Q be the Hessian of the real function g(θ)=f(z_* exp(iθ)) on L, and split θ into orthogonal parts u and v, with v∈ker Q and u⊥ker Q. Put a=‖u‖₂, b=‖v‖₂. For a+b≤1:
```
f(z_* exp(iθ)) − f(z_*) ≤ 2M(a²+b⁴).
```
In particular the simultaneous restrictions a≤(η/(8M))^(1/2), b≤(η/(8M))^(1/4), and a+b≤1 certify negativity. The window is larger in Hessian-null directions without weakening the transverse precision.

## Why a mixed cubic cannot spoil the box

The quadratic term is at most M a²/2, since the Hessian vanishes on v and its operator norm is at most M. For any v in the kernel the first and second derivatives of g(tv) vanish at zero. Since zero is a two-sided minimum, the third derivative must vanish too: otherwise the cubic has opposite signs on opposite sides. This eliminates the purely null cubic. Each mixed multilinear derivative is bounded by M times the product of the Euclidean lengths, directly from the character sum. Thus the cubic Taylor term is bounded above by
```
(M/6)(a³+3a²b+3ab²) ≤ (M/6)(3a² + 3(a²+b⁴)/2).
```
The remainder is at most M(a+b)^4/24≤M(a²+b⁴)/3, using (a+b)^4≤8(a⁴+b⁴) and a≤1. Summing gives the claimed bound. In particular the mixed term ab² fits in the same box, so merely testing the Taylor expansion separately on the two axes is unnecessary.

Both orders are attained simultaneously by 1−cos x+(1−cos y)^2−η. This is a real linear combination of the marked characters 1, exp(ix), exp(iy), exp(2iy), with exact relation linking the last two. At the minimum the x direction genuinely costs x² and the y direction costs y⁴. Dropping the relation can invalidate the cubic argument in exactly the same way it invalidates the stationary quadratic argument.

If the *whole* tangent Hessian vanishes, an isotropic chord request δ=O((η/M)^(1/4)/√n) suffices: the principal-angle bound converts δ to Euclidean length ≤π√n·δ/2, subject to the original relation norm guard. Then the original a^4 Fourier-frequency rule loses only one power of M/η at fixed dimension and relations, rather than two. If the Hessian has positive rank, the source's existing isotropic approximation does **not** imply this further exponent improvement; an anisotropic orbit approximation or averaging argument would be needed to exploit the wider null box. This is a conditional witness improvement on a particular fiber, with no uniform control of margin, curvature rank, or progression.
