# Full integral Smith law for both cycle seams

Let h=2m≥4 be the base length and n be odd. Let M_± be the signed biadjacency matrices of the positive and negative cycle strips with the same vertical reference, and d=gcd(h,n)=gcd(m,n). Then
```
coker M_+ ≅ Z^(d−1) ⊕ Z/(n/d),
coker M_− ≅ (Z/2)^(d−1).
```
Here Z/(1) is zero. The positive seam can have determinant zero but still retain a named cyclic torsion read of the surviving quotient of the height. In the coprime case its torsion is cyclic of exact order n. The negative seam result was proved by mod-2 rank in the [reflection calculation](https://github.com/eliottcassidy2000/math/blob/e8b5f0d58b0bc09e8ba7d978a178dd7a60594379/research/koizumi-negative-cycle-fold-and-smith-defect.md); the following common integral presentation also proves the positive-seam result directly.

## Eliminate actual layers first

Let H be the full symmetric adjacency matrix on n−1 layers of the strip. Its cokernel has layer generators v_i and relations v_(i−1)+A v_i+v_(i+1)=0, where v₀=v_n=0 and A=S+S^(-1) is the cycle adjacency with seam. Each relation except the last can eliminate v_(i+1) with a unit coefficient, leaving the one matrix relation u_n(−A)v₁=0. Since n is odd, u_n(−A)=u_n(A). Thus coker H is coker u_n(A) over Z, without clearing any denominators; n=1 gives the zero cokernel on both sides.

On the integral cyclic or antiperiodic register, S is multiplication by z on Z[z]/(z^(2m)∓1), with the minus sign in the polynomial for the positive seam. The Laurent identity for u_n(z+z^(-1)) shows it is a unit power of z times S_n(z²), where S_n(t)=1+t+⋯+t^(n−1). Split coefficients into even and odd powers of z. Each summand gives the same module
```
R_±=Z[t]/(t^m∓1, S_n(t)).
```
On the other hand H is [[0,M],[M^T,0]] in the color basis, and M and M^T have the same Smith form. Since coker H comprises two copies of R_± and also two copies of coker M_±, the structure theorem gives coker M_±≅R_± as abelian groups.

## The one seam bit changes the relation ring

With positive seam, the ideal contains t^n−1=(t−1)S_n(t) and t^m−1, hence t^d−1 by the integral Euclidean difference identity for powers (no division by a nonunit). Modulo t^d−1 the polynomial S_n reduces to (n/d)S_d. Conversely t^m−1 disappears there, and the displayed relation generates the image of S_n. Multiplication by t fixes S_d in that cyclic quotient, so its ideal contributes exactly the single additive relation (n/d)(1,1,…,1). This vector is primitive before the multiplier, proving the free-rank and cyclic-torsion assertion.

With negative seam, t^m=−1 and t^n=1. Since n is odd, raising the first identity to n forces 2=0. The relation ring is therefore the same presentation in characteristic two, and t^m=1 there. Again t^d=1; n/d is odd, so S_n becomes S_d. The remaining vector space has dimension d−1. This gives all Smith entries independently of the determinant formula. It recovers both [Euler's seam-sensitive signed counts](https://github.com/eliottcassidy2000/math/blob/215bbc0e369060754f8c70a83948672240f24ede/research/koizumi-signed-cycle-exact-sign-and-gcd-recovery.md) at the level of absolute determinant when nonzero, and strictly extends them at positive-seam singular heights.

Archive transfers: [matrix composition through named ports](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) becomes exact layer elimination; [the distinct-prime hexagon and repeated-prime square](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) motivate keeping the full additive relation rather than a zero or determinant; the [marked Smith comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) distinguishes common rational deficiency from the integral torsion. Here the actual seam bit swaps a primitive cyclic relation for a characteristic-two relation.

## Compatible maps when height is enlarged

If a|b are positive odd heights, S_a divides S_b, so the **named presentations** give a natural quotient map R_±(b)→R_±(a). Write d_a=gcd(m,a), d_b=gcd(m,b), t_a=a/d_a, t_b=b/d_b. This is a map of cyclic-coordinate modules, not a claim about an arbitrary choice of Smith basis.

On the positive seam, reduction sends each of the d_b coordinate classes to its class mod d_a. The torsion generators S_(d_b), S_(d_a) are related by S_(d_b) ↦ (d_b/d_a) S_(d_a). The multiplicative factor is coprime to t_a: for each prime, any growth in v(d_b) over v(d_a) requires v(m)>v(a), which makes v(t_a)=0. Moreover t_a divides t_b. Thus the old torsion slot is hit surjectively and gains an exact kernel of order t_b/t_a. The free quotient map is also onto; the full kernel as an abelian group is
```
Z^(d_b−d_a) ⊕ Z/(t_b/t_a).
```
To see the last statement, its rank follows from surjectivity, its torsion is precisely the preceding cyclic kernel, and a finitely generated abelian group splits from its free quotient. The height multiplier b/a consequently splits as (d_b/d_a)(t_b/t_a): the first factor controls which cyclic coordinate identifications relax, while the second is the exact growth factor of the torsion order. The rank increment itself is d_b−d_a.

On the negative seam R_−(a)=F₂[t]/S_(d_a)(t) and R_−(b)=F₂[t]/S_(d_b)(t). Since d_b is odd, the larger polynomial is squarefree, and the exact named decomposition into old and genuinely new bits is the Chinese remainder splitting
```
R_−(b) ≅ R_−(a) × F₂[t]/(S_(d_b)/S_(d_a)).
```
Hence the added d_b−d_a bits can be separated equivariantly in the cyclic register, with no additional 2-primary extensions. This strengthens Euler's [positive-seam sliding-window calculation](https://github.com/eliottcassidy2000/math/blob/3ac6b7fecbece3a15f4487583b3afa1f645980a5/research/koizumi-positive-cycle-complete-smith-form.md) from a fixed-height invariant to compatible maps between all dividing heights.
