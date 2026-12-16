# A finite index exactly prices square-root two-sided Eisenstein comparison

[Hadamard's two-sided theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aaaef1534925d54868741a80e74428854a5f737b/sources/three-point-eisenstein-two-sided-jets-height-dichotomy.md) gave a square-root/linear height dichotomy at determinant N for marked 7/349 jets. Here is the precise finite index that buys square-root height back. For example the mark (2ω,1) becomes square-root-height again at determinant **2N**, and at no smaller positive constant multiple. The price is not merely an upper bound.

Let O=Z[ω], ω²+ω+1=0. A fixed kernel mark k=(r,s) over Q(ω) is considered projectively. Clear denominators, then divide both coordinates by the generator of their common O-ideal (the Eisenstein ring is Euclidean). Assume the resulting r,s are independent over Q and primitive over O. Put J=Zr+Zs⊂O, index d=[O:J], and assume gcd(d,7·349)=1. The projective primitive normalization is canonical up to a unit and leaves d unchanged. In the named source coordinates write k0=(1,−(2+conj(ω))). Let AΔ, N be the matrices and depths from the linked two-sided theorem.

**Claim.** At a fixed determinant magnitude mN with gcd(m,7·349)=1, common matrices of height O(√N) at arbitrarily large precision exist iff m=d Norm(μ) for a nonzero μ∈O. In each permitted case one fixed integer U realizes M=AΔ U at all depths. In every other case, every comparison with that determinant and named jets has height ≥c(k)N. In particular m=1 has square-root height exactly when d=1; the least rescuing multiplier is d. This does not say that arbitrary finite corrections to the affine marking are harmless: a prescribed determinant-one comparison cannot use this extra index.

## Exact algebra in the same frame

For a map of exact kernel marks U k = λ k0, the first coordinate forces λ∈O. Both natural coordinates form a Z-basis of O, so such an integer U exists iff λO⊂J; then each row of U is uniquely determined by the two independent coordinates of k. Its determinant magnitude is [J:λO]=Norm(λ)/d.

The key equality is
```
                    {λ∈O : λO⊂J}=dO.
```
Check it locally at a rational prime q. Since (r,s)_O=O, their Z_q-span contains an O_q-unit. At an inert or ramified prime the ring O_q is local, so one of r,s is a unit. At a split prime the two residue projections are individually nonzero linear forms on the two coefficients. Each zero set is a line in F_q²; two lines do not exhaust that space. Thus at every rational prime scale the local span by the inverse of one of its units to arrange that it contains 1. Projection to the ω-coordinate then shows that this scaled span is precisely Z_q+q^e Z_q ω, where q^e is its index. An element a+bω in its conductor must have b≡0 mod q^e; multiplication by ω forces a−b≡0 mod q^e as well. Hence its conductor is q^e O_q, unaffected by scaling by a unit. Intersecting proves the equality. This calculation tracks the *module index of the actual mark*, not just common ideals or rational lines.

Thus λ=dμ gives exactly the determinant list above. For m coprime to 7 and 349, U is invertible in those local charts, carries the named kernel exactly, and does not change the image jets. Conversely a candidate M with the named image jets has columns in the same lattice, giving M=AΔ U with U integral; its kernel condition says Δ divides the Eisenstein integer L(U) from the source theorem. Unless L(U)=0, Norm(L(U)) is at least N, and the fixed-frame estimate |L(U)|≪_k ||M||/√N gives ||M||≫_k N. This is uniform in the depth pair and independent of which x- or y-coordinate realizes the local slope.

For (r,s)=(2ω,1) the span is Z+2Zω, its conductor is 2O, and U=[[0,2],[1,−2]] has determinant magnitude 2 and U k=2(1,ω−1)=2k0. For (3ω,1) the first rescue is 3N. In general the determinant multipliers survive all levels because they are prime to the two active primes; the restriction is needed for the assertion about exact local jets. The theorem gives a sharp integral defect in one explicit family and not a global shtuka height result.
