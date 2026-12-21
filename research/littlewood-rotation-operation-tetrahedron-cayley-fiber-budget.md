# The operation tetrahedron on an actual ordinary-Aut carry

The [parity-routed tetrahedron](operation-tetrahedron-dyadic-sheet-collisions.md) reads two named legs through their sum and product. The [Pythagorean operation map](../05-knowledge/results/harmonic_sphere_corner_tetrahedron_20261207/README.md) transports multiplication by a half-angle coordinate, while its four sign readings separate mixed information. Both moves can be used on the actual [second ordinary Aut center](automorphism-tower-perfect-rotation-second-center-splits.md), with separate tests for chart effects and lost information.

Let p be odd, T≥e≥2, δ=e−1, d=p^δ, R=Z/p^T, and A=Z/p^(T+δ). On the calculated central factor, the parameter k∈R represents a central automorphism, not a fresh mark. Its scalar character on the prior abelianization is U(k)=1+dk in A. Its actual composition in R is
```
k ⋆ l = k+l+dkl,   U(k ⋆ l)=U(k)U(l).
```
This supplies four marks (f,+,*,g) in a concrete sense: retain the named parameters f=k,g=l, read their additive sum, and read the product **of their unit lifts**. Integer powers of the unit are repeated composition; they introduce no new coordinate. In particular the full unit character of a single marked leg is injective, so reading that character again is not a fourth independent operation.

## The Pythagorean chart moves the first nonlinear digit

Set
```
X(k) = k/(2+dk) in R,
d X(k) = (U(k)−1)/(U(k)+1) in A.
```
The inverse is k=2X/(1−dX) in R. The Cayley slope is the split-norm version of the archived Pythagorean half-angle coordinate: the pair ((U+U⁻¹)/2,(U−U⁻¹)/2) has norm c²−s²=1, and s/(c+1)=(U−1)/(U+1). Using the norm-one circle instead changes the sign in the tangent-sum denominator. This is not an identification of a rational triangle with a group extension.

In the normalized slope coordinate the actual product has chart
```
X ⊞ Y = (X+Y)/(1+d²XY),
(X ⊞ Y)−X−Y = −d² XY(X+Y)/(1+d² XY).
```
The nonlinear depth is exactly 2δ for unit X,Y,X+Y when 2δ<T, and the chart is exactly additive throughout the visible ring when 2δ≥T. In the original k-chart the mixed term dkl already shows at δ (take k=l=1). So the first nonlinear digit doubles under an invertible change of reading; it cannot be the intrinsic hidden fourth vertex. The exact scalar order and the two-rung split are not changed by this chart.

## Exact budget when both joint reads forget the named legs

Keep just s=k+l and h=k⋆l in R. Put N=T−δ and r=(k−l)/2. Then the two reads determine
```
r² ≡ s²/4 − (h−s)/d mod p^N,
k=s/2+r, l=s/2−r.
```
The division means the unique quotient mod p^N; fixed s imposes no further constraint in R. For the zero square residue there are p^(δ+floor(N/2)) ordered lifts. A nonzero square of valuation 2j<N has exactly 2p^(δ+j) ordered lifts. Impossible residues have no lifts. To verify this: if r²=0 mod p^N then r is any multiple of p^ceil(N/2). Otherwise r=p^j v with v a unit. The remaining square equation mod p^(N−2j) has two roots, each with p^j lifts to the available unit precision; there are a further p^δ lifts in R. For odd p, lifting the two unit roots is unique at every digit by the nonzero derivative 2v. The only fixed point of exchanging named legs is r=0, which occurs in the zero fiber.

The worst ordered ambiguity is p^(δ+N/2) for even N and 2p^(δ+(N−1)/2) for odd N. Keeping a sign alone is generally not enough. For p=3,T=5,e=3 (δ=2, N=3), the read s=0,h=−81 gives r²=9 mod 27 and leaves 54 ordered pairs, or 27 unordered pairs. Here the original mixed term starts at depth two, the normalized Cayley correction starts at depth four, and neither digit count is the 54-way fiber. The old parity-routed dyadic one-bit repair cannot be imported unchanged.

This is a two-input information calculation on the **actual** central-factor law at one rung. It does not make the two arithmetic observations canonical on every new tower group, recover those legs from a conjugacy class alone, or yield a repeatable countdown. The associated second-step center split remains unchanged, and later Hom shears from its complement remain a separate test.