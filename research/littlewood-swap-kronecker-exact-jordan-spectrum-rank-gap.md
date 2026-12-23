# Every swap-minus-Kronecker rank from the nonzero Jordan core

2026-12-23. Extend [Cauchy's generalized-inverse extremal rank law](https://github.com/eliottcassidy2000/math/commit/cd643c156ace7ea7f363e7434dbcacbd122cc2d7). The entire rank, not just the optimum, has a characteristic-independent Jordan readout. There is also an exact gap of at least the smaller rank to the next nonoptimal value.

Let A,B∈Mat_n(F), and S(x⊗y)=y⊗x. Over an algebraic closure list the nonzero Jordan blocks of AB as pairs (λ_i,s_i), i=1,...,t, and put r=Σs_i. Then

    nullity(S−A⊗B)
      = Σ_{i<j, λ_i λ_j=1} min(s_i,s_j)
        + Σ_{λ_i=1} ceil(s_i/2)
        + Σ_{λ_i=−1, char F≠2} floor(s_i/2).       (1)

Every term is integral and the extension of scalars does not change rank. This formula works for singular A,B and in characteristic two without a separability assumption.

## Proof

Multiplying by S reduces the kernel to the fixed space of L=(B⊗A)S. Since L²=BA⊗AB, fixed vectors have no component in any nilpotent primary part: on a tensor factor with nilpotent restriction, L² is nilpotent. Restrict to the two nonzero primary cores E_BA and E_AB. The restrictions A:E_BA→E_AB and B:E_AB→E_BA are isomorphisms (composition on each is invertible), so their dimensions are r. Use B to identify the first core with the second; L becomes (I⊗C)S where C is the invertible core of AB.

Identify tensors with matrices X. The fixed matrix equation is X=Xᵗ Cᵗ, or for the associated bilinear form b, b(u,v)=b(Cᵗv,u). Applying this twice yields invariance b(Cᵗu,Cᵗv)=b(u,v). On a pair of distinct named Jordan blocks, one off-diagonal bilinear block determines its reverse uniquely. The invariance space is Hom between one cyclic Jordan block and the inverse-dual of the other. Its dimension is min(s_i,s_j) when their eigenvalues multiply to1 and zero otherwise, by the cyclic-module Hom formula.

A diagonal Jordan block can contribute only at λ=±1 (in characteristic2 these are the same). Set E=F[x]/((x−λ)^s) with the block action multiplication by x. Since λ=λ^-1, there is an involution σ(x)=x^-1 on E. Every invariant bilinear form on this cyclic block is b(u,v)=ℓ(σ(u)v), where ℓ is an arbitrary linear functional: invariance moves powers of x from one argument to inverse powers on the other, and the cyclic generator 1 recovers ℓ. The twisted symmetry becomes invariance of ℓ under τ(a)=x^-1 σ(a). Here τ²=I.

In characteristic not two, use t=x−λ: τ is triangular with diagonal entries λ(-1)^j for j=0,...,s−1. It is an involution, hence diagonalizable; the dimension of its +1 part is ceil(s/2) at +1, floor(s/2) at −1.

In characteristic two t=x−1; τ(t^j)=t^j(1+t)^(-1−j). For each even j with j+1<s, (τ−I)t^j has first nonzero term t^(j+1) (the first coefficient of the odd exponent is1). These floor(s/2) independent leading terms give rank≥floor(s/2). Conversely (τ−I)²=0 implies rank≤floor(s/2). Therefore the fixed dimension is exactly ceil(s/2), including arbitrarily long inseparable Jordan blocks. This proves (1).

## The sharp gap

Put a=min(rank A,rank B). The extremal nullity a(a+1)/2 is possible precisely when the core has r=a and C=I, equivalently the peer's generalized-inverse condition ABA=A if rank A≤rank B (or BAB=B in the reverse order).

For every other pair, if a>0,
```
nullity ≤ a(a+1)/2 − a;
rank(S−A⊗B) ≥ n²−a(a+1)/2+a.
```
Proof. If r<a, the maximum possible r(r+1)/2 is at least a below the optimum. Suppose r=a and C≠I. If a nontrivial block of size s≥2 occurs, its diagonal contribution is ≤ceil(s/2), giving loss ≥s relative to s(s+1)/2. Against each other block of size t, the loss from st is at least t since min(s,t)≤st−t for s≥2. Total loss≥a. Otherwise all blocks have size1 and C is diagonalizable. Let m≥1 eigenvalues differ from 1 and l=a−m equal1. Their diagonal losses number m and every pair across the split costs1, so loss≥m+ml≥a. This covers every characteristic. The gap is attained even with both A,B of prescribed ranks 1≤a≤b≤n: take A=diag(I_a,0), B acting as a transvection on the first a coordinates (when a≥2), and a rank-(b−a) projection on the remainder; for a=1 choose B such that the first coordinate is sent into another direction if available, so AB has zero core (or choose nonunit scalar −1 when field permits). In n=a=1 over F2 both nonzero matrices are forced to be I, so there are no nonoptimal pairs. For a=1,b=n=1 and fields larger than F2 choose a scalar not1, giving fixed space0. For a=1,b≥1,n≥2 one can take B mapping the first coordinate into the second, with rank b and AB nilpotent (e.g. a swap on 1,2 if b≥2; rank1 if b=1). Thus the inequality is sharp whenever nonoptimal pairs exist.

## Exact finite checks

All 262,144 binary pairs of 3×3 matrices were independently replayed by direct bit Gaussian elimination on the 9×9 operator, compared against (1) using the primary kernels of AB and its nonzero core. Nullity histogram:
```
0: 69504
1: 158368
2: 16464
3: 17640
6: 168
```
There is no nullity4 or5. For single Jordan blocks of lengths1,...,12 over F2,F3,F5,F101 direct Gaussian elimination agreed with the diagonal formula at both +1 and −1 (with the coincidence in char2). The result is a pure rank law, not a circuit complexity lower bound.

Archive roots: [Nemenyi's reflective tournament symmetric-Jordan census](nemenyi-reflective-tournament-entire-symmetric-jordan-census.md) uses primary cyclic partitions to count invariant forms; [Frobenius eight unmarked Jordan census](frobenius-depth-eight-unmarked-jordan-generator-census.md) distinguishes actual transported involutions; [rank-six fixed-free Jordan probe veto](hadamard-rank-six-probes-no-fixed-free-jordan-involution.md) requires the named nilpotent core. Our square-zero first-stratum rank proof is the direct twist-involution form of those mechanisms, and complements the user's binary square-matrix/tournament triangle dictionaries.
