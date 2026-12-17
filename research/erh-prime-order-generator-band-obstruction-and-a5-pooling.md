# Which zeros can pooling hide? A prime-order character test

Use the [cyclic Hecke band identity](https://github.com/eliottcassidy2000/math/blob/bd0df79a94419a08df62921cd4c1b2be06e31086/research/erh-nonsplit-chebotarev-hard-window-cyclic-hecke-band.md) in Re(s)>1/2 at a point s₀≠1. For a marked cyclic subgroup H of prime order ℓ, let n_j be the integer zero multiplicity of the Hecke factor with χ_j(σ)=ζ^j, including the trivial factor j=0. For the normalized class series z·P_(σ^a), its local logarithmic coefficient is
```
M_a = Σ_(j=0)^(ℓ−1) n_j ζ^(−aj).
```
For every generator a≠0, **M_a vanishes if and only if all n_j are equal**. In particular, every generator class using this same cyclic chart has exactly the same set of omitted singularities, even when their coefficients are different. Indeed the polynomial Σ n_j X^j, of degree at most ℓ−1, vanishes at any primitive ℓth root if and only if it is a constant multiple of 1+X+⋯+X^(ℓ−1); irreducibility follows from Eisenstein after replacing X by X+1. More generally for composite m the same statement is divisibility by Φ_m, so the vanishing test is still simultaneous for the generators, but equal multiplicities need no longer be necessary.

## The A₅ order-five pair

The two order-five classes in A₅ contain the exponents {±1} and {±2} in a common order-five chart; both centralizers have order five. An element of the normalizer inverts σ. Conjugating the cyclic factorization by this element gives L_E(s,χ)=L_E(s,χ⁻¹), so the multiplicities have form (n₀,n₁,n₂,n₂,n₁). With r=(√5−1)/2 and s=−(√5+1)/2, the two marked coefficients (after multiplying the series by five) are
```
M₁ = n₀+r n₁+s n₂,
M₂ = n₀+s n₁+r n₂.
```
Thus the pool of both classes has coefficient 2n₀−n₁−n₂, while their signed contrast has coefficient √5(n₁−n₂). Pooling can erase a nonconstant multiplicity pattern precisely when n₁+n₂=2n₀; the contrast erases it precisely when n₁=n₂. Their intersection is exactly the constant pattern. For example (1,0,2,2,0) is algebraically invisible to the pool but visible to each marked class; **no assertion that any actual zero realizes this pattern** is made.

The remaining common component is the multiplicity n₀+2n₁+2n₂ in ζ_L, by abelian factorization over the cyclic fixed field. If T denotes this multiplicity and U,V are the pooled and signed coefficients above, then
```
n₀=(T+2U)/5,
n₁=[(2T−U)/5+V/√5]/2,
n₂=[(2T−U)/5−V/√5]/2.
```
Consequently ζ_L together with **one named class** already determines the triple, since its exact coefficient in Q(√5) gives the pool and the contrast via its Galois conjugate. This is a finite valuation dictionary for the analytic band; it neither recovers a global shtuka nor proves zero separation. It makes explicit what is lost when pooling those two classes, beyond the [change in their unit-mass threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0805420248dbc9d8f7f5dcd2747562b5fc4cec45/research/erh-frobenius-class-hard-window-cyclic-boundary-transfer.md).