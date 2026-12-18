# Nonunit determinant clocks have slopes, not a gcd return subgroup

The [unimodular Lucas ladder](./tournament-clock-prime-power-return-exact-lucas-lifting.md) relies on invertibility at the tested prime. If the physical transfer determinant is a nonunit, valid return exponents need not be closed under gcd. The replacement is an exact slope decomposition according to the **relative valuations of trace and determinant**, followed by an ordinary unit-determinant or unit-Lucas seed only after the forced scale has been removed.

For M∈M₂(Z_ℓ) write T=tr M, D=det M, and U₀=0, U₁=1, U_(n+1)=T U_n−D U_(n−1). Then (M^n)₂₁=M₂₁ U_n(T,D) by Cayley–Hamilton. Let a=v_ℓ(T), b=v_ℓ(D) for D≠0, and add v_ℓ(M₂₁) to all the following values.

## Three slopes

1. **2a<b.** For every n≥1, v_ℓ(U_n)=(n−1)a. The leading trace term T^(n−1) has strictly smaller valuation than any term with a factor D.
2. **2a=b.** Write T=ℓ^a t and D=ℓ^(2a) δ with t,δ units. Then U_n(T,D)=ℓ^((n−1)a) U_n(t,δ). This leaves a unit-determinant-in-the-sense-of-valuation companion recurrence, for which the finite-rank and scalar-seed law below applies.
3. **2a>b.** The odd indices have exact values v_ℓ(U_(2k+1))=kb: their single determinant-only term has strictly smallest valuation. For even indices use the exact identity
```
 U_(2k)(T,D) = T D^(k−1) U_k(T²/D−2,1).
```
It follows by squaring the two characteristic roots and dividing their squares by D (hence the resulting determinant is 1). The new trace lies in Z_ℓ. Thus v_ℓ(U_(2k))=a+(k−1)b+v_ℓ(U_k(T²/D−2,1)), and the [unimodular Lucas ladder](./tournament-clock-prime-power-return-exact-lucas-lifting.md) computes the last term. In particular when T=0 the even terms vanish outright.

If D=0, U_n=T^(n−1) for n≥1 (with U₁=1 even if T=0). The strict comparisons in the first and third cases follow directly from the polynomial sum Σ_j (−D)^j binom(n−1−j,j)T^(n−1−2j); the respective extreme terms have coefficient one and every other term pays extra valuation.

## The remaining unit companion test, with arbitrary unit determinant

For δ a unit take C=[[t,−δ],[1,0]]. Modulo ℓ, the zero set of U_n is the return subgroup of the coordinate line; let r be its first positive index. Moreover C^r is scalar mod ℓ because C^r=U_r C−δ U_(r−1)I. Off multiples of r the valuation is zero. For odd ℓ the scalar-power lemma gives v_ℓ(U_(rh))=v_ℓ(U_r)+v_ℓ(h); factoring out the scalar unit needs no determinant-one assumption.

At 2 put B=C^r. For odd h the lower-left valuation is unchanged: the characteristic roots of B agree modulo 2 and the Lucas factor of odd order is a unit. B² is scalar modulo 4 since B is already scalar modulo 2. Therefore for even h the valuation is v₂(U_(2r))+v₂(h/2). These are just one or two seed measurements. The normalization in case 2 is over Z_ℓ itself, not after silently adjoining a root of the determinant.

## A simple physical loss of the return subgroup

Take M=[[ℓ,0],[1,ℓ]]. Its determinant is nonzero but nonunit, and (M^n)₂₁=nℓ^(n−1). Modulo ℓ², exponents 3 and 4 both return while their gcd 1 does not. The failure therefore occurs even for a rationally invertible transfer; integral invertibility is the essential hypothesis. The formula records how fast depth accumulates, rather than attempting to repair this failed gcd by forgetting the height scale. It is a local comparison of a single marked entry, not an arithmetic Frobenius construction.
