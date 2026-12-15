# Every matched-flag Smith factor from a twisted cyclic shift

In the [matched flag's group-ring presentation](https://github.com/eliottcassidy2000/math/blob/81880b43cc866991e07f87e4895bc49ad49ba686/research/scalar-angular-matched-flag-group-ring-smith.md), let m=t−2, q=p^m, Q=q/p and D=r−2. The displayed small multiplication blocks split further by residue class modulo p of the power of Z. Each becomes multiplication in a totally ramified cyclotomic DVR, so the **entire Smith list inside the matched flag** is explicit at every t.

For each tuple k=(k₁,…,k_D), all k_i in [0,q−1], put
```
V(k)=Σ_i Σ_(h=1)^(k_i) p^v_p(h) = Q A + R,   0≤R<Q.
```
In units of the valuation of ζ_p−1, its normalized multiplication block contributes p(Q−R) exponents A and pR exponents A+1. Restoring the common p^D Gauss scalar adds D(p−1)+(p−1−j) to each exponent in the convention of the linked note. If the coefficient field used for the marked flag has uniformizer ζ_(p^c)−1, multiply this entire list by p^(c−1). At t=3, Q=1, and the formula reduces to the previously known list.

## Twisted rotation, then descent before base change

Let O be the coefficient ring of the flag, containing ξ and ω=ξ^p of order q. In R₀=O[Z]/(Z^q−1) put θ=ω Z^p. Multiplication by a polynomial in θ preserves each summand with powers Z^(r+ph), fixed 0≤r<p. The powers 1,θ,…,θ^(Q−1) on that summand form an O-basis (each differs from the corresponding Z^(ph) by a unit). In this basis θ is the companion operator for U^Q−ω^Q. Crucially ω^Q has order p. Thus the operator is obtained by scalar extension from
```
O₀[U]/(U^Q−ζ_p),  O₀=Z_p[ζ_p], ζ_p=ω^Q.
```
This algebra is exactly O₁=Z_p[ζ_q]. Indeed shifting U by one gives an Eisenstein polynomial: the interior binomial coefficients of Q=p^(m−1) are divisible by p and the constant 1−ζ_p is a uniformizer of O₀. The case Q=1 is immediate. Equivalently O₀ and O₁ are the full local cyclotomic integer rings; the displayed basis has rank Q. Base extension to O can split the polynomial, but the Smith diagonal of this descended multiplication matrix remains valid after base extension, with the corresponding valuation scaling.

The product defining the block evaluates in O₁ to a unit times (ζ_q−1)^V, since 1−ζ_q^h has that valuation p^v_p(h) for 1≤h<q. Units of O₁ are invertible multiplication operators. The quotient by the block is therefore O₁/(π₁^V) as an O₀-module. Multiplying by the uniformizer π₀ of O₀ is equivalent to multiplying by π₁^Q, so the successive π₀ layers of the quotient have dimensions Q for the first A layers and R for the next. Its Smith list is Q−R copies of A and R copies of A+1, allowing unit factors. Repeat p times for the p residue classes of the shift. This proves the formula.

For example p=3, t=4 gives q=9, Q=3. In one coordinate the first normal block weights V(k) run 0,1,2,5,6,7,10,11,12. The k=3 block with V=5 has three exponents 1 and six exponents 2 in ζ₃−1 units. The unit-rank check agrees term by term with the earlier formula: p·max(0,Q−V)=max(0,q−pV).

This is an integral calculation **within** the matched Fourier flag. It does not assert an integral flag splitting of the original angular matrix or a projective Lean lift.
