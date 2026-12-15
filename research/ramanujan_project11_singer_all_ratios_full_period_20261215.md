# Every independent coefficient ratio has full Singer projective period

This extends the [Singer arbitrary-mask one-hidden-line theorem](https://github.com/eliottcassidy2000/math/commit/2e4d45264fc0a560d9193037fea475ba87826933) in the two-copy direction. For the coefficient space U of the [Singer construction](https://github.com/eliottcassidy2000/math/commit/5504ba8b164a3191335214f6761e1166cbd036af), every ratio of two F_q-independent elements has exact q-Frobenius period n=(q^r−1)/(q−1). Thus two distinct projective phases give full descent after *any* rational rank-two projection, but give zero after any rational projection of rank at least three. Repeating a phase modulo n gives proportional copies and no descent at rank at least two.

**Coefficient-ratio proof.** Identify the F_q space U with E=F_(q^r) via x↦u_x, so u_x^q=u_(αx) for primitive α∈E. Work over a common overfield containing E and the coefficients. The unique interpolation
```
u_x = Σ_(j=0..r−1) c_j x^(q^j)
```
exists because the q-linear polynomial evaluation map on an F_q-basis of E is a nonsingular Moore matrix. Covariance gives c_(j−1)^q=c_j α^(q^j), cyclically in j, so none of the c_j is zero.

Suppose the ratio u_(bx)/u_x with b not in F_q is fixed by q^a-Frobenius. Applying all Frobenius powers moves x through E*, so the polynomial identity
```
u_(α^a b x) u_x − u_(b x) u_(α^a x) = 0
```
then holds at every x∈E. Diagonal coefficients cancel. Each off-diagonal monomial x^(q^i+q^j), i<j, has a distinct exponent strictly below q^r. Its coefficient is
```
c_i c_j (b^(q^i)−b^(q^j)) ((α^a)^(q^i)−(α^a)^(q^j)).
```
At (i,j)=(0,1), the first difference is nonzero. Hence α^a∈F_q, i.e. n divides a. Conversely then u_(α^a x)=α^a u_x and all ratios are fixed. This proves the exact period without a distribution of witnesses.

**Projected two-copy test.** A base-field linear read of rank s corresponds to an s-dimensional coefficient subspace V⊂U. Two distinct phases have a nonzero 2-by-2 minor on every independent pair in V by the ratio theorem. At s=2 they span the whole base-defined visible plane. At s>=3 a nonzero base-field row in their span would represent a nonzero F_q-linear functional on V. Its kernel has dimension at least two. Taking two independent elements of the kernel gives an invertible 2-by-2 system forcing both combination coefficients to vanish, a contradiction. This is the two-copy counterpart to [the heavy-line joint test](https://github.com/eliottcassidy2000/absolute-shtuka/commit/d0b26a9a404605126f7078977a4fc63e63eac745): an effective Singer stride never has the scalar-line overlap needed for a rank-three projected descent.

At binary rank four (ambient degree 15), the roots of X^16+X²+X give sixteen coefficient points. Enumerating all 210 ordered independent nonzero pairs at each of the 14 nonidentity phases gives zero dependent pairs (2,940 checks). The theorem is for the model Singer module and arbitrary fixed rational projections, not for the released Lean coefficients or an integral lift.
