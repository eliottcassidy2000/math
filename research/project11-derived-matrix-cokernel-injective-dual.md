# The full ordinary recurrence cokernel is a finite-precision dual

This answers the question left by [Euler's adjugate thickness bound](https://github.com/eliottcassidy2000/math/blob/e23950ed9d2aee2cd4f70137a54c4ef4a19c81a0/research/euler-project11-derived-matrix-cokernel-thickness.md). One must not invert primitive Laurent polynomials on the actual ray defect. Instead, reduce at the adjugate precision and dualize the **kernel of the transposed matrix**. This is an exact description for the ordinary coefficient-shift model, not higher Witt or geometric Frobenius.

## The coefficient module is injective at finite precision

Let D be the [ordinary derived ray defect](https://github.com/eliottcassidy2000/math/blob/a059dca165ac61c7cf92ace0939d7981a81d8074/research/project11-common-invariants-derived-gluing-defect.md), F its invertible coefficient shift, R_k=(Z/p^k)[T,T^(-1)] and E_k=D/p^kD with T acting by F. Then E_k is injective as an R_k-module for every k≥1.

At k=1 this is the divisible-module criterion over the PID R_1: every nonzero Laurent scalar has a primitive lift and acts onto by [Euler's scalar theorem](https://github.com/eliottcassidy2000/math/blob/1ecce4baeb17f886fb1762cc0fa8cf83c31a978c/research/euler-project11-derived-ray-recurrence-all-polynomials.md). For the inductive step apply Baer's criterion to a map f:I→E_k, I an ideal of R_k. Put J=I∩p^(k−1)R_k. Under the identifications p^(k−1)R_k≅R_1 and E_k[p]=p^(k−1)E_k≅E_1, f|J is a map from an R_1-ideal, so extends as multiplication by the image of some d∈E_k. Subtract multiplication by d on I. The remaining map vanishes on J and lands in E_k[p^(k−1)] since p^(k−1)I⊂J. Thus it is a map from the image of I in R_(k−1) to E_(k−1), identifying the target with pE_k by multiplication by p. Induction extends the residual map, and adding the two extensions finishes. The identifications use p-torsion-freeness of D. No primitive Laurent inverse acts on E_k.

## Duality and all thickness layers

Let P be square with nonzero determinant, coefficients in the completed integral Laurent ring. Write s for the coefficient p-valuation of det P and b for the minimum coefficient p-valuation of the cofactors (adjugate 1 in size one). Set k=s−b. If k=0 the cokernel C is zero. Otherwise Euler's bound gives p^kD^m⊂P(F)D^m, so reduce P^t modulo p^k and set K=ker(P^t:R_k^m→R_k^m). Exactness of Hom into E_k now gives the canonical isomorphism
```
C = coker P(F)  ≅  Hom_(R_k)(K,E_k).
```
Concretely, a row functional on the free module restricts to K. Every functional on K extends; those vanishing on K factor through im(P^t), then extend once more to the target free module. This proves both surjectivity and the exact kernel without choosing any row or recurrence gauges.

For 0≤j<k, multiplication by p^j on the dual gives exactly the functionals vanishing on K[p^j]: factor through p^jK and extend the resulting functional from p^jK to K. Restricting to K[p^(j+1)] therefore gives
```
p^j C / p^(j+1) C ≅ Hom_(R_1)(K[p^(j+1)]/K[p^j], E_1).
```
Here K[p^0]=0. Each argument is a finite presentation over the Laurent PID R_1. Free summands give copies of E_1; a torsion factor R_1/(h) gives ker h(F) on E_1, retaining the polynomial, not just its degree.

In particular Euler's annihilation exponent is sharp. Localize the **finite coefficient presentation**, not the operator module, at all polynomials nonzero mod p. This gives the truncated DVR with residue field F_p(T); the local exponents e_i have max k by the determinant and cofactor valuations. The top layer K/K[p^(k−1)] has R_1-rank #{i:e_i=k}>0 by DVR Smith form. Hence p^(k−1)C is nonzero. The same calculation gives rank #{i:e_i>j} for the argument of the j-th dual, but may miss its Laurent torsion.

## An actual distinction with identical local exponents

Compare P^t = [[p,h],[0,p]] for h=T−1 with diag(1,p²). Both have p-local exponents (0,2). In the first case over R_2 write a kernel vector as (−hc+pd,pc). Then K[p]=pR_2×0 and pK=phR_2×0, giving K[p]/pK≅R_1/(h). Since C[p] comprises functionals vanishing on pK, whereas pC comprises those vanishing on K[p], extension and restriction give
```
C[p]/pC ≅ ker(F−1:E_1→E_1)
```
for the triangular matrix. It is nonzero: a constant 1 on the single marked ray n=p^j survives finite-support quotienting and is fixed. For the diagonal matrix C=E_2 and C[p]/pC=0. In particular these cokernels are not even isomorphic as abelian groups, although the p-local exponents agree. The omitted datum is the residual torsion in the *linked* two-layer module, not a change in its maximum thickness.
