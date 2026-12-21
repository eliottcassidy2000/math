# A finite facial-reduction test returns the exact rank overflow of an optimal tie circuit

[Shannon's optimal positive-tie circuit test](https://github.com/eliottcassidy2000/math/blob/da521f6e94b4e69e42dd62b9025615dc8bf86497/research/shannon-space-reason-optimal-positive-tie-circuit-and-exposure.md) reduces the singular semidefinite case to a kernel Gram block A and a linear map x(A), with the remaining exact condition x(A)∈im A. [Euclid's corank-two criterion](https://github.com/eliottcassidy2000/math/blob/3460c23daabb706b3d85db589f2678a6f9435f60/research/euclid-positive-tie-corank-two-complete-determinant-test.md) eliminates the nonlinear condition once rank-one lifts have been excluded. Here is a version in **every exposure corank**, returning not just a decision but the largest feasible additional rank. It applies [Borwein–Wolkowicz facial reduction](https://www.cambridge.org/core/journals/journal-of-the-australian-mathematical-society/article/facial-reduction-for-a-coneconvex-programming-problem/85C75A34C9648D904D77E85501C3E3D4) with one important addition: **recompute the range equations after each change of face**.

## The iteration

Let K be the original affine kernel. Start with E=ker C for the signed semidefinite exposure C. On every U⊆E define
```
B_U : Sym(U) → K/U,       B_U(A)=x(A) mod U,
V_U = (ker B_U)^⊥ in Sym(U) under trace pairing.
```
Interpret A on U by extending it by zero. The circuit consistency equation is automatic since U⊆ker C. Start at U=E and repeat:

1. If U=0, there is no rank overflow. If signed lifts all pass and dim U=1, there is also no overflow: the only remaining nonzero block would have rank one.
2. If ker B_U contains a matrix positive definite on U, stop: the **maximum** rank overflow is dim U.
3. Otherwise choose **any** nonzero positive semidefinite matrix M in V_U and replace U by U∩ker M. Return to step 1.

This uses only linear-space semidefinite alternatives, not a polynomial system with a moving image. There are at most dim E strict face reductions. For corank three, after signed lifts pass, at most **one 3×3 alternative** is needed: a dual matrix of rank ≥2 forces success immediately; one of rank 1 leaves a plane for the **recomputed** Euclid determinant test. This does not posit that the dual witness can always be chosen rational or that approximate numerics alone are a certificate.

## Proof

Every genuinely feasible A at a stage is nonnegative, has image contained in U, and must have B_U(A)=0 because x(A) belongs to its actual image. The strict semidefinite alternative says either ker B_U meets the open positive definite cone or its orthogonal subspace contains a nonzero positive semidefinite matrix; the alternatives are exclusive. This follows by separating the subspace from the open cone and testing the resulting functional on rank-one limits. In the dual case trace(MA)=0 implies im A⊆ker M, since both matrices are nonnegative. So the replacement loses **no** feasible lift. It is essential to impose the new range equations x(A) mod (U∩ker M)=0 at the next stage; the old equations only pinned x to the larger subspace.

In the primal case a positive-definite A on U has im A=U, so B_U(A)=0 is the exact range condition. The block extends to a positive semidefinite Gram matrix by picking its h-diagonal large enough for the Schur complement and choosing the other complement coordinates independently. If strict comparisons were recorded, add a sufficiently small positive multiple of this lift to the intended Gram matrix G; ties persist and strict signs do not change. For sums of PSD matrices, the kernels intersect. On K=ker G, the lift's kernel is the kernel of its restriction A (the PSD zero-quadratic implication). Thus the perturbed rank is rank G+dim U. No lift can gain more at that stage because all surviving A are supported on U. In particular the feasible image span is intrinsic: when the positive branch stops, it equals that terminal U. If the signed-lift shortcut stops on a line with no feasible lift, the feasible image span is zero, not the leftover line.

## A small check that range equations must be recomputed

This is an abstract linear range-model example, not a claim of a realized Moore or dyadic tie record. Take K=R⁴, initial E=span(e₁,e₂,e₃) and x(A)=(A₂₂,0,A₁₁,A₃₃). The first range equations force A₃₃=0, leaving a plane with many positive-definite blocks. But its new range equations force A₁₁=0, leaving only the e₂-line; then A₂₂ must also vanish. Hence no nonzero lift exists, even though freezing the range equations after the first face reduction would have reported a surviving rank-two block. This illustrates the difference between the fixed plane in the determinant criterion and a correctly updated exposed plane.

The test audits a specified optimal positive-tie record. It does not construct a 1,730-tie Moore record or decide existence of the graph.
