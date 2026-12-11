# Absolute Frobenius on the equal-characteristic Habiro test germ

This complements [Fermat's relative Frobenius calculation](https://github.com/eliottcassidy2000/math/blob/0348bed745a82b5fe970e707856272759417762a/05-knowledge/results/fermat_analytic_habiro_robba_germ_and_frobenius_ray_cokernel_20261211.md) on the Robba ring R over F_p((u)). The distinction matters: the relative Frobenius fixes u, whereas the absolute Frobenius sends both u and T to their p-th powers.

Write each germ with F_p coefficients indexed by integer lattice points (i,n) in u^i T^n. Call a point boundary-negative if i<0, or i=0 and n<0. Call a nonzero lattice point primitive if it is not divisible by p as a pair. For λ∈F_p×, every class modulo h^p−λh has a unique representative supported on primitive boundary-negative points, plus a constant if λ=1. The representative itself is an analytic Robba germ. Its coefficient at primitive v is the finite sum of λ^j times the original coefficient at p^jv. The kernel is F_p when λ=1 and zero otherwise.

For instance T⁻¹ survives for all these twists, but uT⁻¹ dies: on a sufficiently thin annulus the latter has positive Gauss valuation and admits the convergent absolute-Frobenius geometric series. Conversely u⁻¹T survives, even though the positive T part of the relative-Frobenius cokernel vanishes. The distinction is which side of the outer boundary a monomial approaches, not the sign of its T exponent alone.

## Proof with annular convergence

At a stage choose δ>0 for which the support is finite below every bound for each weight w_x(i,n)=i+nx, 0<x≤δ. This is the Laurent Gauss criterion with each F_p((u)) coefficient expanded as a u-series. It is enough to check the two endpoints of each compact subannulus. Projecting to arbitrary subsets of lattice points retains this condition.

For the boundary-positive points (the nonzero points not boundary-negative), shrink δ until all have strictly positive weight at every 0<x≤δ. For n≥0 this is automatic. For n<0, shrinking x improves the weight, and only finitely many such points have nonpositive weight at the original δ. Each has i>0, so shrinking further handles all of them. At any fixed x the positive weights now have a positive minimum. Thus the sum −Σ_{j≥0}λ^(−j−1)f_+^(p^j) converges uniformly on every compact subannulus and solves h^p−λh=f_+.

For each boundary-negative ray p^jv, choose sufficiently small x so w_x(v)<0. The support of any Robba germ on this ray is finite, since the weights tend to −∞ along it. The weighted coefficient sum is a telescoping obstruction, exactly as on a finite one-sided ray. Conversely, replace each occupied monomial on the ray by λ^j times the monomial at v. The difference is a coboundary given by the finite geometric identity
```
z^(p^j) − λ^j z = (F−λ) Σ_{k=0}^{j−1} λ^(j−1−k) z^(p^k),  z=u^i T^n.
```
Here λ is fixed by F. It remains to justify summing these reductions over all rays.

For each x, reductions from occupied boundary-negative points with n≤0 create only finitely many points: all original points of that type already have w_x≤0. For n>0, use the smaller weight x/2. Only finitely many original points have w_(x/2)≤0. Every reduction from any other point still has w_(x/2)>0 and i<0. If the reduced point has w_x≤B, it satisfies n<2B/x and −xn/2<i<0, hence lies in a finite lattice box. Thus the primitive series and all intermediate points used in the coboundary both meet the same Gauss support condition at every x. Since each ray has finite support, no coefficient receives an ill-defined infinite sum. This proves existence in the germ itself.

Uniqueness on the boundary-negative rays follows by telescoping. The constant maps by 1−λ. For the kernel, on every nonzero ray the recurrence starts at the primitive point and forces each coefficient zero, so only the constant can remain. The quotient need not reduce to finite Laurent polynomials: for example the sum of u^(−floor(sqrt(n)))T^n over positive n not divisible by p is a germ and is already primitive and boundary-negative with infinite support.

This is an additive normal form for an explicit analytic model. It is not a comparison with the solid Habiro chart or a result about the multiplicative Tate line.
