# Delete exceptional folded carry pairs by their product-harmonic mass

Fix one switch sector of the folded two-mark twin-prime measure w_X on addresses (a,b), as in the [product-reference comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/b81d4aa9139262b7b695e25d21d163f2760b106d/abstract-concepts/hardy-littlewood-folded-address-mutual-information.md). Let Q_X be its product harmonic reference law, not the product of the actual marginals. If j coordinates are switched, **every set E_X of addresses**, allowed to change arbitrarily with X, obeys
```
w_X(E_X) ≪ (log X)^(-1) + Q_X(E_X)^(1/(3+j)).
```
No lower bound on the sector mass is needed. Unlike the [pixel rule](https://github.com/eliottcassidy2000/math/blob/e2531254b98dc9d6fe10ba2a9bc2025357ea21af/research/hardy-littlewood-finite-x-sparse-set-deletion.md) or the [row-degree rule](https://github.com/eliottcassidy2000/math/blob/7e97633dc4fc7528694bc6997f607849a9823766/research/hardy-littlewood-folded-exceptions-weighted-row-entropy.md), this uses neither a geometric cover nor a degree cap.

## Proof

Write L=log X and ρ=max(1/2−log a/L,1/2−log b/L). For r≥C/L the joint seam estimate gives w_X{ρ<r}≪r+1/L. Off that seam, the address-by-address upper sieve, with 2+j prime forms, gives w_X(a,b)≤C r^(-(2+j))Q_X(a,b) for ρ≥r. Split E_X there, then take r=max(C/L,Q_X(E_X)^(1/(3+j))). Use bounded total mass if r is large. This is valid for the finite atomic measure itself, not only its limits.

As another formulation, let F=w_X/Q_X on the address grid. For T≥1 the same sieve and seam bounds give
```
Σ_(F>T) w_X ≪ T^(-1/(2+j)) + 1/L,
```
by taking r proportional to T^(-1/(2+j)) down to C/L. Thus the contribution of very large density ratios can be removed uniformly before comparing the remaining bounded densities. For the normalized law P_X=w_X/w_X(total), if w_X(total)≥m₀>0, this and the literal seam bound F≪L⁴ show that the positive part of log(dP_X/dQ_X) has uniformly exponentially decaying tails up to an additive O(1/L), and no tail past 4 log L+O_(m₀)(1). In particular the positive part is uniformly integrable as X→∞. The negative part has exponential tails under any probability law P relative to Q, since P{dP/dQ<e^(-u)}≤e^(-u). This is a tightness statement for the information density, not convergence to zero or independence.

Example: retaining every pair on an irregular set of harmonic reference mass O(X^(-ε)) would cost O(1/L) in the actual prime pool, even if every logarithmic pixel is hit. The surviving density on positive-mass sets still needs a prime-weighted main term.
