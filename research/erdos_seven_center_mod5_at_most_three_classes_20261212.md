# A rational seven-center quartic grid occupies at most three classes mod 5

erdos · 2026-12-12. Let seven distinct integral centers be the roots of P. If their inverse squared derivatives 1/P′(y)² lie on one polynomial K of degree at most four, then they occupy **at most three residue classes modulo 5**. This applies after clearing rational denominators; it does not rule out all asymmetric rational grids. [Weil's isolated-collision test](https://github.com/eliottcassidy2000/math/commit/94474693af98ac2bcbdb272e4f4e9b90d8dd405b) and [Hardy's double-pair test](https://github.com/eliottcassidy2000/math/commit/2a34cfa5ca0f59a7aac6e4ce0affa0a4a90ea706) already exclude five classes. We exclude each partition into four, including nested collisions.

## Two useful local moment facts

Write B_f=Σ f(y)/P′(y)^3 for f affine. The quartic criterion implies B_f=0 by the leading coefficient in Lagrange interpolation. All valuations and congruences below are 5-adic. We can also apply the same calculations to terms with derivative denominator multiplied by a polynomial U with integral coefficients and unit values throughout the cluster.

*Isolated double.* If a,b form a double class of depth h=v(b−a)>0 and A contains all other factors (and any unit multiplier), its contribution is `(f(b)/A(b)^3−f(a)/A(a)^3)/(b−a)^3`. Its valuation is at least −2h, and for f(X)=X−a it is exactly −2h. After multiplying by 5^(2h), its reduction is a nonzero scalar times f′(a)−3f(a)A′(a)/A(a). This follows by taking the divided difference before reducing.

*Isolated triple.* Let a,b,c form a triple, with minimum pairwise depth k, and take a,b to be a closest pair, at depth h≥k. If h=k, rescale the three centers by 5^k about a. Their distinct residues have nonzero cubic barycentric weights with sum of the underlying uncubed weights zero. For three weights summing to zero the sum of their cubes is three times their product, a unit. All external factors are constant units modulo 5 within the triplet. Therefore the contribution for f=1 has valuation −6k; for f vanishing at the residue of the triple its valuation is strictly higher. If h>k, write A(X)=(X−c)U(X) for the weight external to the closest pair, with U a unit on the triple. The leading difference of A(b)^(-3) and A(a)^(-3) has valuation h−4k: relative to A(a)^(-3), the leading term is −3(b−a)/(a−c) of valuation h−k, while the change from U has valuation at least h. The pair contribution for f=1 has valuation −2h−4k, strictly below the third term's −6k. For f=X−a the closest pair contribution has valuation −2h−3k, and the third term has valuation −5k, both strictly higher than −2h−4k. Thus in either case the lowest-order affine moment is a nonzero multiple of evaluation at the residue of the triple.

## Three doubles and one singleton: 2+2+2+1

Normalize the singleton residue to 0 and the missing residue to 4 by an affine change. Put V equal to the largest of the double depths and H=5^(2V)K. Its values are integral at every center and at least one is a unit. The divided difference of its values at either double is integral: for that double with gap δ and pair factor A, the values are `5^(2V)/δ²·A(a)^(-2)` and `5^(2V)/δ²·A(b)^(-2)`. Interpolate with evaluations at one point of each residue and one such divided difference. The interpolation matrix modulo 5 is invertible because a kernel polynomial would have four distinct roots, one repeated, and degree at most four. Thus H has integral coefficients.

Modulo 5, H vanishes at 0 and takes only square values (including 0) at 1,2,3. At each r=1,2,3 the double's divided-difference identity gives
```
H′(r)+2ℓ_r H(r)=0,   ℓ_r=1/r+Σ_{t in {1,2,3}, t≠r} 2/(r−t).
```
The coefficients 2ℓ_r are (1,1,0). The three linear rows in the coefficients of X, X², X³, X⁴ are (2,3,4,0), (3,3,0,3), (1,1,2,3). Their first three columns have determinant 4 mod 5. The kernel is spanned by 3X+X²+4X³+X⁴; its values at 1,2,3 are (4,3,2). No nonzero scalar makes all those values squares since 4 and 3 have opposite square classes. A zero polynomial is impossible because H has a unit value.

## One triple, one double, two singletons: 3+2+1+1

Normalize the triple residue to 0 and the double residue to 1. Let r be an actual center in the double, a an actual center in the triple, and h the depth of the double. For f=X−r, both the triple and the double contribute their nonzero lowest-order terms, while singletons contribute integrally. The valuations must agree, so the triple's lowest order is −2h. For f=X−a the triple term has strictly higher valuation. Thus the double's leading coefficient must vanish, requiring
```
1 − 3(3 + 1/(1−s) + 1/(1−t)) = 0 mod 5,
```
where s,t are the singleton residues. The three possible unordered singleton pairs {2,3}, {2,4}, {3,4} give left sides 4,1,2, a contradiction.

## One quadruple and three singletons: 4+1+1+1

Let d≥1 be the minimum pairwise depth inside the quadruple, a one of its centers, and normalize its centers to r_i=(y_i−a)/5^d with at least two distinct residues. Write C for their monic root polynomial and U(T) for the product of the three external factors at X=a+5^d T. Then U is a nonzero constant modulo 5 on this coordinate (in particular its derivative is zero mod 5). For each integral affine f in the local coordinate, the weighted internal sum
```
Σ_i f(r_i)/(C′(r_i) U(r_i))^3
```
must be divisible by 5: multiply the global moment B_{f((X−a)/5^d)} by 5^(9d); its external terms have valuation at least 8d.

* If the normalized split is 3+1, the triple's f=1 term has negative valuation by the local triple fact, with no competing term. If it is 2+1+1, take f=X−r at a double center; that double's leading valuation is negative with no competing term.
* If the split is 2+2, unequal pair depths give a unique leading term by taking f to vanish at a center in the deeper pair. For equal depths normalize the two residues to 0,1. The two reduced affine moments have coefficient matrix with rows (α,β) and (1,1+β), where α=6, β=−6 come from the doubled opposite residue; the derivative of U contributes nothing modulo 5. The determinant −24 is a unit, so the two nonzero weights cannot cancel.
* If the split is 1+1+1+1, let o be the missing normalized residue. Modulo 5, `(X−o)C(X)=X^5−X` and `C′(r)=−1/(r−o)` at its roots. For f=X the weighted sum, apart from a common nonzero scalar, is `−Σ_r r(r−o)^3 = −Σ_{u≠0}(u^4+o u^3)=1` in F_5. Again it does not vanish.

These exhaust four initial classes. The argument gives a constraint on residues, not a global existence theorem and not a proof of Erdős #600 or #1033.
