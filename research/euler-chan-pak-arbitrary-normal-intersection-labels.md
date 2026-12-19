# Frobenius cross products give the coset of every intersection

The [three-clock label formula](https://github.com/eliottcassidy2000/math/blob/5a0a1aa8b7360cf7780ec4f23f3db7a9063702a5/research/chan-pak-cubic-clock-pair-intersection-base-field-labels.md) uses the geometric normal sequence 1,r,r². There is a uniform formula for any two distinct marked normals u,v in the cubic field K/F_p. This makes arbitrary zero-read stencils and the coset avoidance ledger use the same read, without a projective nullspace search.

Let the two lines be Tr(ux)=Tr(vx)=0 and put
```
C(u,v)=u^p v^(p²)−u^(p²) v^p.
```
Then (C(u,v)) is a nonzero representative of their intersection. Its coset label at p≡1 mod 3 is the cubic character of its norm. If r=v/u and Δ(r) is the discriminant of r's minimal cubic, the label is exactly
```
ψ(Norm(u))² · ψ(Δ(r))².
```
It is unchanged by independently rescaling either normal by a nonzero base-field scalar. For (m) marked lines, pairwise labels can thus all be found by ordinary trace and norm calculations on their ratios, without walking the clock. Triple concurrency must still be checked separately; repeated pair labels alone do not show two intersection points coincide.

To prove the representative, expand Tr(u C(u,v)) as a sum over the three Frobenius conjugates: the positive and negative cyclic sums coincide term by term after reindexing, and likewise for v. It is nonzero since (r^p=r^{p²}) would put r in the base field, contrary to distinct lines. For the norm, (C=u^p u^{p²}(r^{p²}-r^p)). The norm of the first factor is (\operatorname{Norm}(u)^2). The square of the norm of the second is Δ(r), since the cyclic product is the oriented Vandermonde of the conjugates. Squaring a cubic root character and then squaring again preserves it, so (psi(\operatorname{Norm}(r^{p²}-r^p))=psi(\Delta(r))^2).

For the arbitrary-gap triple (0,d,e) in the [cubic Smith note](https://github.com/eliottcassidy2000/math/blob/5e9f816513f6b1b1b51cf4f8ee45eb4d0f6c1101/research/euler-chan-pak-arbitrary-triple-gaps-smith.md), take u to be the normal of the original read and v=uθ^d. The first pair's candidate starting point has this explicit label, which decides its eligibility in an index-three projective orbit. The third read then passes exactly when the candidate is orthogonal to uθ^e. This is a local clock test, not a prime-attainment result.
