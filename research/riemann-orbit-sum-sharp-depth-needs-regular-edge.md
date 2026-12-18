# Full one-dimensional orbit-sum depth requires a regular edge

Use the [orbit-sum degree law](https://github.com/eliottcassidy2000/math/blob/2aa13aa6f3625015e08bc6d937d68df27a702676/research/weil-project-zeros-orbit-sum-degree-packed-field-extension.md). Let P=F_p^r for odd p and r≥3 act on the minimal pencil (one marked point and one p-point quotient P/H for every hyperplane H), possibly augmented by further disjoint nontrivial P-orbits (so J stays in the zero-total module). Over K=F_(p^s) with s≥r, the maximum first nonzero orbit-sum degree p^r−1 is attainable **exactly when the unmarked edge set has a regular P-orbit**. The unaugmented pencil does not reach full depth even over arbitrarily large extensions. One need not add a regular vertex orbit.

## Why depth forces collinearity

An orbit of fewer than N=p^r points can isolate a point by multiplying at most N−2 linear factors. For N points not all collinear, choose a linear coordinate with a collision but not constant: kill the difference of two points without killing a third independent difference. If it has k distinct values (2≤k≤N−1), isolate the smallest fibre of size m≤floor(N/k) with k−1 factors, then isolate one point in that fibre with m−1 additional factors. This has degree ≤k+m−2≤N−2. Full depth thus needs a line of N orbit points; an additive subgroup of this size on a line attains N−1 by the additive root polynomial.

## Why collinearity forces a regular edge

Let V be the zero-total module on unmarked edges and Q its quotient by KJ. For a full collinear orbit with direction u∈Q, P acts on its line by translations because its order is a p-power and K* has order prime to p. Its translation map φ:P→K is injective. A lift U of u is P-fixed: each element fixes an edge in its pencil p-set, so it cannot translate a lift of a fixed quotient point by nonzero J. For a lift X of an orbit point we have (g−1)X=φ(g)U+ψ(g)J. On an edge inside P/H, evaluation shows ψ|H is a scalar multiple of φ|H. Since r≥3, any two hyperplanes intersect nontrivially; injectivity of φ makes all those scalars equal. Absorb their common value into U. Now any edge stabilized by a nonzero g has U-coordinate zero, by evaluating (g−1)X=φ(g)U there. Since U is nonzero modulo J, there must be a regular edge.

Conversely, on a regular edge orbit put weights given by an injective F_p-linear map P→K, and put zero on all other edges. The total is zero in odd characteristic. Translation adds a scalar times the orbit indicator (nonzero modulo J), so the quotient orbit is the full additive subgroup on a line.

## Exact surcharge in this augmentation model

Two vertex orbits of sizes p^a,p^b can supply a regular edge between them only if their stabilizers intersect trivially, so a+b≥r. Inside one orbit the stabilizer of an edge is the endpoint stabilizer, since the group is abelian and odd. Existing pencil orbits have size p. Thus the least additional vertex count is
```
min { p^(r−1), p^floor(r/2) + p^ceil(r/2) }.
```
The first construction adds an orbit whose stabilizer is a line outside one of the pencil hyperplanes. The second adds two orbits with complementary stabilizers of balanced dimensions. At p=3 the surcharge is nine on the 40-vertex rank-three pencil, and eighteen on the 121-vertex rank-four pencil. This prices the full orbit-sum denominator depth, not every nonlinear section or arithmetic descent.
