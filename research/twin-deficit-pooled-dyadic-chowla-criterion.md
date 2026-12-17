# One pooled Chowla count per modulus and dyadic shell suffices for the twin deficit

This narrows [Kaczynski's root-conditioned Chowla criterion](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md). Its complementary-divisor identity controls the unremoved part of the shifted von Mangoldt determinant. Here the level exponents do not improve; the required type and number of observations do. Euler's [restriction to balanced named roots](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md) is a separate refinement.

Let P(n)=n(n+2) and s(q)=∏_(p^a||q)p^floor(a/2), the square root of the largest square dividing q. Define the SINGLE signed total
```
B_q(Y) = Σ_(Y<n≤2Y, n odd, q | P(n)) λ(n)λ(n+2).
```
A sufficient shifted hypothesis at level θ is: for each fixed A,K>0,
```
Σ_(q odd, q≤Y^θ, s(q)≤(log Y)^K) |B_q(Y)| ≪_(A,K) Y (log Y)^(-A).
```
No maximum over residues, no separate root-level estimate, no incomplete intervals in this hypothesis. Absolute values still occur **between moduli**, not between roots of the same modulus. Under the same unshifted inputs and cutoff proofs as Kaczynski, θ>37/38 with Dirichlet GRH suffices for the Hardy–Littlewood asymptotic; θ>26/27 suffices with the alternative unshifted Möbius level arbitrarily close to one. Both conditions remain open.

## Why the pooling is exact

Given an initial product cut d≤D=X^r with full main term, apply the divisor complement d=P/l and expand the squarefree gate on P/l. The remaining sum is
```
Σ_(l,e odd) λ(l) μ(e) log²(l)
  Σ_(X<n≤2X, n odd, P(n)>lD, le² | P(n)) λ(n)λ(n+2).
```
For fixed (l,e), the cutoff depends only on n and l, **not** which root mod q=le² contains n. Thus all roots can be summed before taking any absolute value. This argument uses the unrestricted all-aspect product cutoff. It does not automatically combine root pooling with Euler's extra individual shore truncations, which attach weights to the root factorization.

Discard pairs with s(le²)>Z=(log X)^K. At an affected n, since the odd numbers n and n+2 are coprime, one has a square divisor f² with f>sqrt(Z). The total number of such n is O(X/sqrt(Z)+sqrt(X)) by summing O(X/f²+1) over f≤sqrt(2X+2). Each n has at most τ(P(n))² possible pairs and weights O(log² X). Cauchy–Schwarz and the standard fixed divisor moments (applied to the two factors n and n+2 using Cauchy–Schwarz again) make the discarded contribution O_A(X/log^A X) for K sufficiently large. This restriction on the **whole modulus**, rather than only e, also forces e≤Z. The surviving q satisfy q≪X^(2−r) Z², so choose θ₀<θ with 2−r<θ₀.

## Recovering incomplete pooled reads from complete shells

Fix X, Q=X^θ₀, and the modulus index set just retained. For t∈[X,2X], write F_q(t)=Σ_(n≤t,n odd,q|P(n)) λ(n)λ(n+2). Choose J with 2^J comparable to (log X)^L. Then
```
F_q(t) = Σ_(j=1)^J B_q(t/2^j)  +  F_q(t/2^J).
```
Every shell has scale Y comparable to at least X/(log X)^L, so Q≤Y^θ for large X and the retained q have s(q)≤(log Y)^(K+1). At a fixed t the sum over q of the absolute completed-shell part is O_A(X/log^A X), summing the geometric shell lengths. For odd q the number of roots is 2^ω(q)≤τ(q), so the sum over q of the discarded small-initial counts is
```
≪ (X/(log X)^L) Σ_(q≤Q) τ(q)/q + Σ_(q≤Q) τ(q)
≪ X/(log X)^(L−2) + Q log Q.
```
Now sample t on a grid on [X,2X] of mesh ≤X/(log X)^H, including both endpoints. Summing the fixed-grid bounds loses only O(log^H X); choose the shell exponent A and truncation L larger than this loss and the desired final saving. At an arbitrary t the error from its nearest grid point is bounded per q by τ(q)(X/(q log^H X)+1), independently of its location; its sum over q saves as many log powers as desired by choosing H first. Therefore the sum of maximal **pooled** prefix errors at level θ₀ saves every fixed log power. The determinant's variable cutoff is a difference of two such prefixes.

There are at most τ(q) representations q=le² and |log²(l)|≪log² X. The additional weight τ(q) is absorbed by Cauchy–Schwarz as in the rootwise criterion: the trivial pooled prefix bound is O(τ(q)X/q) on this sublinear range, and Σ τ(q)^3/q is at most a fixed log power. Hence the remaining determinant contribution is o(X). This proves the stated implication with the original exponent and fixed power slack.

## Structural distinction

The [microscopic variance obstruction](https://github.com/eliottcassidy2000/math/blob/a4e4879255055b8c1d305ceb7ad0de4de6b5901a/research/hardy-littlewood-twin-triangle-window-blind-trade.md) shows that pooling can lose a named shift. The present pooling works for the opposite reason: the shift remains fixed at two throughout, and only a label on which the coefficient is constant is dropped. It is not ordinary unconditioned Chowla, not a theorem on actual correlation at this level, and not a proof of the triangle bound without additional hypotheses.
