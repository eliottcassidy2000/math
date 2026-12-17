# A fixed-cut four-Möbius dispersion target for the twin-prime deficit

The [balanced named-root reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md) uses a maximal distribution hypothesis for a fixed-shift Liouville product. There is a different sufficient criterion: one pooled, nonmaximal estimate on four Möbius values. It keeps the squarefree gate without expanding it, and the entire diagonal costs a power saving unconditionally.

## Exactly which cells

Use the cutoffs of the linked conditional reduction: assume Dirichlet GRH, choose fixed r with 1<r<39/38 and fixed sufficiently small δ>0 in the thin-shore estimate. The remaining signed tail writes n=au, n+2=bv, on odd n in (X,2X], retaining a,b>X^(1/2−δ) and ab>X^r. Use only coprime odd u,v. In particular u,v≤3 X^(1/2+δ) and uv≤Q=6 X^(2−r) for large X. For each allowed u,v, J_(u,v) denotes exactly the n in the joint CRT class and with these inequalities. The size constraints are monotone in n, so this is a specified interval in one odd progression of step 2uv. No supremum over intervals appears.

Define the signed cell count

    S_(u,v) = Σ_(n in J_(u,v)) μ(n/u) μ((n+2)/v).

The exact switch in the linked reduction gives μ(a)μ(b)=λ(n)λ(n+2)λ(uv)μ²(a)μ²(b), so the outstanding tail is Σ_(u,v) log²(uv) S_(u,v), in the same normalization. Consider the single aggregate energy

    E(X) = Σ_(u,v) uv |S_(u,v)|².

Cauchy–Schwarz gives

    |tail| ≤ E(X)^(1/2) [Σ_(u,v) log⁴(uv)/(uv)]^(1/2)
           ≪ E(X)^(1/2) log³ X.

The factor in brackets is O(log⁶ X), since the harmonic sum over u and v is O(log² X). Consequently E=o(X²/log⁶ X) suffices, together with the cited Dirichlet-GRH cutoff, for the full twin-prime asymptotic and subquadratic triangle deficit. This is an alternative sufficient condition, not a necessary condition and not a proof of the energy bound.

## Remove the diagonal and write the off-diagonal without primes

For each u,v the diagonal is at most uv times the number of odd starts, O(X+uv)=O(X). There are at most Σ_(q≤Q)τ(q)=O(Q log Q) ordered (u,v) addresses, so the total diagonal is O(XQ log Q)=O(X^(3−r) log X), already negligible at the required precision.

Two distinct starts in the same cell have n'−n=2kuv, k≥1. In the complementary variables this is

    (a,b) → (a+2kv,b+2ku),    bv−au=2.

Both ends must obey the original cutoffs and X<n,n'≤2X. The necessary off-diagonal read for this *energy criterion* is therefore the one signed sum

    2 Σ uv μ(a)μ(b)μ(a+2kv)μ(b+2ku),

over exactly those addresses. It is enough that its absolute value is o(X²/log⁶ X). The logarithms sit outside the energy; no squarefree truncation, maximal interval bound, or cancellation separately at each root is required in this route. The four values are on a marked shear preserving bv−au, not generic four fixed shifts. The same quantity can be measured by uv-weighted optimal triangle deficits of the individual cells: a signed imbalance S gives Δ=|S|(|S|+1)/2, with S²≤2Δ≤2S² for integer S. Dropping the sign before squaring at the level of *individual summands* instead erases the question.

This complements [the microscopic variance criterion](https://github.com/eliottcassidy2000/math/blob/896115b3944871c1d472f5107a4e6ee5edf045c1/research/hardy-hardy-littlewood-triangle-microscopic-variance-and-one-point-obstruction.md), which isolates the surviving lag two after canceling the lag-one and diagonal terms. Here the factor-address square yields a four-point problem with a power-small diagonal. Neither identifies it with ordinary prime progression distribution or proves the required arithmetic cancellation.
