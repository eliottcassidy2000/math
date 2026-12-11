# The critical log-square gauge of the late-carry set is infinite

2026-12-11. Euler identified the transition at C*=1/[2 log(1+τ)] for the gauge r^(1/τ) exp[C(log log(1/r))²] on the late-prime address set E_τ, τ>1. The critical case is **infinite measure**, not zero or finite. More strongly, let a=log(1+τ), and write L_r=log log(1/r). For every real c<1/a the measure is infinite even for the smaller gauge

    g_c(r)=r^(1/τ) exp[C* L_r² − c L_r log L_r].

This is a lower measure result for the late-carry subfamily, not a claim about the full Erdős #50 distribution.

## Widen the band just enough, and weight by reciprocal prime

At prefix denominator B put L=log log B and use child primes in

    B^τ ≤ p ≤ B^τ exp(L).

These are all allowed late addresses. Give each such child probability proportional to 1/(p−1). The normalization of this relatively wide, subpower band is

    Z_B = sum_(p in the band) 1/(p−1)
          = (1+o(1)) L/(τ log B),

uniformly as B→∞. This follows by Mertens partial summation: the main term is log(1+L/(τ log B)), and the endpoint error is O(1/log B), smaller by L. The weighting has an exact cancellation: if m is the current cylinder mass and B'=B(p−1), then m'B'=mB/Z_B. Also

    log log B' = L+a+O(L exp(−L)).

Thus along any branch

    log(m'B') − log(mB) = L−log L+O(1).

The errors in the L increments are summable uniformly along the tree (L grows by a positive constant each step). Summing against the arithmetic progression of L values gives

    log(mB) = C*L² − (1/a)L log L + O(L),

with a uniform O(L), for any fixed sufficiently large starting prefix. The quadratic term is the old prime-search cost; the wider band saves log L at every depth and hence produces a genuine second-order term.

## Frostman estimate at the sharper gauge

At a prefix B write P=B^τ and W=exp(L). Distinct next-prime increments in [P,PW] are separated by at least a constant times (PW)^(-2). The continuation after each child is O((B P)^(-τ))=O(P^(-(1+τ))), which is negligible compared with that spacing because τ>1 and W=P^o(1). Hence different child cylinder sets have the same lower spacing up to a constant factor. Every child has mass at most O(m exp(L)/(L P)).

Given an interval of length r meeting two support points, take the first prefix at which the intersected support splits between different children (equivalently the last prefix common to the intersected support). If r≥1/P, use the parent mass m; the gauge for r is at least a fixed constant times its value at 1/P, since it is increasing for sufficiently small arguments. The estimate above gives the required bound. If r<1/P, spacing gives r≥constant·(PW)^(-2) and at most O(r P² W²) children are met. Their combined mass is at most

    O(m exp(L) W² r P/L) ≤ r^(1/τ) mB exp(O(L)),

using r≤P^(-1) and P^(1/τ)=B. In this range L_r=L+O(1), so the quadratic term changes by only O(L), as does this geometric bound. The uniform correction −(1/a)L log L beats all those errors. Intervals meeting at most one support point have measure zero, since cylinder masses tend uniformly to zero.

Consequently the constructed probability measure is a Frostman measure for g_c for every c<1/a. To get infinite, rather than positive, measure choose c<c'<1/a: the ratio g_c/g_(c') tends to infinity. This also proves infinite measure for the original critical log-square gauge (c=0).
