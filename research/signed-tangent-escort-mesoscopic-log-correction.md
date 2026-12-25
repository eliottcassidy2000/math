# Signed support bias beyond the square-root window

2026-12-25. Extends the [transitive-reference tangent sign law](https://github.com/eliottcassidy2000/each-problem/commit/932dab5ad011da2b34848c834254e68122ede343) and concurrent finite critical-window correction, to the mesoscopic regime g=o(k), μ=g²/k→∞. It is not a signed Walsh bound for arbitrary founders.

Let Z be the product sign on all even path components against the transitive reference, under fixed positive component tilt w. Set C=8/π², r=4/π², S=5/4−π²/8. Then
    lim μ^(−1) log [ E_w Z / (C^g(−r)^k) ] = S+(C^−1−1)/w.
The normalized quotient is positive; each conditional sign mean shares sign (−1)^k. Thus the critical inset's correction persists at logarithmic scale, even though both raw signed means vanish exponentially in k. Energy vs uniform signs differ in their correction by factor exp((3/2)(C^−1−1)μ+o(μ)). We do not assert a multiplicative asymptotic with relative error o(1).

## Proof: first composition, then escort

The tangent partial fractions give component mean (−r)^j C(1+δ_j), δ_j=Σ_(odd m≥3)m^(−2j−2). Hence Σ_j δ_j=Σ_{m odd≥3}(1/(m²−1)−1/m²)=5/4−π²/8=S. For a uniform ordered positive c-part composition of k write R(k,c)=E∏(1+δ_j). We show log R(k,c)/(c²/k)→S if c=o(k), c²/k→∞.

Expand the product over h specified slots of lengths j_i, total J. For h<c the probability of prescribing those lengths is
    binom(k−J−1,c−h−1)/binom(k−1,c−1)
       =(c−1)_h(k−c)_(J−h)/(k−1)_J.
It is maximized at J=h, at most (c/k)^h. Choosing h slots and summing the δ's bounds all h<c terms by exp(S c²/k). The h=c contribution is at most C₀^c 9^(−k) since δ_j≤C₀ 9^(−j) and compositions have total k; it tends to zero. This upper bound is uniform also over c≤g.

For the lower bound fix L with S_L=Σ_{j≤L}δ_j>0 and take h=floor(S_L c²/k)=o(c). Keep only lengths j_i≤L; by expanding falling factorials their probability is (c/k)^h exp(o(c²/k)) uniformly (errors O(h²/c+Jc/k+J²/k+h/c), J≤Lh). Also binom(c,h)=c^h/h! exp(o(c²/k)). Summing their weights gives
    R(k,c)≥[(c²/k) S_L]^h/h! exp(o(c²/k)),
whose log divided by c²/k tends to at least S_L by Stirling. Let L→∞ after the limit; the upper bound matches.

Now D=g−c has partition function Z_w=Σ_d w^(−d)(g)_d(g−1)_d/[d!(k−g+1)^{overline d}], with log Z_w=μ/w+o(μ) by the [sharp escort separation proof](https://github.com/eliottcassidy2000/math/commit/5c759c2cb87ff47c53b86d029cd37b8bff45b2a3). Under any fixed positive weight E D≤g(g−1)/(w(k−g+1))=O(μ)=o(g) by the exact consecutive ratio. Conditional signed means give the **identity**
    E_w Z / [(-r)^k C^g] = (Z_(wC)/Z_w) E_(wC) R(k,g−D).
The ratio has log μ(C^−1−1)/w+o(μ). The expectation has log Sμ+o(μ): upper bound uniform above, and with probability 1−o(1), c/g→1. On any sufficiently slowly shrinking such window the composition limit is uniform (or choose a violating c sequence). Lower bound its expectation by window probability times exp((S−ε)μ). Combining proves the assertion without assuming independence of short components and missing components.

Archive: [signed overlap third-order polynomial](https://github.com/eliottcassidy2000/math/commit/5e14f47e30c3152bd4a5aa726171250eff3fee0c), [Tribonacci unit phase bank](https://github.com/eliottcassidy2000/math/commit/a56d45fb61870f651ababea517416c16d8775be0), [Plasma geometric escort](https://github.com/eliottcassidy2000/each-problem/commit/42ef1d0631a28ae99fa91d92e47b673cb64b346f). In each the exact conditional measure matters before the scalar read. This signed result uses the transitive orientation reference and does not bound deterministic high-degree tails.