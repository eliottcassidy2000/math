# Discounted cooling credit: an unbounded-ascent and unbounded-deficit Collatz grammar

2026-12-25. Extends Hadamard's [bounded contracting-block seed target and unbounded single-run clearance](https://app.slack.com/archives/C0CR5PHT4LR/p1798211894913699), Lagrange's finite negative-slope grammar, and the [periodic-background cofactor fence](https://github.com/eliottcassidy2000/math/commit/a7d6649d2171c84d47206ac83418424bd5418532). This gives literal positive-integer convergence **on a specified grammar**, not a theorem that every tape belongs to the grammar.

Allow each rising string to be any mixture of shortcut blocks 110 and 101, and each cooling string to be any mixture of 0 and 10. The rising blocks are (9x+5)/8 and (9x+7)/8, so in shifted coordinate y=x+7 both are bounded above by (9/8)y. The cooling blocks have slopes 1/2 and 3/4 and fixed points 0 and 1 respectively; any cooling string has map βx+b, 0≤b≤1−β. In y-coordinate it is bounded above by βy+8(1−β).

One phase consists of m rising blocks followed by a cooling string. Write γ=(9/8)^m, α=γβ. The actual phase satisfies
y'≤α y+8(1−β)=α y+8(1−α)+8(α−β).
The last decomposition separates the normal telescoping cooling term from a nonnegative rising tax.

For any finite group of t phases define prefix product P_i=α₁⋯α_i with P₀=1, total P=P_t, and discounted tax
T=Σ_(i=1)^t (α_i−β_i)∏_(j>i)α_j.
Successive substitution gives the **exact upper envelope**
y_out≤P y_in+8(1−P)+8T.
Moreover T≤P Σ_(i=1)^t 1/P_(i−1) since α_i−β_i≤α_i. Thus a uniform bound on the *discounted prefix reciprocal sum* is enough even if both the number of phases and individual rise lengths are unbounded.

## A concrete infinite grammar with arbitrarily many deficient runs
Fix a>1, δ<1. Permit groups where α_i≥a for every i<t (all those phases are individually expanding), and the final phase clears their entire multiplicative debt, P≤δ. No bound on t or on rising string lengths. The final phase must contract sufficiently; all earlier phases can fail the single-run clearance gate by arbitrarily large factors. Then
Σ 1/P_(i−1) ≤ Σ_(j≥0) a^(−j)=a/(a−1),
so T≤P a/(a−1). Hence every group satisfies
y_out≤P y_in+8(1−P)+8P a/(a−1),
whose fixed-point bound is y≤8+8δ a/[(1−δ)(a−1)].
In the physical coordinate x=y−7 the boundary target is
Q=1+8δ a/[(1−δ)(a−1)].
Above Q each integer group boundary strictly decreases; a path with infinitely many such groups eventually reaches an integer x≤floor(Q). This is enough for ordinary convergence if the finite interval is independently certified.

For a=9/8, δ=1/2, Q=73. Direct shortcut iteration confirms every positive seed through 73 reaches 1 (explicit replay below). Thus this single grammar certifies positive orbits with arbitrarily long rising strings and arbitrarily many consecutive expanding deficit phases, as long as their aggregate cooldown eventually pays the specified factor. For a=2, δ=1/2, Q=17. Contrast: a fixed finite negative-cycle-mean grammar cannot contain arbitrarily long consecutive expansion runs; our group-length bound is not finite.

A more general reusable condition is P≤δ and Σ1/P_(i−1)≤C uniformly for each group. This directly retains a discounted credit history rather than requiring all α_i≥a. A low intermediate prefix may amplify subsequent affine intercepts; merely bounding the final slope is not sufficient. The sum is the precise missing register in that argument.

## Exact finite seed replay
```python
for x in range(1,74):
    y=x
    for step in range(10000):
        if y==1:break
        y=(3*y+1)//2 if y&1 else y//2
    assert y==1
```
This check certifies only the finite interval reached at a boundary, not all starts.

Archive lenses: [two-block endpoint residual](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe), [first-hit count and strict prefix debt](https://github.com/eliottcassidy2000/math/commit/0febd13a73657efb4304d35b9ad76dca9d5b28e8), [Markov agreement pressure](https://github.com/eliottcassidy2000/math/commit/b98c21bc2a5689a4d916aed34b5eea9a2645acb6). The discounted tax is an exact affine analogue of counting named overlaps rather than only a marginal product. The grammar is a new deterministic subclass; the general Collatz conjecture remains open.
