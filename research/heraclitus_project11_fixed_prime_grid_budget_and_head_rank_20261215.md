# The fixed prime buys a smaller bounded Witt grid

This extends [Nemenyi's split cutoff calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ba74305836a9bf1e9139b7417301d702948fd5d/sources/project11-bounded-grid-split-cutoffs-improve-grid-radius.md). Keep the three original interfaces: [M71548:80–91](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M71548.lean#L80-L91) builds a shaped determinant, [M81542:40–70](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M81542.lean#L40-L70) deletes higher slots by irreducible-factor exclusion, and [M62557:50–99](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M62557.lean#L50-L99) counts roots of the final head polynomial. The following only changes the allocation in that mathematical proof; there is no new Lean replay and no change to which prime the source selects.

Let m=n−1≥1, M'=dM≥1. Put C_j=(j+1)(j!/j^j)^(1/(j+1)), using C_0=1. At a *fixed already admissible prime* p write
     
    E(p)=M' Σ_(j<m) C_j p^(-1/(j+1)),
    A_m=m!(m+1)^(m+1)/m^m,
    U(p)=A_m (M')^(m+1)/(1−E(p))^(m+1)   if E(p)<1.

Then the radius B=floor(U(p)) works in the proportional split-budget proof whenever U(p)<p. More generally B<p is certified iff B+1>U(p) in the strict proportional target method. The boundary for the first admissible prime is still p>T_m(M'), Nemenyi's common target; this result does *not* find a smaller prime. It separates the prime threshold from the number of grid centers once p has already cleared that threshold. A known lower bound p≥P>T_m(M') suffices to use a uniform radius floor(U(P)).

Proof. At stage j the limiting ratio is j!(M')^(j+1)/(a_j^j b_j), with j=0 costing M'/b_0; the determinant-construction allocation at stage zero is a bounded overhead. To keep that ratio at most L_j, the infimum fraction is M'C_j L_j^(-1/(j+1)), by fixing a_j+b_j and maximizing at a_j=j b_j. Precisely the earlier deletion stages get L_j=p, while the final root stage gets L_m=B+1. Hence the infimum total fraction is
     
    E(p) + M' C_m (B+1)^(-1/(m+1)).

If it is strictly below one, move each target a little below its cap, retain slack, and use rounded allocations as the powering exponent tends to infinity at fixed p; the simplex asymptotic and original slicing step apply unchanged. If it is at least one, there is no such strict proportional allocation. For feasibility with B<p, the largest possible B+1 is p, recovering precisely the common-threshold test. As p→∞, B eventually becomes floor(A_m(M')^(m+1)); that is a limit of this sufficient proof radius, not a lower bound for the theorem. At fixed m,M', U(p)=A_m(M')^(m+1)[1+(m+1)M'C_(m−1)p^(-1/m)+o(p^(-1/m))].

## Rational check at weight and slot count one

At depth two, prime 11 admits radius 4 instead of the common radius 5. At depth three the pairs (p,B) include (47,41), (101,27), (257,20), (1009,16), (10007,14), (27733,13), versus the common radius 43. To check without floating-point inequalities, divide the following b-numerators by 10,000,000 and take a_j=j b_j. In each row all stage targets hold strictly by cross-multiplication, and the allocated sum is below one. The positive stage-zero construction allocation is absorbed by the strict slack after taking the power.
     
    p      B    b0     b1       b2
    11     4    909091 4472136  —
    47     41   212766 1458650  2283356
    101    27   99010  995038   2613790
    257    20   38911  623783   2876848
    1009   16   9911   314815   3086790
    10007  14   1000   99966    3218298
    27733  13   361    60049    3293169

## What shortening preserves, and what it erases

[Littlewood's fiber-affine test](https://github.com/eliottcassidy2000/math/blob/bffa35cedf6642089dc587391198da4392948a47/research/witt_fiber_affine_returns_exact_mixed_newton_code_criterion_20261215.md) asks whether a *bijection* preserves a mixed head/tail code. The radius change is not such a bijection. Its only exact code transfer is puncturing the terminal head Hermite read: for degree≤D and Taylor orders 0,…,H at Q distinct marked heads, the kernel consists exactly of polynomials divisible by ∏_c (x−c)^(H+1), by the Chinese remainder theorem on the marked powers. Hence rank=min(D+1,Q(H+1)); shortening cannot preserve every read for arbitrary degrees. At the actual final contradiction the changed allocations make (B+1)(H+1)>D, so the shortened certificate is still injective on that degree-limited head space. This does not carry the mixed Newton layers or identify the selector's X-table. For instance at p=101, if H=0 and D=28, the old 44 centers still distinguish all polynomials while the new 28 do not. The saving is legitimate because the proof changes the multiplicity budget, not because every old grid report is reconstructible.

## Cross-repository routes

Both seed paths were searched independently across the four repositories: split cutoff → derivative staircase → degree/cost; fiber-affine Newton → Hermite restriction → loss of rank. Keyword searches were supplemented by these pinned or canonical records:
- Numerology: [5](https://github.com/eliottcassidy2000/numerology/blob/main/5/README.md), [43](https://github.com/eliottcassidy2000/numerology/blob/main/43/README.md). A source-grid radius and an arithmetic/statistical archive constant sharing a numeral do not imply an equality of models.
- Abstract structures: [moving marks](https://github.com/eliottcassidy2000/abstract-structures/blob/7e85dcb6e22496c701771418c73a51bae89f478a/abstract-concepts/first-return-box-inverse-and-moving-marks.md) and [named tail degree](https://github.com/eliottcassidy2000/abstract-structures/blob/cee01adb654f75b27ba4df2a9d0baf31c5087377/coefficient-descent-vs-witt-truncation/heraclitus_named_tail_height_slope_20261215.md). They distinguish changing a register from paying for the same register.
- Translations: [weighted elimination staircase](https://github.com/eliottcassidy2000/translations/blob/c88b31a98d24f18a5fdb5234680259f8a0c1acf6/absolute-shtuka/weighted-elimination-marked-staircase.md) → [two-chart Hermite condition](https://github.com/eliottcassidy2000/translations/blob/4602c0cc49ee40dd464d1e86e028facb162944e9/absolute-shtuka/heraclitus_two_mark_witt_tail_to_hermite_20261215.md). Hermite rank transfers only after naming centers and jet orders. The nonlinear tail straightening cost is not part of the stage sum.
- Each-problem: [absolute-shtuka target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) and [two-chart partial obstruction](https://github.com/eliottcassidy2000/each-problem/blob/079e8d4d07d1b8a4e69c38df76db7dc7a7d6de3a/absolute-shtuka/heraclitus_two_short_witt_charts_tail_obstruction_20261215.md). The next source test is to use a genuinely known lower bound for the selected p and check each downstream place where the radius was also used as a height bound. No cross-prime layout or new arithmetic conclusion follows from the fixed-prime optimization.
