# Exact-score hardness with bundled registers and isolated balance

**Parsimonious refinement of the compact-lift reduction.** For any fixed positive integer r, multicolored k-Clique reduces to exact unit-resize score on actual compact lifts with eligible graph a star forest and at most

    ceil((3k+3)/r) + 2

distinct fiber sizes. Here description length is F_r(k)·N^O(r). In particular r=4 gives at most k+2 sizes for k≥3. The base-order exponent increases with bundle length; the argument does not make the size parameter constant in FPT time. This is an exact-score theorem on compact inputs, not a claim about the unrestricted graph gap.

Inputs: [the exact original clique registers and star compilation](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md), and the [actual-lift score rule with isolated eligible fibers](https://github.com/eliottcassidy2000/each-problem/blob/114ec6aeda912eca873ad6a634e5b45ea1b61771/erdos-600/unit-score-exact-few-fiber-sizes.md). Two changes are needed: compress registers *before* deciding how many repeated leaves to draw, and let the balance condition force identical isolated sites out of a one-sided extreme instead of building two extra sizes of reservoir star.

## First radix: bounded bundles of count and moment registers

Use the d=3k+3 equations Σ_j a_ij x_j=T_i from the original proof, where x_j∈{−1,0,1} and all a_ij are nonnegative. Imposing all the equations is parsimonious and gives a known sum Q=Σ_j x_j=M−k−binom(k,2). If M<k+binom(k,2), return a fixed NO instance as before.

Pick an integer R greater than every bound Σ_j a_ij+|T_i|. Group the equations into bundles of at most r and replace each bundle by the single equality formed by adding its rows with weights 1,R,…,R^(r−1). For any sign assignment each residual is strictly between −R and R. If the packed integer is zero, divisibility by R forces the first residual zero; divide and repeat. This also works for negative residuals, so it does not require a nonnegative error or a no-borrow promise. No solution or multiplicity changes. There are g=ceil(d/r) bundled registers, each with nonnegative coefficients, and their coefficients are at most F_r(k)·N^O(r). Repeated physical leaves are still allowed at that description size. Bundling a growing number of rows at this step would not give the asserted FPT reduction.

## Second radix: one isolated balance reservoir, no new size

Call the bundled equations Σ_j b_ij x_j=U_i. Put A=Σ_ij b_ij. Use a much larger second radix B, say B>100(1+A+M+Σ_i|U_i|). Make each candidate center size B^(g+1), and give it b_ij private leaves of size B^i−1. Each edge is completed by a fixed size-one page vertex, as in the original star compilation. In the score, a center contributes x_j Σ_i b_ij B^i, a leaf of sign y contributes (B^(g+1)+1)y, and each movable center–leaf edge contributes x_j y. Take

    target = A B^(g+1) + Σ_i B^i U_i + A + Σ_i U_i.

The unit residual is bounded in absolute value by 3A+Σ|U_i|, and each middle residual by A+|U_i|. Repeated reduction modulo B enforces the middle registers and the top digit Σ_leaves y=A. Every ordinary leaf is consequently +1. Then the unit equality follows automatically, since every bundled register contributes the sum of its signed coefficients to the center–leaf products. Conversely the forced leaves and the equations attain precisely the target.

Finally add exactly A+Q isolated eligible sites, each of the **same size B^(g+1)** as the centers. These contribute neither linear degree nor edge products. The ordinary sites' sign sum is A+Q, so balance forces every isolated sign to −1. There is no choice of which isolated site to use. The original clique-to-sign bijection remains exact in both directions, and all fibers remain positive (the movable sizes are at least two). The underlying triangles retain their original physical page audit; the added isolated fibers create no pages or score contributions.

The only sizes are one, the g leaf sizes, and the center size. A useful adversarial check: if one adds even a single *extra* isolated site, balance need not force its sign, and the reduction can cease to be parsimonious. The proof needs exactly the known deficit, not a slack reserve.

## What the two radices buy

The first radix reduces the number of distinct size symbols, but its coefficients are paid for in physical helper multiplicity: a block with r equations raises the polynomial description exponent by O(r). The second radix itself only contributes binary bits to each physical size. These are different resources, just as the archive's [mixed-radix divisor addressing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos-straus-linear-clock-mixed-radix-packing.md) separates address packing from the realization of a clock. The score equation alone forgets isolated signs; the balance read restores them only because they are forced at an extreme.
