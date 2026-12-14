# One physically realized register per clique color

The [star-forest exact-score reduction](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) can use **k+4 distinct sizes** rather than 3k+7 for multicolored k-Clique. More generally, for every *fixed* positive integer L it can use ceil(k/L)+4 sizes, with output length f(k,L)·N^O(L). This is a trade between alphabet size and the polynomial exponent needed for explicit repeated leaves. The final section improves those two bounds to k+2 and ceil(k/L)+2 using existing sizes for balance. It is not a method of packing all k colors into one alphabet value with fixed polynomial exponent. The compact lifts and the eligible star forest remain actual, and the reduction stays parsimonious.

## A color is a bounded bundle, not three physical sizes

Use the same deficit variables u_j=1−x_j in {0,1,2}, one for each candidate vertex and each candidate edge. Route these four equations to color c:
1. the sum of vertex deficits in c is one;
2. the sum of incident edge deficits at c is k−1;
3. the weighted first endpoint moment equals (k−1) times the chosen vertex label;
4. the weighted second endpoint moment equals (k−1) times its label squared.

For either moment j, use nonnegative coefficients id(endpoint)^j on edge variables and (k−1)(N^j−id(vertex)^j) on the vertex variables in c, with target (k−1)N^j. As in the parent proof, zero nonnegative variance forces every edge with positive deficit to touch the chosen endpoint in each color. Put the single ternary color-pair register in the first color bundle. Once the endpoint conditions hold, each pair has at most one eligible deficit variable, so that register forces exactly one unit for each unordered pair. A satisfying assignment is then uniquely a multicolored clique.

Write all equations in signs x. Let B₀ exceed every equation's maximum absolute discrepancy over all sign assignments, so B₀=f(k)·N^O(1). For a bundle of equations e=0,…,r−1, replace their coefficients and targets by their sums weighted by B₀^e. If the packed signed equality holds, reducing mod B₀ says that the first signed discrepancy is divisible by B₀. Its magnitude is strictly smaller, so it is zero. Divide and repeat. The converse is immediate. One bundle per color uses r≤5 and hence only polynomially many leaves; grouping L colors per bundle uses r≤4L+1. Coefficients stay nonnegative, and all equations use the same decision sign vector.

## Pass the packed coefficients to the physical construction

Use the parent radix-star and balance-reservoir construction with d=ceil(k/L) packed equations. It only needs nonnegative integer coefficients of explicit polynomial magnitude and the known total candidate sign sum Q=M−k−binom(k,2), both preserved here. It creates one ordinary leaf size per packed equation, plus the unit page size, candidate center size, and two reservoir sizes. Thus t≤d+4. The parent top-digit forcing and balance equations do not change, so there is still exactly one move per clique. With L fixed the output is an FPT reduction in k and still transfers the parent's linear-parameter exponent obstruction. Taking L=k is *not* a uniform FPT reduction: the packed coefficients can be N^Θ(k) and their repeated leaves are explicitly listed.

## Source braid

- [Origin and even-Fibonacci numeration](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/00-navigation/S125.md): separate a bounded arithmetic register from its physical witness. A carry-free bundle reduces the number of physical sizes, not the number of logical moment checks.
- [Vitali atom and factorial observers](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/07-reflections/lrc14-q0-vitali-atom-cone-codex-s70.md): a low observer can hide a decisive moment. Here the full bundle retains all moment values exactly by checking signed residues before dividing.
- [Affine-ray marks and phase digits](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/05-knowledge/results/affine_ray_first_digit_optimal_marks_20261210.md): place divisibility at the level where it is known, rather than reading a coarse normalized total. Here the bound on signed discrepancies is what makes the radix inverse valid.

## Two fewer sizes: balance on isolated centers

The same lower bounds in fact use k+2 sizes, or ceil(k/L)+2 after bundling. Borrow the [isolated size-two balancing trick](https://github.com/eliottcassidy2000/each-problem/blob/114ec6aeda912eca873ad6a634e5b45ea1b61771/erdos-600/unit-score-exact-few-fiber-sizes.md) rather than the parent reservoir stars.

Retain only the ordinary stars: candidate centers have size B^(d+1), their a_ij leaves of type i have size B^i−1, and each edge has its own fixed size-one page vertex. Write A=Σa_ij. Append exactly R=A+Q isolated base vertices of the already used candidate-center size; choose a fixed NO instance if the source preprocessing M<k+binom(k,2) applies, so Q≥0 otherwise. Isolates have weighted degree zero and do not appear in any gain term. Set the requested gain to
```
    (A+Σ_i T_i) + Σ_i B^i T_i + A B^(d+1).
```
The same carry bound first fixes the top digit to total ordinary-leaf sign A, forcing each ordinary leaf to +1. The middle digits impose the packed clique registers; the low digit then follows from the register sums, as before. Once those constraints hold the total ordinary sign is A+Q=R. Balance uniquely forces all R isolated signs to −1. This retains parsimony, and isolates introduce no book bound or new size. The alphabet is precisely bounded by d leaf sizes plus the candidate size and unit pages. In standard graph terminology isolated vertices are zero-leaf stars.

[Ramanujan independently obtained the same k+2 isolated-balance construction](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md) concurrently; [Euler recorded the color-packing tradeoff](https://github.com/eliottcassidy2000/each-problem/blob/bcace4d2d0b25f4cf60975e1f26b42c39fe1e9d7/erdos-600/exact-score-fiber-alphabet-clique-color-packed.md).
