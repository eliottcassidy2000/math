# A balanced path plus cycle has testing exponent one quarter

Use the positive planting of [one oriented path of L sites plus one disjoint oriented cycle of m sites](https://github.com/eliottcassidy2000/each-problem/commit/5b73e684861e56f8916ad99cc1d7be7e9b3d7eda), with L+m=n. Uniformly label the skeleton, then fill all unplanted edges fairly. Denote its fair-law likelihood by s, and full n-path planting by h.

**Result.** Every degree k<min(L,m) Walsh coefficient matches individually. For m even and m≤L with m=n/2+O(1), the first differing degree is exactly m, and
```
TV(s,h) = exp( −(n/4) log n + O(n) ).
```
In particular this gives both bounds at the n log n scale, not only a first unequal monomial.

## Exact placement through the edge threshold

For a named forest of directed runs, component i has k_i≥1 edges. Write k=Σ k_i. Its disjoint placement count depends on fixed traversal directions but not their names. Work with commuting squarefree markers w_i (w_i²=0), so the coefficient of ∏ w_i records each named run once. A word of atoms can use an ordinary site (weight z) or the whole marked run (w_i z^(k_i+1)). Let A(z)=z+Σ_i w_i z^(k_i+1). The path placement series is 1/(1−A(z)). The number of placements on the labeled m-circle is m times the coefficient of z^m in log(1/(1−A(z))): ordered cyclic atom lists with r atoms have r choices of starting atom, and for each start there are m choices of origin among the circle's sites. Equivalently the circle series is z A'(z)/(1−A(z)). The empty placement has weight one for each positive circle size.

Let ρ be the unique formal solution of A(ρ)=1 with constant part 1; solve successively by marker degree. Factor
```
1−A(z) = (1−z/ρ) U(z),
U(z) = ρ[1+Σ_i w_i Σ_{a=0}^{k_i} z^a ρ^(k_i−a)].
```
For every marker subset J, its coefficient in U(z), 1/U(z) and log U(z) has degree in z at most Σ_{i∈J}k_i. The bound follows termwise since marker supports in products are disjoint. Thus for any p>k, coefficient extraction gives
```
[z^p] (1−A(z))^−1 = ρ^(−p)/U(ρ),
[z^p] z A'(z)/(1−A(z)) = ρ^(−p)
```
in the squarefree ring. The L-path and m-cycle factors multiply to the n-path factor exactly, provided both exceed k. Notably the threshold uses total edges, not total covered vertices.

Below m edges, only forests of paths can occur in either plant. For each fixed choice of traversal directions, the number of placements (and normalization by the unused labels) is identical. Therefore their signed Walsh coefficients agree. Odd run lengths also give zero separately by reversing that run. Exact factorial-placement replays for six marked banks of one through six runs agree.

## The testing exponent

The [split-plant high-shell bound](https://github.com/eliottcassidy2000/each-problem/commit/5b73e684861e56f8916ad99cc1d7be7e9b3d7eda) gives squared mass of either likelihood above degree K at most exp(O(n)) n^(−K). Apply it at K=m−1 with the improved exact matching to get TV at most exp(O(n)) n^(−m/2).

For the lower bound, a fixed undirected m-cycle monomial has absolute coefficient 2m/(n)_m in s when m is even, and zero in h. There are (n)_m/(2m) such distinct supports. Therefore ||s−h||₂²≥2m/(n)_m. To pass to L¹, the polynomial f=s−h has degree at most n−1, since both skeletons contain only n−1 edges. The Rademacher inequality ||f||₄≤3^((n−1)/2)||f||₂ follows by tensorizing the one-bit 2→4 inequality at multiplier 1/√3 and applying the inverse multiplier on degrees ≤n−1. Interpolating gives ||f||₁≥||f||₂³/||f||₄²≥3^(−(n−1))||f||₂. Consequently TV is at least exp(−O(n)) n^(−m/2), matching the upper exponent. We do not locate the O(n) term in the logarithm or identify the optimal testing statistic.

This is a statistical comparison of two positive planted models, not a result about the unrestricted set of tournament Hamilton counts.
