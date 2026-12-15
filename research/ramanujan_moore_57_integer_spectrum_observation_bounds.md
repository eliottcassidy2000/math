# Integral spectral rounding and a three-branch observation bank

In the hypothetical degree-57 Moore graph, any induced six-cycle-free remainder has at most **914** vertices, improving the [917-site fractional bound](https://github.com/eliottcassidy2000/math/blob/5ce0de0f94f7e17dadea089f062298c8c9513176/research/ramanujan_moore_57_ferrers_spectral_pin_lower_bound.md). The [observed-guard minimax dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/b385d82fbc25cd1611882584ccdb0fd57760d195/abstract-concepts/observed-guard-repair-weighted-transversal-moore-seven.md) then gives a conditional **2,336–3,055** bracket on worst-case observed queries. The lower bound here permits pentagons throughout, and is separate from the [51–56 imposed-pin interval](https://github.com/eliottcassidy2000/math/blob/058e737851d1fb5519b5a13a41dbf2e57c3c6108/research/weil-moore-57-pin-lower-bound-51-overlap.md).

## The spectral defect is an integer variance

Let x be the indicator of a survivor set of size m and let a be its induced average degree. With A the adjacency, the vector y=(A+8I)x has integer coordinates and mean q=m/50. Write z=x−(m/3250)1. On the orthogonal complement of the constants, the two eigenvalues give (A+8I)²=15(A+8I). Consequently
```
Σ_v(y_v−q)² = 15 zᵗ(A+8I)z = 15m(a+8−q).
```
A list of integers with mean q has variance at least θ(1−θ), θ=q−floor(q). Indeed each integer y satisfies (y−floor(q))(y−ceil(q))≥0, and averaging gives the bound (the integral-mean case needs no correction). Thus
```
a ≥ q−8 + 3250 θ(1−θ)/(15m).
```
The underlying spectrum, not just its least eigenvalue, turns rounding into a positive error term. The old short-path bound a[(a−1)²+1]≤m−1 rules out m≥918 even without rounding. Substituting the new bound rules out m=915,916,917. Here is the integer sign test (a is bounded below by N/D):
```js
for(let m=915n;m<=917n;m++){
 const r=m%50n, D=15n*m*2500n;
 const N=(m-400n)*750n*m+3250n*r*(50n-r);
 if(N*((N-D)**2n+D*D)<=(m-1n)*D**3n) throw Error(m);
}
```
Therefore the all-unchanged transcript must remove at least 3250−914=2336 sites, regardless of adaptive choices.

## A fixed bank leaving 195 sites

Use the [distance-two branch description](https://github.com/eliottcassidy2000/math/blob/b76408c41295c20f00cd89ff2ebcca69ad14e14d/research/moore-ferrers-two-move-hexagons-from-distance-two-cover.md) of a root. There are 57 branch centers with 56 leaves each, and two different leaf groups are joined by one perfect matching. Retain the root and 54 of the centers. Retain leaves only in the **other three** branches, whose centers are not retained. The three groups of leaves form a two-regular simple graph on 168 vertices, because a vertex has exactly one neighbor in each other group. Every component runs through the three groups in cyclic order, so its size is a multiple of three. By girth five it has at least six vertices. Remove one leaf per cycle, at most 28 leaves. The root and its retained centers form a separate star (centers touch only their own leaf group), so the resulting induced graph is a forest with at least 1+54+168−28=195 sites. Querying its complement guarantees lasting balance whatever the colors; this pays at most 3055 queries. No existence of the degree-57 graph, nor optimality at either endpoint, is asserted.

The separation is the same one highlighted in the [marked Moore atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md): integer local degrees sharpen the quotient spectrum, while a specified physical branch matching yields a certificate for every continuation. A next test for the observing upper bound is to retain four branches and use their actual triangle return permutations; simple degree counting no longer determines the residual cycles.
