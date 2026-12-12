# Colored metagraph boundaries: the Durfee square is the exact symmetric readout threshold

The [uniform module cover vector](https://github.com/eliottcassidy2000/math/commit/2644dcaedaad80b2f492d2e825a05736e865c8af) stores the number of components. If outsiders distinguish d boundary colors, keep for each component the **paired** start and end colors, not separate margins (as in the [ordered seam calculation](https://github.com/eliottcassidy2000/math/commit/25d30812ed079e6c8f3317c7a07281a4fbec7b5c)). Here is a complete blindness calculation for one natural, symmetric family of weighted gluing reads.

For k unordered disjoint directed paths covering the block, write one variable X_ab per path with start color a and end color b. Sum the products over covers to get a degree-k polynomial C(X). Everything below is over characteristic zero. A signed cover array is any signed linear combination of these degree-k monomials.

## Trace probes and their boundary meaning

A connector Y_ba carries the end color b of one component to the start color a of the next. Fix a list μ of positive outer-chain sizes summing to k. Assign the k components to those ordered chains, and on each chain weight every gap by Y and also weight the last-to-first color pair by Y. The last weight is only a boundary probe, not a closing arc: the outer objects remain paths. Denote the result by W_μ(Y). Then
```
W_μ(Y) = C(∂_X) ∏_(j) tr((XY)^(μ_j)) |_(X=0).
```
The derivatives distribute the particular components to the available positions, including the factorial for repeated endpoint types. With one outer path, the labeled two-sentinel gap probe at its maximal number of internal runs gives the polarized version: each labeled gap has its connector matrix, and a marked source-start/sink-end product supplies one rank-one wrap matrix. The sum is symmetric in all k connectors, since the choice of where to place the wrap in the cyclic trace is absorbed by rotating the internal component assignment. Rank-one matrices span all matrices; polarization says this reader is equivalent to knowing tr((XY)^k) against C for every Y. For multiple outer paths we specify the **common Y** trace family above, or its full symmetrization over connector labels; we do not claim that more general, independently marked nonsymmetric probes have the same kernel.

## Exact visibility by partition shape

The degree-k matrix polynomial space has a multiplicity-free Cauchy decomposition indexed by partitions λ of k with at most d rows. Its λ summand is spanned by the matrix coefficients of the Schur functor S_λ(X). The trace product has the standard character expansion
```
∏_j tr((XY)^(μ_j)) = Σ_(λ) χ^λ(μ) tr(S_λ(X) S_λ(Y)).
```
For each λ the coefficients of the separate Y block span all of the matching X block whenever χ^λ(μ)≠0. One way to see this is that the matrix entries of S_λ(Y) form a basis of that Cauchy summand; different λ summands are independent. Pairing with C via derivatives gives the dual statement: precisely the components with a nonzero character value at an allowed μ are visible.

If at most r outer paths are allowed, the visible shapes are **exactly those with Durfee rank at most r**. By the Murnaghan–Nakayama rule a nonzero character value at μ needs a border-strip decomposition with |μ| parts. A ribbon meets at most one square on the main diagonal, so at least rank(λ) parts are necessary. For sufficiency, specialize the Schur function at t variables all equal to 1. Its power-sum expansion is Σ_μ χ^λ(μ)t^(number of parts of μ)/z_μ, while the hook-content formula gives a zero of exactly rank(λ) at t=0. Thus at least one class with that many parts has nonzero character.

Consequently the sharp universal number of outer paths for this symmetric reader is
```
min(d, floor(sqrt(k))).
```
A partition with that diagonal length exists at size k with at most d rows, by taking the square and extending its first row. This is a lower bound for arbitrary **signed cover arrays** in this reader, not a claim that every invisible signed direction is the difference of two individual tournaments.

## The first missing mode: two colors, four internal paths

One outer Hamilton path sees only hooks. At d=2, k=4 the first invisible partition is (2,2), a one-dimensional mode:
```
det(X)^2 = X_11²X_22² − 2 X_11X_12X_21X_22 + X_12²X_21².
```
For every Y, the one-chain probe annihilates this mode; the two-chain probe of shape (2,2) gives 24 det(Y)². To check directly, apply det(∂)^2 to tr(X⁴) and tr(X²)²: the former is 0 and the latter 24. Substitution X↦XY multiplies both answers by det(Y)². This missing component is present in real cover data: a transitive eight-vertex block, with four color-1 vertices before four color-2 vertices, has coefficient 49 on X_11²X_22² (two independent partitions of four labels into two nonempty parts), and both other displayed monomials have coefficient zero because no path can go from color 2 to color 1.

References: [Akin–Buchsbaum–Weyman, Cauchy decomposition](https://jerzyweyman.com/wp-content/uploads/2022/11/Publ1-Schur-Functors-and-Schur-Complexes.pdf#page=36); [Stanley, Durfee rank and minimal border strips](https://math.mit.edu/~rstan/pubs/pubfiles/123.pdf). This gives a square-diagram obstruction at a recursive boundary, not an absolute-shtuka identification.
