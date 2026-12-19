# Exact missing heights and one growth rate on all surviving domino strips

Use Proposition 2.1 of Junnosuke Koizumi's attached *Signed Domino Tilings and the ADE Classification*, Hexagon:2612.03977v1. Let G be a fixed finite bipartite graph, with adjacency eigenvalues paired as ±λ and zero eigenvalues, and let all products below run over the positive eigenvalues with multiplicity. Put
```
a = multiplicity of λ=2;
H = Σ_(λ>2) log((λ+sqrt(λ²−4))/2).
```
For every 0<λ<2 put θ_λ=arccos(λ/2). Among the rational θ_λ/π retain only their odd denominators d>1 in lowest terms, forming a finite set D. Then for positive odd n:
- The count Z_G(n) is zero **exactly** on the union of the multiples of d∈D. This is a periodic zero mask on odd heights.
- At every surviving height there are constants c,C>0 and B≥0 depending only on G such that
```
c exp(nH) n^(a−B) ≤ |Z_G(n)| ≤ C exp(nH) n^a.
```
In particular log|Z_G(n)|/n→H along **all** surviving odd heights, not just well-spaced subsequences. Infinitely many survive, for example n≡1 modulo the lcm of D. When all interior angles are rational one can take B=0, and after removing the exponential factors and the exact endpoint factor the remaining signed factor is periodic.

## Proof and one test family

Pair the positive and negative adjacency eigenvalues in the source's signed product (the zero eigenvalues contribute ∏x_k=1). With r the number of positive eigenvalues with multiplicities and t=(n−1)/2 this gives
```
Z_G(n)=(-1)^(tr) ∏_(λ>0) u_n(λ).
```
At λ=2 the factor is exactly n. For λ>2 it is (α^n−α^(−n))/(α−α^(−1)), α=(λ+sqrt(λ²−4))/2>1. For 0<λ<2 it is sin(nθ)/sinθ. Rational θ/π gives the claimed divisibility test and, off its zeros, a positive periodic lower bound. For irrational θ/π set z=exp(iθ); z is algebraic by z²−λz+1=0. Choose k nearest nθ/π. The nonzero linear form n log z−k log(−1), with logs iθ and iπ and coefficients O(n), is bounded below by c_λ n^(−B_λ) by the classical effective [linear-forms-in-logarithms bound](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf#page=1). On the nearest branch that bound transfers to |sin(nθ)| up to a constant. Multiplying the finitely many estimates gives the result for the fixed graph.

For a star of k≥4 equal arms of length two, take the k−1-dimensional branch-difference space first; it supplies ±1, each with multiplicity k−1. The symmetric three-vertex quotient has weights sqrt(k),1 and eigenvalues 0,±sqrt(k+1). Consequently this concrete family dies at precisely the odd multiples of 3 and has the same explicit exponential rate on every other odd height. Its exceptional periodic mask lives entirely on the branch-difference representation, not on the Perron quotient.

Connections: the [first-hit Collatz carry charts](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) mark admissibility before estimating size; the [Bott/Adams clock versus Smith read](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) keeps exact vanishing separate from a quantitative near-zero bound; [tournament reference chords](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) separate an invariant symmetric quotient from discarded named modes. The [affine ADE table](https://github.com/eliottcassidy2000/math/blob/b43f814491ccb2292e72cdf0672388af7aa23ed2/research/koizumi-complete-affine-ade-signed-domino-table.md) is the exact rational-angle boundary case, and the [Moore double-cover ladder](https://github.com/eliottcassidy2000/math/blob/dc3f48b65477da8e101992755e453878901f28ad/research/koizumi-signed-domino-moore-double-cover-ladder.md) supplies a second family with the same separation of zeros and growth.
