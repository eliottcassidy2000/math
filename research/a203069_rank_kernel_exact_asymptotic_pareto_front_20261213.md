# Exact asymptotic prime-price frontier at fixed XOR rank

Extend the [prime-price lower bound and maximum-coverage rigidity](https://github.com/eliottcassidy2000/math/commit/91737ce28cf1f0f4bfff366ce0093fe37fdc6888). Fix rank r≥1. For a finite set I of positive indices of size at most r, write d_i=2^i−1 and
```
coverage(I) = Σ_(i∈I) 2^(−i),
price(I) = 2 Σ_[odd J⊆I] 2^(−wt(xor_(j∈J) d_j)).
```
Here odd means J has odd cardinality. The exact least limiting prime-price coefficient for limiting successor coverage at least α is the minimum of price(I) over coverage(I)≥α, for 0≤α≤1−2^(−r). The coefficient counts distinct (XOR difference, prime sum) records divided by q/log q. An odd mask of weight w represents each record on 2^(w−1) unordered repair pairs; those pairs must be priced separately. Arbitrarily varying kernels are allowed. This is not a formula for the finite 64-row minimum.

**Lower bound.** Along a subsequence realizing the liminf of the coefficient, extract a diagonal subsequence on which the membership of every fixed prefix d_i stabilizes. The stable prefix set I has size at most r since prefixes are independent. The coverage formula in the source and the geometric tail bound imply the coverage limit is coverage(I). For any fixed odd J⊆I its XOR is in the kernel eventually, and different J give different XOR masks. The fixed-mask prime progression formula pays the indicated total; other contributions are nonnegative. The same subsequence argument shows that the minimum in the statement is attained: take any infimizing sequence of index sets, stabilize membership, and use continuity of the geometric coverage sum and lower semicontinuity of the finite forced price.

**Construction.** Keep the span of the prefixes in I. If fewer than r generators are present, add r−|I| generators, each supported on its own disjoint high interval of L bit positions, with every bit on that interval set. Leave at least one zero position between the old support and these intervals, so that no combination involving a new generator can be a prefix. For fixed L this is a fixed low-bit kernel, and the source gives its exact prime coefficient. Every odd mask using a new generator has weight at least L, so they add at most 2^(r+1−L) to the coefficient. First let q grow for each L, then increase L sufficiently slowly with q (a diagonal choice based on finitely many fixed progressions at each stage). This realizes coverage(I) and price(I) with exactly rank r. The proof does not use uniform prime estimates for growing moduli.

Thus the sharp coefficient for a specified limiting coverage is not generally twice that coverage: it also reads odd multi-prefix words forced by linear closure. Up through two prefixes no extra term occurs. For exactly three stable prefixes a<b<c the price is
```
2·coverage({a,b,c}) + 2^(1−(a+c−b)).
```
Indeed their triple XOR has precisely the lowest a bits and the consecutive bits in positions b through c−1 (numbering from zero). The term is the exact price of the first non-prefix forced by linear closure. For the covering-maximal rank-three set {1,2,3}, it gives 7/4+1/2=9/4 for records, not unordered pairs.

## Corrected unordered-pair frontier

For unordered pairs, every fixed odd mask pays coefficient one: multiply its record coefficient 2^(1−w) by its exact fiber size 2^(w−1). Thus for positive target α≤1−2^(−r), let k be the least integer with α≤1−2^(−k). The sharp least unordered-pair coefficient is 2^(k−1), when rank at most r is allowed. The stable-prefix lower bound above forces at least k prefixes and therefore at least 2^(k−1) distinct fixed odd masks. For rank *at most* r this bound is attained by the lowest k prefixes. At exact rank r the same lower bound applies, but the long-block padding argument for records does not bound unordered-pair costs, so no exact-rank attainment is claimed here. For α=0 the rank-at-most-r frontier is zero via the empty kernel.
