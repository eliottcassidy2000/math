# A finite rounding algorithm for the fixed-rank A203069 record frontier

Euler's [fixed-rank frontier](https://github.com/eliottcassidy2000/math/commit/63a58cb0fa5504bb893bdd2da3e176a144275af6) reduces the asymptotic distinct-(difference,sum)-record optimization to choosing at most r prefix words d_k=2^k−1. This note optimizes that choice in a finite candidate list. For meaningful target coverage α in (0,1−2^(−r)], use its binary expansion terminating in zeros when dyadic.

For prefix indices k₁<⋯<k_s the coverage is Σ_i2^(−k_i) and the prime-record coefficient is
    2^(1−k₁) Π_{i=2}^s (1+2^(−(k_i−k_(i−1)))).
Indeed, replace the prefix generators after the first by successive XOR differences. The resulting disjoint blocks have lengths k₁,k₂−k₁,…; only the first block has the least significant bit set. All odd masks take that block and an arbitrary subset of the other blocks. Summing 2^(1−weight) proves the product.

## At most r candidates

Scan the binary expansion of α. For each block of zeros before one of its first r ones, keep only the last zero of the block. A candidate copies all earlier bits of α, turns that zero into a one, and sets all later bits to zero. Also keep α itself if it has at most r ones. Evaluate the product above at these candidates and take the minimum. There are at most r candidates: if equality is an option with s≤r ones, the last zero block before the final one can also be discarded, because equality is itself cheaper than switching that preceding zero (the same earlier prefix, but a later appended 1).

To prove the rule, consider the first bit where any strictly feasible binary word exceeds α. It is a zero of α switched to one, with all previous bits matched. Dropping any subsequent ones preserves feasibility and decreases cost strictly, since every extra factor exceeds 1. Within a zero run the copied prefix is fixed and shifting the last added bit to the right decreases the cost: the leading power decreases if it is the first one, and otherwise the last factor decreases. Thus only the right endpoint of each eligible zero block can be optimal. For non-dyadic α, no feasible first strict excess occurs after matching its r-th one. For dyadic α the same argument applies or α is a feasible equality; strict excess after all its ones is more expensive than equality. This gives the claimed list.

Rounding to the smallest feasible binary coverage alone is wrong. At rank three and α=11/16, the choices are α itself, with bits {1,3,4}, and 3/4 with bits {1,2}. The latter pays 3/2 instead of 15/8 while providing more actual successor coverage. This is exactly why whole zero blocks matter rather than a generic one-objective greedy rule.

This rounding rule counts distinct records. Counting unordered repair pairs instead weights each record of a word d by 2^(w(d)−1); the frontier here does not optimize that weighted metric.
