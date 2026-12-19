# Optimal Rule 126 depth banks for any positive number of outliers

The [two optimal five-read banks](https://github.com/eliottcassidy2000/math/blob/72fbc363af5bffaa40b1e0b35e212af04ed04822/research/rule126-one-outlier-optimal-five-depth-bank.md) are the entire seed for the sharp placement law. With e≥1 arbitrary bad reads and the minimum budget 2e+3 reads, the only eventual optimal banks in the local weighted-envelope model, in offsets below deepest depth N, are

    {0,1,…,2e, 2e+2, 2e+6}
    {0,1,…,2e, 2e+2, 2e+7}.

Their normalized leading worst-case constant is r^(2e−2)(r+1)²/2, r=ρ/θ, and their unique active triple is {2e−2,2e−1,2e}. The statement holds for every fixed e as N grows; it does not require an e-dependent exhaustive search.

For an offset bank B define its limiting cost as the maximum of

    G(i,j,k) = r^i/[(i−j)(i−k)] + r^j/[(i−j)(j−k)] + r^k/[(i−k)(j−k)], i>j>k,

over its triples. The previous overlap proof gives precisely this objective for the sharp 2e+3 budget. Translation by s multiplies every G by r^s. In any size-(M+1) bank beginning at zero, remove zero and translate its tail back to zero. If the removed translation is s≥1, the cost of the original bank was at least r^s times the optimal size-M cost C_M. Thus C_(M+1)≥r C_M; equality forces s=1 and an optimal tail.

Conversely prepend a new zero to the translate by one of either size-M winner, starting at M=5. The translated tail contains 1 and 2 at each stage. New triples (i,j,0) with j≥2 cost strictly less than (i,j,1), because for i,j fixed the cost strictly increases with k. Triples (i,1,0) with i≥3 cost strictly less than (i,2,1): compare each of the three positive terms directly. The sole remaining triple (2,1,0) costs C₅<r C_M. Hence prepending zero costs nothing beyond the forced translation. Starting from the certified size-5 seed, induction establishes exactly two winners, a unique active triple and C_M=r^(M−5)C₅ for every M≥5, including even M as a mathematical intermediate.

For the finite-depth local coefficients the same bounded-offset argument in the seed note applies for each fixed M: if the largest offset grows, one term using it outruns any bounded normalized cost, including when that offset exceeds N/2. Among bounded offsets all losing banks have a strict limiting cost gap, and all nonactive triples in the winners have strict gaps. The two active triples are identical in physical depths, so the exact local tie survives for large N.

This applies to the public Rule 126 contact readout under the stated error envelope. It is not an assertion about actual noise attaining that envelope or the Rule 30 prizes.