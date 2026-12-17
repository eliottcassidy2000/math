# Fixed physical edge reads: exact errors, erasures, and bank count

**PROVED for the known-component read model.** Start with the [one-lie tetrahedron inventory](https://github.com/eliottcassidy2000/math/blob/5768862c3be4521083aad242def9eba94e7d53d9/research/gilbreath-pascal-tetrahedral-component-exact-read-budgets.md) and the [two-lie mixed bank](https://github.com/eliottcassidy2000/math/blob/014599f6dbb3c15827e2cc1cd9c205da7c0aaf3d/research/gilbreath-pascal-tetrahedral-two-lie-mixed-bank.md). Here the hidden object is an edge of K_b, b≥4. The available probes are one incidence bit per vertex, and c separately readable equality addresses per edge. Other subsets and all adaptive strategies are outside this theorem. This is the [actual observation layer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md), not an assertion that a Pascal component supplies arbitrarily many physical copies.

For t wrong bits and e flagged erasures the needed distance is D=2t+e+1: distance≤2t+e permits overlap (erase up to e distinguishing sites and split the remaining differences), and distance≥D prevents it. For D≥2 write E=binom(b,2).

| Required distance | Capacity per edge needed | Minimum fixed reads | All optimal banks |
|---|---:|---:|---|
| D=2k | c≥k−1 | b+(k−1)E | every vertex and k−1 copies everywhere |
| D=2k+1, k≥1 | c≥k | b+kE−floor(b/2) | every vertex, k−1 copies on a maximum matching, k copies elsewhere |

Thus for K₄ and lies only the exact cost is 6t+2, and when there are t copies per edge, exactly 3t² optimal physical banks. In general for odd distance, choose any maximum matching (there are b!/[2^h h!(b−2h)!], h=floor(b/2)); then choose each required number of copies independently. For even distance there are binom(c,k−1)^E banks. Physical copies are distinct slots; there are no rereads.

## Proof

Write p_v∈{0,1} for whether a vertex probe is in the bank, P=Σp_v, and x_uv for the number of equality reads for edge uv. At a common vertex w, comparisons of two hidden edges wu,wv have Hamming distance

    x_wu+x_wv+p_u+p_v.

In particular capacity below the displayed threshold is impossible even with all vertex probes. Set z_wu=x_wu+p_u−k for each neighbor u of w. In the even case the pairwise sums z_wu+z_wv are ≥0, so on each star their individual sum is ≥0, with equality only when all are 0 (sum the pairwise bounds and use b−1≥3). Summing across all stars gives 2Σx+(b−1)P≥b(b−1)k, hence the read count is at least b(b−1)k/2−(b−3)P/2. It is minimized only at P=b, when the displayed uniform allocation attains equality. Disjoint edges are automatically at greater distance because all four of their incident vertices differ.

In the odd case all pair sums of the integral z's are ≥1. On a star with m=b−1 neighbors their sum is at least m−1; equality is attained only when there is one zero and the others are one. Indeed if the minimum is 0 the others are at least 1; if it is 1 all are at least 1; and if it is −a<0 all the others are at least a+1, giving at least m−1+(m−2)a. Summing over stars now gives 2Σx+(b−1)P≥b(b−1)k+b(b−2). Adding P to the read count gives a lower bound whose rounding at P=b is exactly b+kE−floor(b/2). For P<b the raw bound increases by (b−3)/2 per omitted vertex. If b is even the bound at P=b is integral, so any omission is strictly worse after rounding. If b is odd, b≥5 and the increase is already at least one, again strictly worse.

With P=b, equality leaves zero total star surplus for even b, and one for odd b. In the latter case no entry can be negative (it would spend at least m−2≥2 surplus at its star). Nor can an entry exceed one: the same edge count supplies both incident stars, and each of them would need a positive surplus. Thus every edge has x=k−1 or k, with the low edges forming a matching; the total read count forces maximum size. Such a bank works since adjacent edges never both have low multiplicity and opposite edges differ on four vertex probes. This also proves all the counting and minimal capacity claims. The proof prices a named finite observation bank; it does not recover the component label or realize the read pattern among primes.
