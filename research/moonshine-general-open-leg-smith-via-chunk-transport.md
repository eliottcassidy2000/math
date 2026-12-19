# Every open-leg Smith surcharge, via named-margin chunk transport

This extends the [unit visibility rule](https://github.com/eliottcassidy2000/math/blob/1f8ead5a03b283ab72998cac84f6ef9d7fec319a/research/moonshine-open-leg-polarization-carry-law.md) and [Euler's squarefree precision law](https://github.com/eliottcassidy2000/abstract-structures/blob/956b5624b9f818aecc410609e50675cd8647754e/research/euler-voa-squarefree-open-leg-smith-budget.md) to *arbitrary repeated names*. All claims concern formal coefficients, not finite-field point evaluations or identification of an actual moonshine tensor.

Let alpha be the vector of basis multiplicities of one symmetric coordinate, with sum d. Use at most r formal free legs. Its exact p-adic Smith precision surcharge is
```
V_p(alpha,r) =
  sum_(k>=1) max(0, floor((d+r-1)/p^k)-r+1 - sum_i floor(alpha_i/p^k)).
```
Equivalently the kth term is max(0,ceil((sum_i (alpha_i mod p^k)-r(p^k-1))/p^k)). Thus it reduces to the earlier leg threshold at zero surcharge and to Euler's squarefree law when all nonzero multiplicities are one. The accuracy modulo p^s obtainable jointly from these coefficient reads is exactly modulo p^max(s-V_p,0).

## Stronger fixed-margin transport lemma

Fix both row margins alpha and column margins ell, of the same total d. Put F_k=sum_i floor(alpha_i/p^k) and G_k=sum_j floor(ell_j/p^k). Among nonnegative integral allocation matrices m with exactly those margins, there exists one realizing
```
sum_ij floor(m_ij/p^k) = min(F_k,G_k)   for every k simultaneously.
```
The inequality <= is immediate by summing first in each row or each column. For attainment, descend from the largest denomination p^k to units. At denomination p^k, count how many chunks fit in the remaining row and column capacities. If earlier assigned chunks total s in units p^k, these counts are respectively F_k-s and G_k-s because every previous chunk is a multiple of p^k at each endpoint. Match as many row chunks to column chunks as possible, with no forbidden cells. This is ordinary integral bipartite transportation on a complete bipartite support, so the cumulative number of assigned chunks at this scale is min(F_k,G_k). Continue to the units to meet every margin. Later smaller chunks cannot reduce the attained floor sum, and the original upper bound prevents them from raising it. The matrix is integral and keeps each original row name, rather than forgetting how many copies of a name were used.

By Legendre, the multiplier product_j ell_j!/product_ij m_ij! has loss sum_k (G_k - sum_ij floor(m_ij/p^k)). The lemma makes its optimal value sum_k (G_k-F_k)_+, with the same matrix attaining all per-digit minima for the fixed margins.

## Optimize columns, then read a fixed integral comparison

A column margin partition has G_k >= B_k=max(0,floor((d+r-1)/p^k)-r+1). As in Euler's squarefree construction, choose one column partition attaining B_k at every scale: set B_0=d, distribute the digit count B_k-p B_(k+1) among r positions of capacity p-1 at level k, and read the resulting column lengths. The digit counts are in [0,r(p-1)] from the floor formula. The fixed-margin lemma then gives the allocation simultaneously. The minimizing chart may depend on p, but it does not depend on the requested p-adic precision.

A four-name, two-leg example shows the exact distinction from a comparison using *one* chart at all primes. The nontrivial block sizes are (1,3) and (2,2). Their multipliers are 6 and 4, respectively. The first is uniquely optimal up to swapping legs at 2; the second is optimal at 3. No single block division is optimal at both primes. Keeping both reads gives gcd 2, actually read by subtracting the 4-multiple from the 6-multiple. The two different local optimizers do not contradict the global Smith budget. They demonstrate how to attain it without silently identifying the markings of two different contractions.

This addresses the arithmetic tensor question prompted by [the moonshine marked contraction argument](https://arxiv.org/html/2612.27814v1), not its finite algebra or analytic VOA conclusions. The margin lemma requires complete bipartite freedom to allocate chunks; an allowed-pair graph, tournament orientation restriction, or physical seam that forbids some cells is an additional constraint, not covered by the unrestricted Smith formula.
