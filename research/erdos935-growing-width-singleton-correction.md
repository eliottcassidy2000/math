# A critical-width constant in the powerful fraction transfer

The [pointwise transfer for #935(iii)](https://github.com/eliottcassidy2000/math/blob/899f5e91b825f34085c522bbd1dfd46ad01efc82/research/erdos935-part-iii-from-powerful-progressions-preprint.md) uses the announced [triple estimate of Theorem 1.2(ii)](https://mathcommunity.github.io/oai-math-revised/papers/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/). The following deduction assumes that estimate, without auditing its height proof.

For k consecutive sites starting at n put m=floor(k/3), χ=5/3−√(5/2), and M the product. Use m disjoint consecutive triples. A charge to the product of singleton primes in one triple must come from a distinct site of exact p-valuation one. For p<k there are at most ceil(k/p)−floor(k/p²) such sites, subtracting the guaranteed p² hits. For p≥k no charge can disappear on merging the triples. Therefore
```
Q₂(M)/M ≤ E_k 2345^m n^(−χm),
E_k = ∏_(p<k) p^[ceil(k/p)−floor(k/p²)].
```
With C=Σ_p log(p)/(p(p−1)) and C₂=Σ_p log(p)/p², one has log E_k=k log k−(C+C₂)k+o(k). In fact the sum of ceil(k/p) log p is log(k!)+θ(k) minus the higher-power valuation sum and an O(log k) endpoint term: replacing floor by ceil adds one except on primes dividing k. By Stirling and the prime number theorem the k terms in log(k!)+θ(k) cancel, while dividing the higher-power sum by k gives C by dominated convergence. The same limit for guaranteed square hits is C₂.

Thus for k∼b n^(χ/3) with any 0<b<κ=exp(C+C₂−log(2345)/3), the retained fraction is at most exp(−(log(κ/b)+o(1))k). The floor in m costs O(log n)=o(k). Subtracting guaranteed square hits multiplies the cutoff constant by exp(C₂) compared with counting all divisibility hits. This is a guaranteed range from the stated correction, not an optimal arithmetic threshold or a conclusion about #935(i).
