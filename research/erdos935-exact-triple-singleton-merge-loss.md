# Exact singleton merge loss for disjoint triples

Let k≥4, m=floor(k/3), L=3m. For the first m disjoint triples T_j of a k-site block with product M, set P(x)=∏_{v_p(x)=1}p. The exact maximum of ∏P(T_j)/P(M) over starts n is
```
2^ceil(m/4) · ∏_(3≤p<L) p^[ ceil(L/p)−floor(ceil(L/p)/p) ]
            · ∏_(L≤p<k, p≥3) p .
```
This optimizes the merge correction, not the joint size of the triple singleton factors.

For each prime p≥3, no triple has two multiples of p. Its numerator exponent is therefore the count of exact-valuation-one sites among the first L. If p<L, choose an n mod p giving c=ceil(L/p) multiples in this prefix. Their quotients by p are consecutive. Varying n by multiples of p makes their first quotient arbitrary modulo p, so the minimum number divisible by p is floor(c/p). Thus the maximum numerator count is c−floor(c/p): for fewer multiples this count cannot grow, since s−floor(s/p) is nondecreasing. The maximum has at least two multiples (not necessarily both simple), so the full block contributes no denominator at p; this attains the loss. For L≤p<k the prefix has at most one multiple. Take n≡p mod p² so sites 0 and p both contribute, but only site 0 lies in the prefix. For p≥k the ratio has no contribution because any numerator prime survives in the full product.

For p=2 the block has at least two multiples, so there is no denominator. A triple contributes precisely when its middle site is 2 mod 4, since otherwise it has two even sites or its unique even site is divisible by 4. The middle sites progress by 3, so varying n mod 4 gives a maximum of ceil(m/4). Every prime's maximum is fixed at a residue modulo p², so CRT gives simultaneous attainment at arbitrarily large positive starts.

## The improved critical-width constant

The [guaranteed-square correction](https://github.com/eliottcassidy2000/math/blob/961bd03c9541878d72d84d5d2eed69ad36851327/research/erdos935-growing-width-singleton-correction.md) has log E_k=k log k−(C+C₂)k+o(k), with C=Σ_p log(p)/(p(p−1)) and C₂=Σ_p log(p)/p². The new correction has the same odd-prime asymptotic: replacing k by L changes counts for p≥3 only at primes dividing k or k−1 (or the at most two endpoint primes), for total O(log k), and rounding floor(ceil(L/p)/p) instead of floor(L/p²) changes by at most one at p≤√(L+1), for total o(k). The p=2 exponent, however, falls from k/4+O(1) to k/12+O(1). Thus the exact correction has log
```
k log k − [C+C₂+(log 2)/6] k + o(k).
```
Taking the announced [triple height estimate as a premise](https://mathcommunity.github.io/oai-math-revised/papers/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/), the critical growing-width constant from this transfer improves by a factor 2^(1/6). The exponent of the width does not change. This refinement uses the named middle site, rather than trying to fit all of the even hits into separate triples.
