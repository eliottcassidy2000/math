# Actual primes: low mean heights are rare throughout growing shallow depth

Fix 0<θ<1 and put α=1−θ, L=log X, U=log L, k=floor(L^θ). Take the k consecutive primes starting at P∈[X,2X] and apply the adjacent absolute-difference operator D, without rescaling. **Except for O_θ(X exp(−k/4)) starting primes, every row D^r for 1≤r≤floor(αU/8) has mean height greater than L^(α/32).** More precisely, a fixed depth r in this range has at most O_θ(X exp(−α kU/(32r))) exceptional starts. No Cramér-scale bound, fixed gap cap, or hypothesis on prime sign independence is used.

This extends the [near-logarithmic Bonferroni sieve for exact cold comparisons](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md) in a different direction: the row height may vary and the row depth grows. It is a bound on rare interior starts, not on parity or odd-prime divisibility alone, and does not control the distinguished wall at 2.

## Price the inverse rows and isolate large gaps

Write H=L^(α/32) and G=exp(αkU/(16r)). Drop O(k) starts whose k-label window crosses 2X. Each gap >G lies in the prime interval [X,2X], so there are at most X/G such gaps by disjointness. One gap affects at most k starting windows, costing O(kX/G).

On the other windows every entry in every positive depth is ≤G, since |u−v|≤max(u,v) for u,v≥0. A low mean rth row has nonnegative integer entries of total ≤kH. If its length is m=k−r≥k/2, there are at most
```
binom(floor(kH)+m,m) ≤ [e(1+2H)]^k
```
possible rows, by stars and bars. To reconstruct each previous row up to the gap row, retain its leftmost seed in [0,G] and one comparison sign per entry in the known row: if D u=v, then u_(i+1)=u_i±v_i. This makes at most (G+1)^(r−1) 2^((r−1)k) choices. Some choices give negative entries, zero gaps, or duplicate descriptions; discard or overcount them. The gap row determines all offsets from P. This is the marked triangular inverse lattice: signs and seeds are both needed, while row parity alone loses the integer lift.

The total menu is at most exp(αkU/4) for large enough X, since the stars-and-bars term costs at most αkU/32+O(k), the seeds at most αkU/16+O(r), and the signs at most (log 2)αkU/8. There is no independence assumption behind this count.

## Uniform sieve for each offset tuple

Use primes z<p≤y with z=L³ and y=exp(L/(1000kU)). For each strictly increasing k-offset tuple h, let ν_p count its distinct residues and let Δ=∏_(i<j)(h_j−h_i). Since its span is ≤kG, log Δ=O(k³U). Each lost residue class can be charged to one pair congruence, so
```
Σ_(z<p≤y) (k−ν_p)/p ≤ log Δ/(z log z)=o(1).
```
[Mertens' reciprocal-prime estimate](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/) gives Σ 1/p = αU−2log U+O(1). Thus λ=Σ ν_p/p lies between 3αkU/4 and 2kU for large X. All labels exceed y.

Use even [Brun–Bonferroni truncation](https://ford126.web.illinois.edu/sieve2023.pdf) at T=2 ceil(10kU), as in the earlier cold sieve. For a squarefree product d of at most T sieve primes, the count in [X,2X] in the simultaneous forbidden classes is Xν_d/d+O(ν_d), with ν_d=∏_(p|d)ν_p by CRT. The summed remainder is at most O((T+1)(ky)^T)≤X^(1/10) for large X, since T log(ky)≤(0.021+o(1))L. In the independent density polynomial only (not in the primes), the truncation differs from the product by at most Σ_(t>T) λ^t/t!≤exp(−20kU), using λ≤2kU and T≥20kU. The product is ≤e^(−λ). Hence a tuple contributes at most X(e^(−3αkU/4)+e^(−20kU))+O(X^(1/10)) starts.

After paying for the menu this is O(X exp(−αkU/2)) plus X^(1/10+o(1)). The large-gap term is absorbed in O(X exp(−αkU/(32r))), since r≤αU/8 and so αkU/(16r)≥k/2. The discarded endpoint windows are negligible. Before summing over depths, the same inequalities give O(kXe^(−k/2)) for the gap term and much less for the sieve term. A union over O(U) possible depths therefore gives O_θ(Xe^(−k/4)) as claimed.

## What this can read in residue data

For any fixed modulus and any fixed set of allowed integer heights, a long row restricted to those actual heights (for example 0 or 3, rather than merely 0 modulo 3) is covered uniformly throughout these depths. This includes all-zero windows. A residue-zero run with many large multiples does not have low mean and is not covered. The next obstruction is to retain enough arithmetic data to count those large multiples nontrivially, without silently substituting independent fair bits for an absolute-difference tape.

## Two robustness variants with no bound on the exceptional heights

Uniformly over r,s up to floor(αU/8), the same proof gives O_θ(X exp(−k/8)) starts satisfying either of the following at row r:

* the row uses at most s distinct integer heights, entirely unspecified beforehand;
* after removing at most s arbitrary cells, its remaining sum is at most kH.

Use G=exp(αkU/(16(r+s))). For the first test pay (G+1)^s for the alphabet and s^k for its addresses. For the second pay at most (s+1)k^s(G+1)^s for the outlier positions and values, and retain the same stars-and-bars factor for all other cells. With the inverse-row seed costs included, the G factors total at most exp(αkU/16+O(r+s)); the additional address costs are exp(o(kU)). The menu stays below exp(αkU/4) for large X. Since r+s≤αU/4, the large-gap exponent is at least k/4; polynomial factors from windows and depths are absorbed by e^(k/8). The two-valued special case was independently treated in [Parmenides's inverse-row extension](https://github.com/eliottcassidy2000/math/blob/3ff349aac27af9a79e7c3214ae62c541b53ceeb5/research/gilbreath_near_logarithmic_prime_gap_variation_tail_20261214.md); here the alphabet and the number of uncontrolled outliers can both grow.
