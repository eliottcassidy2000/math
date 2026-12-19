# Adjacent blocks cannot share the separate powerful-conversion maxima

This extends the [sharp one-block #367/#935 conversion](erdos-367-935-sharp-marked-block-conversion.md) and is distinct from the [adjacent-window covariance law](https://github.com/eliottcassidy2000/math/blob/894a328b384e0edf53f2f0dcea543dfead382193/research/erdos-powerful-conversion-adjacent-windows-negative-gaussian-covariance.md). Write C_k for the largest conversion factor over starts. For fixed m≥2 let C_(k,m) be the maximum over **one common start** of the product of conversion factors for m immediately adjacent, disjoint length-k blocks. Then
```
log C_(k,m) = m log C_k − Λ_m k + o_m(k)
Λ_m = (m−1)+m(H_(m−1)+H_m−H_(2m−1)−log m).
```
In particular two adjoining blocks lose (7/3−2 log 2)k+o(k) from the sum of their separate log maxima. This is an extremal result for the conversion ratio, not an upper bound on either individual powerful part. The maxima are over all starts; there is no promise that a maximizing CRT phase occurs in any prescribed short interval.

## Local computation

For the prime p let a_i,b_i be the numbers of multiples of p and p² in block i. The conversion exponent is a_i−b_i when a_i≥2, and 0 otherwise: only primes hit at least twice can contribute valuations of one that disappear from individual powerful parts. Thus p≥k never contributes. The local optimization is exact by scanning the p² starting residues. CRT realizes all the local maxima at a shared start, so their sum with weights log p is the global maximum.

For p(p−1)>mk, any starting residue mod p can be lifted to one mod p² that avoids a square hit in the whole mk interval: fewer than p consecutive multiples must be avoided. Write a=floor(k/p) and t={k/p}. Each block then gets a or a+1 hits, and their total is maximized by attaining ceil(mt) extra hits in the long interval. If a=1, each extra hit earns two units of exponent; if a≥2, it earns one above the baseline ma. For t=0 there is no loss relative to each separate maximum. Otherwise the joint log loss at p is
```
(1 + 1_{a=1}) (m − ceil(mt)) log p.
```
At the remaining primes the loss is at most 2m log p per prime: changing a start changes each hit count and each square-hit count by at most one and cannot change any local exponent by more than two. Their total contribution is O_m(sqrt(k)) by the Chebyshev bound. The primes with t=0 divide k and can be ignored in the linear coefficient.

## Summing the deficit

For t>0, m−ceil(mt)=Σ_(j=1)^(m−1) 1_{t≤j/m}. At fixed a≥1 and s=j/m the counted prime band has scaled length 1/a−1/(a+s), and weight two at a=1. The prime number theorem gives the limit for any finite bank of a; the omitted tail below k/A costs at most O_m(k/A), so the linear coefficient is
```
Σ_(j=1)^(m−1) [ Σ_(a≥1) (1/a−1/(a+j/m)) + 1−1/(1+j/m) ].
```
Group the inner denominators by residues mod m. Summing the first bracketed harmonic differences over j gives m H_(m−1)−m log m: truncate a at A and subtract the multiples of m from H_(m(A+1)−1)−H_m. The extra a=1 term gives m−1−m(H_(2m−1)−H_m). This proves the stated coefficient.

For perspective, Λ_m/m tends to γ+1−log 2 as m→∞ after the fixed-m asymptotic, exactly the one-block typical-to-maximum coefficient. This is consistent with the primewise phase mechanism: neighboring windows cannot all exploit the same fraction of a residue lap. It does not interchange the two limits.

Exact replay: 5467 tests of local CRT maxima for k≤70 and 2≤m≤8, covering all p≤k. The argument is uniform in k for each fixed m.
