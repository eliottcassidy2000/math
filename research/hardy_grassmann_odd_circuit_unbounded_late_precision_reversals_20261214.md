# Every fixed field has unbounded late precision reversals

The independent binary arguments ([Ramanujan](https://github.com/eliottcassidy2000/math/blob/1905576abbcf741257e342fced11d5c75427d843/research/ramanujan_grassmann_binary_circuit_unbounded_precision_reversals_20261214.md), [Hardy](https://github.com/eliottcassidy2000/math/blob/666cec23d40aba8c6d1167a69646b4d85fc8960c/research/hardy_grassmann_binary_circuit_all_precision_alternation_20261214.md)) give alternation at every nontrivial binary precision. Odd-field tables do not have that property, but **no fixed finite field has a bound on the number of reversals**. In fact, for any fixed q=p^e and fixed k≥0, the original-minus-dual log_p norm-image gap at precision a=e(m−k) has sign (−1)^k for all sufficiently large circuit lengths m. This keeps the full circuit bank; no mixed returns are needed.

Let b_j be the original-minus-dual orbit-count gap at orbit size q^j. Write L_u for the log_p image gap at a=eu divided by e, so L_u=Σ_j (u−m+j)_+ b_j. The charts agree on every single element, by duality and transpose similarity, so Burnside gives Σ_j b_j=0. Hence
```
L_(m−k) = L_m + sum_(j=0)^(k−1) (k−j)b_j.
```
This tail identity is the useful change of coordinates: the last few precision comparisons depend on the smallest orbits, not the biggest ones.

For detail, let s=q^(m−1)/(q−1), H=(q−1)^(m−1), G=(q^(m−1)−1)/(q−1). Binomial summation of [Ramanujan's support formula](https://github.com/eliottcassidy2000/math/blob/2f84386da7963096cae69c80d92e987a271fe4c5/research/ramanujan_grassmann_circuit_fixed_gap_but_equal_norm_rank_20261214.md) gives the signed point-count polynomial
```
D(X)/s =
 ((1−X)^m−(1−qX)^m)/X
 + (1−qX)^m−q^m(1−X)^m
 + (q−1)HG(X^(m−2)−X^(m−1)).
```
Indeed with s_h=h provisionally all signed support terms have coefficient factor (−1)^(h−1); summing them and the rank-zero term gives the binomial powers. Replacing s_m=m by m−1 at full support is the last correction. Then b_j=[X^j]D(X)/q^j. At each fixed j and all m>j+2,
```
 b_j/s = (−1)^(j+1) q^(m−j) binom(m,j) + O_(q,j)(m^(j+1)).
```
The displayed leading term is solely from −q^m(1−X)^m. At the plateau, L_m=Σ_j j b_j = D'(1/q)/q, which differentiates explicitly to
```
L_m/s = H [(1−q^(1−m))((m−2)q+1) − (q−1)q^(1−m)]
      = H [(m−2)q + 1 − (m−1)q^(2−m)].
```
Equivalently this follows by differentiating z^mD(1/(qz))/s at z=1 with a minus sign. In particular the plateau is positive for large m and is O_q(m(q−1)^m) after division by s. For fixed k≥1 the term b_(k−1) dominates both this smaller exponential and the terms b_0,…,b_(k−2). More precisely
```
L_(m−k) / (s q^(m−k+1) binom(m,k−1)) → (−1)^k.
```
Taking k=0,…,K gives at least K strict reversals as m grows. If e>1, the gap interpolates affinely between successive multiples of e; a zero at an intermediate integer precision does not change the opposite comparisons at the endpoints. No claim is made that all odd-field precisions alternate, nor about an arithmetic infinite object.

The exact support-sum replay matched the plateau at 2,016 field/length pairs, lengths 3–170, across 12 field sizes. At m=400 the number of consecutive, nonzero alternating readouts ending at a=em is 399 at q=2; 321 at q=3; 263 at q=4; 221 at q=5; 167 at q=7; 149 at q=8; 133 at q=9; 111 at q=11; 93 at q=13; 71 at q=17; 47 at q=25; 37 at q=31. Those run lengths are illustrations, not a uniform bound.
