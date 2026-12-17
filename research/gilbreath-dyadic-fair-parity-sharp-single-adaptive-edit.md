# One adversarial edit of fair Pascal parity is sharp at two binary digits

The [Granville adaptive-edit estimate](https://github.com/eliottcassidy2000/math/blob/89238e7b047e4b920349ef181dc09ef633bf105f/research/gilbreath-granville-pair-weighted-drift-and-adaptive-edit-rate.md) counts masks to obtain a robust error bound. In the **independent fair raw-parity benchmark**, the effect of *one* adaptive edit has a different and exact scale. The reason is that two raw positions with the same edit budget need not have the same physical Lucas support. Compare the atlas distinction between the [adjacent address and the actual emitted read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/adjacent-address-walk-and-reflection-steering.md) and the [million-append shared raw fault](https://github.com/eliottcassidy2000/math/blob/494e4a7fcb7960f44d441b9934ac5e9381ea1387/research/gilbreath-million-append-one-raw-parity-fault-sharp-bank.md).

**Theorem.** Take N=2^d independent fair raw bits on the d-cube, and the subset Pascal transform. Let M_N be the largest absolute change in the number of transformed ones achievable by changing a single raw bit, chosen after seeing the whole sample. Then, in probability,
```
M_N / sqrt(N log d)  →  sqrt(3)/2 .
```
Here log is natural. With probability tending to one, a maximizing raw address has **exactly two set bits**. In particular the scale is sqrt(N log log N), not the sqrt(N log N) scale one gets by counting all raw positions as equally influential. This is a fair model at one dyadic endpoint and for the whole one-letter count. It is not a bound on actual primes, edited integer folds, arbitrary prefix maxima, or the Granville model's additional drift.

## Upper bound and the winning layer

The Pascal transform is invertible over F₂, so its output signs ε_x are again independent Rademachers. Flipping raw address S flips output signs at all x containing S. Its absolute count change is |Σ_(x ⊇ S) ε_x|. If k=|S|, set p_k=2^(−k), W=Σε_x and subtract the common term p_k W. The centered variable is
```
V_S = Σ_x (1[x ⊇ S] − p_k) ε_x ,
Var(V_S) = N v_k,  v_k = p_k(1−p_k).
```
The common term is O_P(sqrt(N)), uniformly over S. The elementary Rademacher mgf gives a two-sided tail 2 exp(−t²/(2Nv_k)). On layer k there are at most d^k addresses. The quantity 2k v_k is maximized uniquely at k=2, with value 3/4. For k=1 it is 1/2, for k=3 it is 21/32, and it decreases for k≥3. Therefore every threshold (1+ε)(sqrt(3)/2)sqrt(N log d) beats the union bound on all layers (a geometric series in d), and the best other layer has constant strictly smaller than sqrt(3)/2. Layer zero is only W.

## Lower bound using intersecting pairs of digits

On layer two, write Z_S=V_S/sqrt(3N/16). For two distinct digit pairs S,T the covariance of Z_S,Z_T is 0 if disjoint and 1/3 if they share one digit. For each marginal or joint upper tail, group the cube by its bits in S∪T. There are at most 16 independent groups, each a sum of at least N/16 signs with fixed coefficients. Replace the groups one at a time by equal-variance Gaussians. Conditional on the other groups, the event in the current coordinate is an interval (possibly empty or unbounded), so the univariate [Berry–Esseen bound](https://doi.org/10.1090/S0002-9947-1941-0003498-3) changes its probability by O(N^(−1/2)), uniformly in the threshold. For disjoint digit pairs the Gaussian joint probability is therefore exactly the square of the marginal, up to O(N^(−1/2)).

Take t=2(1−ε)sqrt(log d) and count pairs with Z_S>t. Writing a=(1−ε)^2, the mean is of order d^(2−2a)/sqrt(log d) and diverges. For intersecting pairs the Gaussian joint tail is at most exp(−t²/(1+1/3))=d^(−3a), using the tail of the sum of the two normals. There are O(d³) such pairs, so their contribution divided by the square of the mean is O(log d · d^(a−1)), which vanishes. The accumulated O(N^(−1/2)) error for even O(d^4) replacement comparisons also vanishes after normalization. The second moment thus gives an exceedance with probability tending to one. Undoing the normalization, and adding back the common term, proves the lower bound. The separation from all other layers proves the location claim.

The sharp loss in a pooled count comes from a balance between how many addresses compete and how much of the transformed tape each address can alter. A bit at the empty address flips everything but its *net* count change is only the ordinary global fluctuation.
