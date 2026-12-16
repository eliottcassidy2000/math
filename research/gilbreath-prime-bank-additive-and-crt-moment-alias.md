# The same two prime banks can hide additive and CRT moments

The [growing-order prime bank construction](https://github.com/eliottcassidy2000/math/blob/b68171913374656452040f4bedbc0e9a7e2be882/research/gilbreath-clean-prime-banks-growing-moment-invisibility.md) can hide many more additive moments *at the same time* as its marked CRT moments. This uses its smooth-shift signature bound, not a prime-tuple conjecture.

**Theorem.** Fix a positive integer L. For large X there are two disjoint sets A and B of distinct primes in (X/2,X], each of the same size k ≫ X/log X, satisfying both
```
∏_(p∈A)(p−L−j) = ∏_(p∈B)(p−L−j)   (0≤j≤m),
Σ_(p∈A)p^h = Σ_(p∈B)p^h              (0≤h≤d),
```
where m=floor(c log X/log log X) and d=floor(δ sqrt(X)/log X), with small positive absolute constants c,δ and X sufficiently large for fixed L. More generally, for any partition of (X/2,X] into J≥1 specified sets, the power sums can be matched *within each set*, including h=0, whenever J(d+1)^2≤δ² X/log² X. The CRT products in the displayed result are global. Each bank is large globally; no lower bound on the size of its intersection with a prescribed set is asserted.

**Proof.** Use the linked growing-order proof up through the smoothness and signature estimate: N≫X/log X primes are retained, and their subset shifted-product signatures have logarithmic count at most N log(2)/4. Its constants provide an absolute lower bound N≥κX/log X, for fixed L and all sufficiently large X. Append the power sums, separately in each prescribed set. The h-th entry is an integer between 0 and N X^h inclusive. Thus the logarithmic number of added signatures is at most
```
J [(d+1) log(2N) + d(d+1) log(X)/2].
```
Choose δ sufficiently small in terms of κ; this is at most N log(2)/4. The `floor(N/2)` layer therefore has a common-signature fiber of size at least 2^(N/2)/(N+1). For large N this is larger than a Hamming ball of radius floor(N/10), since the binary entropy at 1/10 is less than 1/2. Choose two subsets in the fiber at distance greater than N/10 and cancel their common primes. All products are nonzero, so cancellation preserves each signature. Equal layer sizes give k>N/20. The stipulated product identities reconstruct the whole marked survivor law up to m sites by the original inclusion–exclusion argument on a clean board. This does not estimate the occurrence of actual endpoint primes.

**Polynomial dictionary.** Set P_A(t)=∏_(p∈A)(t−p), similarly for B. Newton's identities show that the first d leading coefficients after the monic term coincide, so deg(P_A−P_B)≤k−d−1. The CRT product identities say that this difference is divisible by ∏_(j=0)^m(t−L−j). Thus the two reads are contact at infinity and agreement at prescribed finite points of the *same* polynomial. In particular any nontrivial exact alias satisfies k≥m+d+2, without a smoothness hypothesis. In the partitioned version the degree statement also holds for the two products restricted to any individual part whose banks differ. The finite-point divisibility only holds globally.

The archive's [curried extension grammar](https://github.com/eliottcassidy2000/math/blob/9fef90553e5c648af46adb87480d226adc2f9b4b/01-canon/theorems/THM-5266-the-extension-grammar-curried-one-vertex-extension-count-is-a-quadratic-form-the-additive-sub-grammar-never-outputs-7-or-21-extension-graph-and-toothpick-tree-to-order-9-first-creators-are-85-percent-with-degree-blind-genealogy.md) keeps additive and multiplicative capabilities distinct. Here the two probes are explicitly different coefficients/evaluations, but they can fail simultaneously on literal prime inputs.
