# The rescaled linked spectral margin diverges on primorial clocks

[Gauss's exact leading constants](https://github.com/eliottcassidy2000/math/blob/9487d09275a5e08c269325d003edc88030b5017a/research/gauss-riesel-two-linked-spectral-reads-stable-shear.md#exact-leading-constant-at-prime-order) compare prime clocks and odd clocks with a 5-rung. For general composite orders there need not be *any finite* asymptotic leading constant after multiplying by n^4. Let p(n) be the smallest prime not dividing n. For the marked linked read at (1,2), the minimum sup separation Δ_n from any linked pair of an inequivalent unit shear satisfies, for an absolute c>0 and all sufficiently large n,
```
 n^4 Δ_n ≥ c min(p(n)^3,n).
```
In particular n^4 Δ_n diverges along primorial orders (and along any sequence of orders eventually divisible by every fixed prime). The same proof works for even or odd n; on odd n this particular p(n) parameter is 2 and need not detect improvements from extra odd factors.

### Per-shear quadratic lower bound

Use Gauss's notation c_a=cos(2πa/n), where the true positive principal shear index satisfies 2≤q≤n/2. The true pair of cosine coordinates is (c_1,c_q); let the competitor's be (c_r,c_s). Let ε be the sup error in the two linked adjacency eigenvalues. Their sums differ by at most ε/2 and Gauss's polynomial evaluation gives
```
 |(c_1−c_r)(c_1−c_s)| ≤ (13/8) ε.
```
The gap D=c_1−c_q is ≳q²/n², by the sine product. If ε≥D/2 the desired quadratic bound is immediate. Otherwise at least one factor in the product has magnitude at least D/4 by the sum estimate. If neither factor vanishes, the other has magnitude at least 8/n² by the elementary cosine spacing, giving ε≳q²/n^4. If a factor vanishes, the other cosine must differ from c_q for an inequivalent competitor, and the sum estimate gives ε≳n^−2≥q²/n^4. Here if the unordered pair were identical, one exponent of the competitor would be ±1, forcing a unit frequency and equivalence, including the case of repeated competitor entries.

### One additional power below a small square-root cutoff

For q≤γ√n with a fixed sufficiently small absolute γ, suppose ε<q³/n^4 (otherwise there is nothing to show). Since the sum of the nonnegative cosine deficits 1−cos stays O(q²/n²), its two terms do separately, and the principal indices r,s are O(q). Taylor expansion of the first read now gives
```
 |1+q²−r²−s²| ≪ n² ε + q⁴/n² < 1
```
by taking γ small. Therefore the square sums tie exactly. If a competitor index were zero then both would be zero, which is incompatible with the tie. If one were one, the tie would make the pairs identical. Thus reorder so 2≤r≤s<q, allowing r=s. Now
```
 r²−1 = (q−s)(q+s) ≥ q,
 s² ≥ (q²+1)/2,
 1+q⁴−r⁴−s⁴ = 2(r²−1)(s²−1) ≳ q³.
```
At the doubled frequency this fourth-order term has size ≳q³/n^4; the Taylor remainder is O(q⁶/n⁶), negligible relative to q³/n^4 for q≤γ√n as n grows. This proves ε≳q³/n^4 uniformly in that range. At q>γ√n the quadratic bound gives n^4 ε≳n. Finally every admissible q has a prime divisor not dividing n, hence q≥p(n), and minimizing over competitors gives the stated result.

This isolates the arithmetic obstruction: a fixed small square-sum witness cannot survive when the clock modulus forbids every small unit lane. It is a marked numerical recovery bound, not a statement about unlinked entries or a Riesel covering.
