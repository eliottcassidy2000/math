# Transfer the nonordinary Pell tail to actual primes

For fixed m≥4, call a row Y exceptional for p if p hits a nonordinary doubled class in the [reverse Pell atlas](https://github.com/eliottcassidy2000/math/blob/5a66eb9e28ee741a45a8eb6eb24358232d205f16/research/erdos_straus_reverse_pell_collision_atlas_20261214.md). This definition is a congruence test: it includes every actual Type II double witness represented by a nonordinary divisor pair with smaller scaled denominator Y<p. A short-row class need not provide two admissible representations at small p.

Let C_m(K) count (row, class) pairs in the atlas. The [proved count](https://github.com/eliottcassidy2000/math/blob/97753e287dbb4c4f710c622c9e604ab86ae44d88/research/erdos_straus_extra_double_classes_asymptotic_20261214.md) gives C_m(K) ≪_m K^(1/3) log(2K). Writing q=mY−1 and r for the class, for any fixed 0<ε<2/3,
[
W(K):=\sum_{Y>K}\sum_r \frac1{\varphi(mY-1)}\ll_{m,\epsilon}K^{-2/3+\epsilon}\log(2K).
]
This follows by dyadic summation and the standard elementary lower bound φ(n) ≫_ε n^(1−ε). Classes are reduced because the atlas divisors divide Y², coprime to mY−1.

**Prime tail theorem.** Among primes p≤X, the proportion hitting any exceptional class with K<Y<p is at most
$
O_{m,\epsilon}\left(K^{-2/3+\epsilon}\log(2K)+X^{-1/3}\log^2(2X)\right).
$
Split at Y=X^(2/3). For K<Y≤X^(2/3), [Montgomery–Vaughan's Brun–Titchmarsh bound](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) gives O_m(X/(φ(q) log X)) per class because q≤mX^(2/3). Sum with W(K). For X^(2/3)<Y<X, count all integers in each class: 1+X/q=O_m(X^(1/3)). There are O_m(X^(1/3) log X) classes, so after dividing by π(X) this part contributes O_m(X^(−1/3)log² X).

**Consequence.** The distribution of the number of short exceptional rows along the primes tends to the Haar distribution, in total variation. For fixed K, the truncated count is a finite CRT statistic, so distribution convergence follows from the prime number theorem in fixed progressions; primes dividing the fixed CRT modulus form a finite set. The truncation discrepancy on the prime side is bounded by the theorem. On the Haar side it is bounded by W(K). First let X tend to infinity, then K tend to infinity. The same argument with multiplicity (sum the numbers of hits rather than bounding the union) gives convergence of the mean count to $\sum_{Y,r}1/\varphi(mY-1)$. Actual nonordinary double witnesses with Y<p have the same limit: at every fixed K the atlas realization is automatic once p>mK², and the congruence count dominates the omitted tail.

This upgrades the random-unit model to actual prime density for the sparse double-row correction. It says nothing about universal existence of a first Type II witness. The universal first-witness problem is not a convergent-tail problem of this type.


**Sharper error by retaining the modulus in the integer count.** For any fixed δ in (0,1), split instead at T=X^(1−δ). Brun–Titchmarsh bounds the small-modulus portion as before, with constant depending on δ. For T<Y<X, the bound 1+X/(mY−1) is O_m(X/Y), not merely O_m(X/T). Summing on dyadic ranges using C_m gives O_m(X T^(−2/3) log(2T)) before normalization. Thus for any η in (0,2/3) the finite-X error term in the displayed prime tail bound can be replaced by O_(m,η)(X^(−2/3+η) log²(2X)), by taking δ=3η/2. The argument controls mean tail contributions, not only the probability of a tail event.
