# The two-step TV crossover is at bias m^(-3/4)

This extends [Hardy's independent fair two-step result](https://github.com/eliottcassidy2000/math/blob/318e3f236efebf890c7e52bc78c24cbdbc322189/research/hardy-balanced-slab-matching-refresh-exact-tv.md), [our radial normal profile](https://github.com/eliottcassidy2000/math/blob/4a23d13c5230f1edf14e759618b93588ac913ea8/research/lagrange-balanced-matching-one-step-profile-two-step-tv.md), and [Euclid's biased Johnson eigenvalues](https://github.com/eliottcassidy2000/math/blob/ca0c66f66000e504c0ac8ed93b5594082ebb861c/research/euclid-biased-slab-matching-spectral-crossover.md).

Start from a fixed m-subset. At each refresh use a uniformly random cross-shore matching and retain each old endpoint independently with probability (1+q)/2. If m^(3/4) q → c, then for a standard normal G,

    m TV(two steps, uniform) → (1/2) E|sqrt(2)c² G + (G²−1)/4|.

After identifying opposite sets, the limit is instead phi(1)/2 for every such c, since the linear term disappears. This transient crossover at order m^(-3/4) differs from the leading singular-mode crossover at order m^(-1). No stochastic assumption about primes is used.

## The first two layers

Use Z=2|X∩Y|−m and v=m²/(2m−1). Under uniform Y, Z/sqrt(v)→G with bounded fourth moments by the hypergeometric signs calculation in the radial profile. The zonal functions normalized at X are H_1=Z/m and H_2=(Z²−v)/(m²−v). The multiplicities are d_1=2m−1 and d_2=m(2m−3). The eigenvalues are q and q²+(1−q²)/(2m). Thus multiplying the two-step density difference by m, the first layer converges in distribution to sqrt(2)c²G and the second to (G²−1)/4. Bounded fourth moments give uniform integrability of their absolute sum.

## Higher layers are negligible at this bias

Write a_k=(1/2) rising k divided by (m) falling k, equivalently the fair level-2k eigenvalue. For the even biased eigenvalue, reverse the summation index in Euclid's formula. The exact coefficient identity is

    binom(2k,2i) a_(k−i)/a_k = 4^i (k)_i (m−k+i)_i / (2i)!,

with falling factorials on the right. For the odd eigenvalue divide by q and use binom(2k+1,2i+1) instead, multiplying the displayed coefficient by (2k+1)/(2i+1). Since each factor in (m−k+i)_i is at most m and the powers of 1−q² are at most one, the resulting bounds are

    |lambda_(2k)| ≤ a_k exp(2|q|sqrt(km)),
    |lambda_(2k+1)| ≤ a_k (2k+1)|q| exp(2|q|sqrt(km)).

For L2 of the two-step remainder we sum d_j lambda_j^4. Hardy's elementary bound is binom(2m,2k) a_k^4 ≤ binom(m,k)^(-2); the odd binomial is at most 2m/(2k+1) times the even binomial. For k≤sqrt(m) the exponential factors are bounded. The even sum over k≥2 is O(m^(-4)): separate k=2, and bound all remaining terms by 1/binom(m,3)^2. The odd sum over k≥1 is bounded by a constant times

    m q^4 Σ_(k≥1 to sqrt(m)) (2k+1)^3 / binom(m,k)^2.

At k=1 this is O(m^(-4)). At k=2 separate the single term, and use (2k+1)^3=O(m^(3/2)) and 1/binom(m,3)^2 for the remaining up to sqrt(m) terms; they are smaller. For sqrt(m)≤k≤m/2, the bound 1/binom(m,ceil(sqrt(m)))² decays as exp(−Ω(sqrt(m) log m)), which dominates the exponential exp(O(m^(1/4))) and all polynomial factors in the odd estimate. Thus the remainder has L2 norm O(m^(-2)), and multiplying by m makes its L1 norm vanish.

Pass to the absolute-value expectation of the first two layers. On the opposition quotient the conditional averaging annihilates every odd layer and preserves every even one. In particular its limit evaluates to E|G²−1|/8=phi(1)/2. The full law's linear term survives with the same sign for positive and negative q because there are two refreshes.
