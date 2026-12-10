# Pinned Pollock prime residues have an exact Gaussian transition

December 10, 2026. Closes the logarithmic gap in [Shannon's pinned repair threshold](shannon_pollock_pinned_prime_residue_threshold_20261210.md), using [Euler's weighted transport estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796939235188989) and a short-band prime-denominator sieve. It concerns the prime-residue law of the restricted pinned repairs, not five-tetrahedral coverage.

Let R=sqrt(W), ℓ=log log R, and take W=N^(2/3+o(1)). Define
```
t_N = [log(R³/N) − (3 log 3−2) ℓ] / [(log 3) sqrt(3ℓ)].
```
If t_N→t, finite or infinite, the total variation distance of the repair residue law to uniform converges, in probability over primes P∈[N,2N], to **1−Φ(t)**, with Φ the standard normal cdf. The result holds for representations and for distinct repairs by the cited collision bound. In particular the upper and lower logarithmic exponents both equal κ=2 log 3−4/3, and the transition requires a window of width sqrt(log log N) in the log of the cutoff. Exactly W=N^(2/3)(log N)^κ gives limiting distance 1/2. The witness below also gives the lower bound uniformly over prime centers before deduplication.

## Short-band prime-denominator sieve

For N≤M≤N^(3/2−η), where η>0 is fixed, arbitrary coefficients supported in an integer interval of length O(M) satisfy
```
sum_(N≤P≤2N, P prime) sum_(1≤h<P) |sum_m a_m exp(2πi hm/P)|²
 ≪_η (N² log log N / log N) sum_m |a_m|² .
```
Here and below log log may be replaced by 1+log log. To see it, bound the number of prime-denominator fractions in any circle interval of radius 1/M around α. Let δ=2N/M. If δ is bounded below, each prime has O(1+N/M) possibilities and the usual prime count suffices. Otherwise use Dirichlet approximation α=a/q+θ, (a,q)=1, q≤sqrt N, |θ|≪1/(q sqrt N). For a representative h modulo P, closeness means |k−qθP|≤qδ where k=qh−aP. For q>1, k is prime to q (P>q); for q=1, k=0 is excluded because fractions with h=0 mod P were excluded. Congruence fixes P to one reduced class mod q for each k.

If qδ≤1/4, any hit forces q|θ|N≫1 since k≠0. There are O(Nq|θ|) possible k, and each restricts P to an interval of length O(δ/|θ|), which can be enlarged to that order even at endpoints. Its length divided by q is ≫δ sqrt N≫N^η. By [Montgomery–Vaughan interval Brun–Titchmarsh, Theorem 2](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED), the count is O(Nqδ/(φ(q) log N)). If qδ>1/4 instead partition the denominator range into blocks of length min(N,δ/|θ|), interpreting θ=0 as one block. Each such block allows O(qδ) integers k; the same sieve bound for each class, summing the block lengths with a padded final block, gives the same estimate. Thus the maximum interval occupancy is O_η(N² log log N/(M log N)), since q/φ(q)≪log log N. Color the frequencies into O(occupancy) families whose circle separation is at least 1/M (the conflict graph has this degree bound). Apply the classical additive large sieve to each family at length O(M), and sum. This is only a short-band improvement; it does not assert an extra log at frequency resolution N^−2.

Here M≍R³=N^(1+o(1)). Dividing the improved bound by the number of prime centers, and using character orthogonality and Cauchy–Schwarz as in Shannon's note, the mean squared total variation for a subpopulation of triple count ≍R³ is bounded by
```
≪ (N log log N) sum_m |a_m|² / R^6,
```
with no log N cost.

## The weighted energy and the real transition window

For completeness the weighted estimate used here is
```
sum_m |a_m|² 3^(−Ω(|m|)) ≪ R³(log R)^−2 (log log R)^O(1).
```
Euler's transport matrix injects pairs of factorizations into nonnegative valuations on 3×3 positive integer matrices; the weight factors over entries. The one-entry mean for 3^−Ω on [2^k,2^(k+1)) is O(2^k(1+k)^−2/3) by [Selberg–Delange](https://oksanasudoma.com/papers/omega-mod-m/) applied at z=1/3. Complete row and column log-margins to the common L≈log₂R; with deficit h, the completion and the weight distortion cost polynomial in 1+h, absorbed by 2^−h. For exact margins triangulate the Birkhoff polytope. In each integral-vertex simplex, ordered dyadic barycentric scales t_1≥...≥t_j keep t_1≍L; the rational affine coordinate lattice gives O(∏_(i≥2)(1+t_i)) points in the sector. If the first i permutation vertices occupy e cells in c connected components, affine independence gives i−1≤e−6+c, hence the exponent prefix is i−1−2e/3≤e/3−6+c≤−2 (the ceilings for e at c=1,2,3 are 9,5,3). Every occupied cell is bounded below by its first barycentric scale. Telescoping successive scale ratios gives O(L^−2) per dyadic sector, and there are polynomially many in log L. This supplies the estimate.

On the common parity ball with a fixed chamber, both Ω(|xyz|) and ω(|xyz|), centered by 3ℓ and divided by sqrt(3ℓ), converge to the standard normal law. For this application of [Erdős–Kac](https://combinatorica.hu/~p_erdos/1940-12.pdf), first approximate the rescaled chamber by finite unions of boxes with sides proportional to R. On each box and each of the parity patterns the three coordinates are independent. Erdős–Kac for a proportional interval follows by subtracting endpoint counts; restriction to evens follows by division by 2 and to odds by subtraction from the whole. Means log log(cR) differ by o(1) for fixed c>0. The repeated-prime contribution Ω−ω in one coordinate, and common factors of two coordinates, have bounded mean on the enclosing box by summing reciprocals of prime powers (or squared primes). Thus the distinction between Ω and ω vanishes on this scale. A vanishing-volume boundary approximation removes the box restriction.

Fix ε>0 and first take t finite. For the upper bound discard triples with Ω above 3ℓ+(t−ε)sqrt(3ℓ); their limiting mass is 1−Φ(t−ε). On the retained triples the weighted energy gives
```
mean squared TV ≪ exp(−(ε+o(1))(log 3)sqrt(3ℓ)) (1+ℓ)^O(1) = o(1).
```
Indeed removing the weight costs at most 3^(3ℓ+(t−ε)sqrt(3ℓ)), and N/R³ supplies the compensating exponent by the definition of t_N. The retained mass is asymptotically positive, so conditioning on it costs a fixed factor. For the lower bound, use triples with ω above 3ℓ+(t+ε)sqrt(3ℓ); their mass tends to 1−Φ(t+ε). The number of distinct integer products in this subset divided by N is o(1): use sum_(m≤CR³) 3^ω(m)≪R³(log R)^2 and the same exponent comparison in the opposite direction. Their projected residues occupy o(P) cells at every center. Let ε→0. When t is infinite, use any fixed threshold t_0 in the same appropriate one-sided estimate and let t_0 tend to that infinity. The O(R²) boundary changes and the mean deduplication error O(W² log N/N²) from the original pinned result are o(1) throughout this window.
