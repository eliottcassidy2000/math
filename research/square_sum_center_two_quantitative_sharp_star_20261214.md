# Quantitative approach to the sharp center-two star bound

The minimum height H(r) for an induced square-sum subdivided r-star centered at 2 satisfies
```
16r²/9 − O(r) ≤ H(r) ≤ 16r²/9 + O(r²/log log r).
```
The lower bound is the [exact port matching](https://github.com/eliottcassidy2000/math/blob/bf9ae324b839495ea8a81b4aef507226d13277d4/research/square_sum_center_two_odd_even_sum_2469_and_port_matching.md). For the upper bound use the same label and modular contact construction as the [sharp 16/9 proof](https://github.com/eliottcassidy2000/math/blob/ea90b44964f5357d20b2ae6ea984e641c7689211/research/square_sum_center_two_subdivided_star_sharp_16_over_9_erdos_20261214.md), but move the sieve cutoffs with the port height. The key change is to read single and pair tests by a dimension-at-most-two sieve, not by completing an entire CRT period.

## Growing physical window

For large M set z=L=floor(log log M), Q=exp(log M/(100 log log M)), Z=2LQ. Discard roots below M/L and work in each admissible class of t modulo W=16·product of odd primes up to z. As in the sharp proof, each such class determines a reduced class of gap primes q mod W with the required contact residues and no small prime obstruction. Let P_a be the gap primes q in [Q,2Q] in that class and n=|P_a|. Since W=(log M)^O(1) by Chebyshev's bound, it is bounded by a fixed power of log Q. The [Siegel–Walfisz estimate in Green, Proposition 4.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf) gives n asymptotic to Q/(φ(W) log Q), uniformly over these classes. In particular n≥Q^(1−o(1)). Ineffective constants in Siegel–Walfisz are not removed here.

For each q, write I_q(t)=1 if 2t+q avoids every prime in (z,Z], and 0 otherwise. The geometric label proof only needs one passing q. For any one or two named gaps, the corresponding product of I's restricts t to avoid at most two residues per prime in (z,Z]. The local densities ρ(ℓ)/ℓ, with 1≤ρ≤2, satisfy a dimension-two upper bound with absolute constants by the Mertens product and the bounded sum of inverse squares. In the t interval and fixed class mod W the exact remainder for squarefree d is O(ρ(d)), at most O(2^ω(d)). In this parameter range a direct truncation suffices. Take consecutive Bonferroni truncations at depth about T=20 log log M. The sum of local rejection probabilities is at most 3 log log M by Mertens. The difference between the two model truncations is at most (3e/20)^(T+O(1))=O((log M)^(−15)), by the factorial bound for elementary symmetric functions. This sandwiches each model truncation around the full product. Every d in the physical truncations is at most Z^(T+1)≤M^(1/4) eventually. Sum the counting errors using ρ(d)≤2^ω(d)≤τ(d) to get O(M^(1/4) log M). Consequently the physical proportion differs from its CRT product by O((log M)^(−15)+W M^(−3/4) log M), uniformly in the gap pair and pre-sieved class. The interval length is comparable to M.

## Moments survive the physical restriction

Write E=∏_{z<ℓ≤Z}(1−1/ℓ) for the CRT success density for one gap. It exceeds a constant times 1/log Z, and nE tends rapidly to infinity. The additive error in each single or joint test above is o(E²/z). Thus replacing the exact CRT first and second moments of X=Σ_q I_q(t) by the physical averages changes the first by o(nE/z) and the second by o(n²E²/z). For the latter assertion the average CRT joint probability is O(E²), by the following bound.

Take two distinct q,q' in P_a. Normalized by E², the CRT joint probability is bounded by Σ_{d|q−q', d squarefree and all prime factors >z} 1/φ(d). For 1<d≤√Q, count q' in the simultaneous reduced classes modulo W and d. The [Brun–Titchmarsh bound of Montgomery–Vaughan](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED), together with W=Q^o(1), bounds the number by O(n/φ(d)) uniformly. Average contribution is then O(Σ_{d>1} φ(d)^(−2)) with all prime factors >z, which is O(1/z). For larger d the contribution for any given pair is O(Q^(−1/4)) via elementary divisor and totient bounds. The diagonal contributes 1/(nE). Therefore the variance of the physical count, divided by its squared mean, is O(1/z). Chebyshev gives failure proportion O(1/z) in every admissible physical class, with constants independent of the class.

## Convert to integer label height

There are (3/4)M−O(M/log log M) admissible roots with assigned leaves, counting the discarded bottom M/L. Gap values are at most 2Q, so the leaves have height O(MQ+Q²)=o(M²) and the ports have height at most M²−2. Take M=4r/3+O(r/log log r), with the implied positive correction chosen large enough, then discard excess whole arms. This proves the claimed rate while keeping the graph induced. Neither the free choice of the center nor all-order square-sum Hamiltonicity is addressed.

**Finite alternative.** The [fixed menu at cutoff M/17 on math/main](https://github.com/eliottcassidy2000/math/blob/3c8273d8d962a48ed0448f7273088c88572b94c0/research/square_sum_subdivided_star_prime_only_seven_bands_4815_20261214.md) instead uses constant gaps at most 97, exact CRT counting and no prime-distribution input. It gives a weaker coefficient, but handles the opposite regime where the gaps must remain explicitly bounded.

## Keep the negative pair factors: a sharper rate

The stronger error in H(r) is
```
O(r² / ((log log r)² log log log r)).
```
Use the same physical sieve with z=floor(log log M) but take L=z³ instead of z. Neither the bound on the Bonferroni support nor its error estimates change, since log(2LQ)=(1+o(1))log Q. The improvement uses an exact cancellation in the gap-pair average.

At a prime ℓ in (z,Z], two gaps forbidding distinct classes have normalized joint factor
```
a_ℓ = ℓ(ℓ−2)/(ℓ−1)² .
```
If q≡q' mod ℓ the normalized factor instead is ℓ/(ℓ−1), so the exact pair factor over all primes equals A times the divisor sum Σ_{d|q−q'} b(d), with A=∏ a_ℓ, b(d)=∏_{ℓ|d}1/(ℓ−2) for squarefree d supported in (z,Z]. This is for distinct gaps; the diagonal is still handled separately. For d≤(log Q)^6 use Siegel–Walfisz on Wd: for each fixed q, the number of q' in the same class mod d, including q itself for an upper bound, is at most (1+O((log Q)^−3))n/φ(d), uniformly. Indeed Wd is at most a fixed power of log Q and q>d. For larger d up to √Q, Brun–Titchmarsh gives O(n/φ(d)). The sum of b(d)/φ(d) for d>(log Q)^6 is O((log Q)^−3) via b(d)/φ(d)≪d^(−3/2), which follows by multiplying the prime-power factors (each prime exponent of d is one). For d>√Q, the sum of b(d) over divisors of each fixed nonzero q−q' is O(Q^(−1/4)) via the ordinary divisor bound and b(d)≪_ε d^(−1+ε). These estimates are absolute and uniform.

Thus the normalized off-diagonal second moment is at most
```
A ∏_{z<ℓ≤Z} (1 + 1/((ℓ−2)(ℓ−1))) + O((log Q)^−3)
  = ∏_{z<ℓ≤Z} (1 + 1/(ℓ−1)³) + O((log Q)^−3).
```
The identity is multiplication at each prime. The earlier O(1/z) bound dropped all negative distinct-class factors; retaining them cancels the quadratic term. The prime-cube tail is O(1/(z² log z)) by the usual upper bound π(x)≪x/log x and dyadic summation. The diagonal 1/(nE) and the physical Bonferroni errors are smaller than this. Accordingly the physical failure proportion is O(1/(z² log z)), uniformly in the pre-sieved class. The missing bottom interval M/L=M/z³ costs less. Inverting the resulting arm count (3/4)M−O(M/(z² log z)) gives the sharper error displayed above, using the same center and the same sharp lower coefficient.
