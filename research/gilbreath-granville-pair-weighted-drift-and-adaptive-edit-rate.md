# The odd-wheel pair weight removes two log-log powers from Granville normality

The [quantitative Granville estimate](https://github.com/eliottcassidy2000/math/blob/2c1007f22c097436fa5e89a91618cf1efd75ad64/research/gilbreath-granville-antidiagonal-normality-quantitative-rate.md) loses powers of log log n when summation by parts charges every position as if it were a sieve survivor. Keep the actual two-point eligibility in the summation. In the independently retained dyadic tail model of [Pérez Ibarra and Flores Rodríguez](https://arxiv.org/html/2612.17568v1), for every fixed b, almost surely at every sufficiently late endpoint of rank n and every prefix, the fixed b-word count error is
```
O_b(n (log log n)^(3/2) / sqrt(log n)).
```
With at most m adversarial raw gap-parity flips at the same endpoint, the *parity* word error is at most this plus
```
O_b(sqrt(n (log n + m log(en/m)))).
```
Use zero for m log(en/m) at m=0. This holds simultaneously for all m, including edits chosen after seeing the entire sample. The first bound without edits applies also to the actual integer word counts by the existing localization estimate. The edited bound does not.

## The marked pair in Abel summation

Use physical block k, odd-wheel density δ≈1/log k, q≈(log k)/k frozen at the current site, H=ceil(Ak log k) for large fixed A, and the notation of [the backwards proof](https://github.com/eliottcassidy2000/math/blob/f439533b43c32fca99d9baf30078bde896dc7d66/research/gilbreath-granville-antidiagonal-normality-and-sharp-ceiling.md). Let f indicate candidate half-positions, T_j be their unsigned count strictly backwards through distance j, and S_j be the alternating-signed count. Averages below are uniform on candidate endpoints a in one full period. The earlier wheel estimates give E(S_j²)≪j and E((T_j−δj)²)≪j. For every j≥1 exact CRT counting gives
```
P(f(a−j)=1 | f(a)=1)
 = ∏_(p|R,p∤j)(p−2)/(p−1)
 ≤ δ L(j),     L(j)=∏_(p|j,p odd)(1+1/(p−1)).
```
Indeed the two forbidden classes merge when p divides j. The mean of sqrt(L(j)) on any initial interval is O(1): bound by L(j), expand into squarefree odd divisors with coefficient ∏_(p|d) 1/(p−1), and use the convergent Euler product for the sum of these coefficients divided by d.

Abel summation of the frozen backward drift q ∑_(j≤H) (S_j−S_(j−1))(1−q)^T_(j−1) leaves a boundary term q S_H (1−q)^T_(H−1) and the terms
```
q² S_j f(a−j) (1−q)^T_(j−1),    1≤j<H.
```
(The factor f(a−j) is the actual jump of the unsigned survival count.) Let the good event for j≥2 be T_(j−1)≥δ(j−1)/2. On it the expected absolute summand is at most C q² exp(−c qδj) sqrt(j δ L(j)), by Cauchy–Schwarz with the marked pair probability. Summing, via dyadic lag bands and the bounded initial mean of sqrt(L), gives O(q² sqrt(δ) (qδ)^(-3/2))=O(sqrt(q)/δ). The single j=1 term is smaller. On the bad event, Chebyshev gives probability O(1/(δ²j)), so E(|S_j| on bad)≪1/δ by Cauchy–Schwarz. Their total is O(q² H/δ), which is O((log k)^4/k)=o((log k)^(3/2)/sqrt(k)). The boundary is at most O(q sqrt(H) exp(−c qδH)+q/δ). The omitted backward tail is O(1/(δ²H)+exp(−cqδH)); freezing and period edges retain their previous exponentially smaller bound. These estimates apply uniformly to q in the block range, even when the frozen q depends on a. Thus the candidate average absolute drift is O((log k)^(3/2)/sqrt(k)).

All subsequent steps of the quantitative argument apply unchanged: independence of the retained-site indicators concentrates their deterministic absolute drift weights, physical blocks sum geometrically, and the integer/parity localization error is smaller than the new rate. Conditioning is on retention of the physical endpoint, never on its rank. Only wheel pairs, not actual real prime pairs, occur in the CRT calculation. Direct integer enumeration checked the exact pair identity for lags up to 120 on wheels 3,15,105,1155,15015 (or through one period if shorter).

## Adaptive edits at the new rate

Use the [sparse-edit Walsh argument](gilbreath-granville-parity-normality-under-adaptive-sparse-edits.md) with M≈2^k/k available raw coordinates. For each deterministic mask of weight at most m the predictable bias is bounded by the same total absolute drift; changing the mask just supplies deterministic signs to martingale differences. There are at most exp(C m log(eM/m)) such masks, at most 2^(k+1) physical endpoints, and M+1 budgets. A sufficiently large constant in the maximal Azuma threshold sqrt(M (k + m log(eM/m))) pays all these unions with a summable remainder. On the almost sure eventual rank comparison n≈M this gives the displayed rate. In particular m=O(n (log log n)^2/log n) still fits the unedited error order. No independence is assumed between the eventual chosen edit and the sample.

### Growing and edited words together

The [last-letter recurrence](https://github.com/eliottcassidy2000/math/blob/57d7bb6404e7be73ec53349bcdab6cb95409bdd5/research/gilbreath-granville-growing-words-last-letter-recursion.md) makes both bounds uniform over words of length b≤C log n for fixed C, with constants depending only on C, not on b. Fix a deterministic edit mask; the edited first b−1 letters are measurable before the final sign arrives. The edited final sign is the old one times a deterministic sign, so the same absolute drift bound applies. Add all exp(O_C(k)) words to the union bound, already paid up to a constant by the k term. The discrepancies at the same number of complete start positions obey the factor-1/2 recurrence; consequently there is no multiplicative b loss. For the unedited integer word counts, multiplying the nonbinary-strip cardinality by b is still negligible.

In particular, put L=log₂ log n. With m=O(n (log log n)^2/log n), the full-antidiagonal frequencies, even after arbitrary edits, have relative error o(1) simultaneously for every word of length
```
b ≤ (1/2)L − (3/2)log₂ L − ω(n),
```
whenever ω(n)→∞. At that scale the expected frequency is larger than the error by a factor of order at least 2^ω(n). For a measurable consequence, such edits cannot remove any word in this range at any sufficiently late endpoint. This is robustness of a growing-window binary statistic; it is not robustness of the integer Gilbreath wall.

## Three older source moves

- [Stern–Brocot versus denominator truncations](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/04-computation/experiments/farey_mandelbrot_20261019/singular_series_farey.py): keep the gap’s prime factors while changing the summation order. Here their exact overlap enters the Abel difference, not merely the beginning and end of a wheel epoch.
- [Collatz swap-report conflict graph](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/05-knowledge/results/collatz_exact_tv_phase_compression_conflict_graph_20261210.md): a signed output can retain its full strength only when the underlying choices are counted before pooling. Here there is an entropy charge for allowing edits to be selected retrospectively, rather than a claim that their signs are predictable.
- [Mondrian finite entropy splitting](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/research/mondrian-finite-entropy-pythagoras.md): summation by parts there retains the actual paired contact weights. The analogous step here retains the sieve indicator in the difference of successive survival weights.

The actual-prime transfer still needs a signed cancellation estimate for the *previous actual prime gap*, conditioned through the suffix-dependent Pascal rule. Exact local wheel overlap is not that estimate.
