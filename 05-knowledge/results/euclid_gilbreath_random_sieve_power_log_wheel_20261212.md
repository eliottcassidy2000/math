# A power-of-log growing sieve for random Gilbreath

Let beta_2=4.26645... be the dimension-two DHR sifting limit. Fix 0<alpha<2/beta_2 (approximately 0.4688). On normalized sites x with 2^j<=x<2^(j+1), set z_j=(log 2^j)^alpha and allow x when 2x+1 is coprime to the product W_j of odd primes below z_j. On allowed sites retain independently, with probability
\[
 q(x)=\min\{1/2,\;2/(V_j\log(2x+1))\},\qquad
 V_j=\prod_{3\le p<z_j}(1-1/p).
\]
Starting from a fixed retained site, the normalized gaps have an eventually binary left absolute-difference edge almost surely. The deeper wheel has size exp((1+o(1))(log x)^alpha), not merely a power of log x. The normalization compensates for candidate density: the expected count of retained normalized sites up to X is asymptotic to 2X/log X, by Mertens, periodic counting on each dyadic block (W_j=2^{o(j)}), and partial summation. Finite initial conventions do not affect the theorem.

## From two-class sieving to adjacent atoms

Choose fixed numbers beta_2<s and alpha s<u<2. For every interval of H>=z^s consecutive normalized indices, the dimension-two lower-bound sieve gives an adjacent eligible pair for the cutoff z, uniformly in the interval's starting point, for all large z. To see the inputs, sieve the values (2n+1)(2n+3) on H consecutive n. Every odd prime p excludes exactly two classes, admissible even at p=3, and the count for squarefree d supported on these primes is H·2^{omega(d)}/d+O(2^{omega(d)}). The standard dimension condition is Mertens with product density asymptotic to a positive constant times (log z)^(-2). Take level z^{s'} with beta_2<s'<s in the [DHR lower bound sieve, Chapter 9](https://www.cambridge.org/core/books/abs/higherdimensional-sieve-method/sieve-method-for-1/5A00D3EA4C00B3B10D3CB8521D68D10C); the lower sieve function is positive. Its remainder is O(z^{s'} polylog(z)), by summing divisor weights over squarefree d up to the level, and is o(H/log² z). See [Franze, Table 1](https://arxiv.org/pdf/1012.3809#page=2) for the dimension-two sifting limit. Shorten the interval by one site if needed so both indices of the adjacent pair lie within it.

Use this with a one-sided window of length ceil((log x)^u) in either direction from x. Even if a dyadic boundary is crossed, one may use the larger of the two cutoffs on the entire window; a pair surviving that stricter sieve is eligible for the varying cutoff. Thus an adjacent pair always lies in the window for large x.

In the normalized random process, expose the next retained site in either direction. After fixing the exposed history, each member of the eligible pair has landing mass at least its retention probability times the probability that all intervening eligible sites failed retention. Mertens gives q(x) of order log log x/log x. The cumulative hazard across the window is bounded above by O((log x)^{u-1} log log x)=o(log x). Both landing probabilities are therefore x^{-o(1)}, uniformly in x and the direction. Every two-separated set of positive gaps excludes at least one of these two atoms. For backward exploration, start at a fixed endpoint and condition only on retention of that endpoint.

## Closing the shadow count

Reuse the deterministic tower/shadow bounds in [Chase–Hunter–Tao, section 4](https://arxiv.org/html/2607.08712v1) in the form used by [Cauchy's growing-wheel argument](https://github.com/eliottcassidy2000/math/blob/5c7e8aad15c9b7604e1f8aa250410fb609b6a1dd/05-knowledge/results/cauchy_gilbreath_growing_wheel_sieved_random_model_20261212.md). Their quantitative inputs hold here: take X=N(log N)^4, D=K(log N)^4 for a large fixed K. A pair in every O(log² X) sites and q>=c/log X guarantee at least N retained sites by X and no empty interval of length D in that range, outside summable exceptional probabilities (Chernoff for the first assertion; rejection product and a union bound for the second). Constants can absorb the finite initial segment. Consequently the first N gaps are bounded by D.

A bad apex under that gap cap has one of exp(O(D log N)) towers, and each tower imposes two-separated conditions on at least half its gaps in one exposure direction. Fix a direction and, for the backward case, union over at most X possible retained endpoints. Ignore O(1) early coordinates at which the pair estimate was not asserted. On all remaining capped histories, the conditional probability of satisfying each constraint is at most 1−X^{-1/4} for large X, using the uniform x^{-o(1)} lower bound (any fixed positive exponent works). Restricting to the capped histories does not require conditioning on future gaps. Summing gives at most
\[
 X\exp(O(\log^5 N)-\Omega(N/X^{1/4})),
\]
which is summable. Borel–Cantelli yields the claimed eventual binary edge.

This extends the random deletion model, including its first-moment normalization, not Gilbreath for actual primes. Even though the eligible candidates now obey a much deeper sieve, fresh independent retention is still essential to the conditional exposure estimate. No claim is made at alpha=2/beta_2.
