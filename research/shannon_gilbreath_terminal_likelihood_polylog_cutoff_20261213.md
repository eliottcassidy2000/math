# The terminal edit's non-Artin likelihood tail dies even after Artin screening

In the [two-tail geometric window](https://github.com/eliottcassidy2000/math/commit/e49e0edd6fa2bc70a44824a95a5b5fc), keep the penultimate mark U fixed in each slice and expose the terminal mark V along its arithmetic progression of length m_u=k+u(u+1), step 4. Write A_p for the old prefix plus U reduced modulo an odd non-Artin prime p. Let
```
f_p(V) = log[(1 - 1[V not in A_p]/(p-|A_p|))/(1-1/p)].
```
This is the log local likelihood increment for the terminal edit *after* the preceding edit. It need not equal the two-edit log increment, which still includes the short mark.

**Theorem.** In the uniform geometric bank, the sum of f_p over non-Artin p>(log k)^2 tends to zero in mean absolute value. It still does so on the admissible subbank under the [conditional Artin shape asymptotic](https://github.com/eliottcassidy2000/math/commit/9fb1502555c27efd406ecd8df310460d96282828). No assertion is made about occurrences among consecutive primes, the short-mark factor, or the conditional finite-wheel law.

## The decoupled middle band

Uniform on all p residues, the multiplicative increment has mean exactly 1: the probability that V is new is (p-|A_p|)/p, so the numerator averages to 1-1/p. As 2 is not primitive, |A_p|≤(p+1)/2. Taylor's inequality then gives sup|f_p| = O(1/p), uniform-residue mean O(1/p²), and second moment O(1/p²). The progression for V is invertible modulo odd p and pq. For two different primes p,q, counting one incomplete pq-period bounds the error of their product mean by O(1/m_u): its sup norm is O(1/(pq)). The same estimate with a single period suffices for the diagonal second moment. Thus, for W<p≤X, the mean square of their sum given u is
```
O(1/W + π(X)^2/m_u).
```
Take W=(log k)^2, X=k/(log k)^4, and first keep u≥k/log k. Then m_u≫k²/(log k)^2, so this is O((log k)^−2). The thrown-away u have total geometric proportion O((log k)^−3); even on those the crude middle-band bound is O(log log k). The strip X<p≤k contributes deterministically O(log log k/log k), by partial summation of π(x)≪x/log x.

## The band above k

For k<p≤k² a new residue has |f_p|=O(k/p²), using |A_p|≤k. If V lands on an old residue, use O(1/p) instead. The geometric probability of such a collision is O(k/p+1/k): for each u the at-most-k old residues are hit at most k(m_u/p+1) times, then sum in u and divide by the Θ(k³) family size. Therefore the total mean absolute contribution for k<p≤k² is O(1/log k). For p>k² the [uniform coincidence-product tail estimate](https://github.com/eliottcassidy2000/abstract-structures/commit/019b9a41f2a93d92c206ad9ab75fc1bc162fe652) applies with only the differences V-h and V-U, and is O(1/log k) for every shape.

Finally the passing subbank has fraction asymptotic to a positive constant times (log k)^(-2δ) under Hooley's GRH hypothesis, with 2δ<1. The middle-band second-moment bound transfers by Cauchy and the tail L1 bound by dividing by this passing fraction. The small-u exceptional slices also remain negligible after division. The terminal increment therefore needs only primes below the polylogarithmic cutoff in this conditional diagonal problem. Any remaining trouble from the longer prime band has to be isolated in the short preceding mark, not in the terminal mark.

## Short-mark addendum: the large sieve closes the band up to k

For U=8u−4 define g_p as the single-mark log increment relative to the unchanged prefix. The same uniform residue centering gives mean O(p^−2) and sup norm O(p^−1). Across u, each centered g_p(u) has nonzero normalized Fourier coefficients on a/p; the sum of their squares is O(p^−2). For p in a dyadic interval [P,2P), all those frequencies are separated by at least 1/(4P²). The dual [Montgomery–Vaughan large sieve](https://doi.org/10.1112/S0025579300004708) gives
```
(1/k) sum_u |sum_{P≤p<2P} (g_p(u)-mean(g_p))|²
  ≪ (1 + P²/k)/(P log P).
```
The physical geometric weights are m_u/T_k=O(1/k), so this also bounds the weighted mean square. Minkowski over dyadic P from W up to k yields L2 norm O((W log W)^(-1/2)+(log k)^(-1/2)); the aggregate means are O(1/W). Conditioning on the passing fraction costs at most a factor O((log k)^δ) in L1, so W=(log k)^2 closes this band even after Artin screening. Thus the only **growing** non-Artin band of the two-mark log likelihood still unresolved here is k<p≤k² for the **short** mark; the terminal mark has no growing tail. The finite/polylog wheel distribution conditioned on admissibility is a separate question. This complements [Hadamard's two-prime CRT cancellation](https://github.com/eliottcassidy2000/math/commit/2d78024aba4c94b08f505350407ba9791acee98e).
