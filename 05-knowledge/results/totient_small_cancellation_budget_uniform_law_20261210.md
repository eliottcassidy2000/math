# An exact small cancellation-budget law for actual totient fractions

2026-12-10. Extend [the Poisson witness clocks](totient_cancellation_palm_poisson_independent_height_20261210.md) and [Euler's fine-scale diagonal stability](https://app.slack.com/archives/C0CR5PHT4LR/p1796910164606739). This concerns the reduced denominator of φ(n)/n, which equals rad(n)/gcd(rad(n),φ(rad(n))); for nonsquarefree n the latter gcd need not equal gcd(n,φ(n)).

Let n be uniform up to X, let r=rad(n), and set G=gcd(r,φ(r)), Y=log log X, and A=Y/(log Y)^2. Uniformly for 1≤L≤A,
\[
 \Pr(G\le L)=(1+o(1))\frac{e^{-\gamma}}{\log Y}
                      \sum_{d\le L}\frac{\mu(d)^2}{\varphi(d)}.
\]
In particular for any fixed squarefree d, \(\Pr(G=d)\sim e^{-\gamma}/(\varphi(d)\log Y)\). If L→∞ in the stated range the sum is asymptotic to log L. The same results hold for independent Bernoulli(1/p) selection up to X. This refines the order bound by leaving the entire finite multiplicative budget visible.

## 1. Coupling while retaining the rare budget event

Use Z=X^(1/Y²) as a support cutoff. By the [Kubilius total variation bound](https://tenenb.perso.math.cnrs.fr/PPP/EK.pdf), the all-prime support up to Z agrees in total variation with the independent model to error o((log Y)^(-B)) for every fixed B. For every p≤A, conditional on p selected, the reciprocal mass of witness primes q≤Z with q≡1 mod p is bounded below by cY/(p−1), uniformly by Siegel–Walfisz and partial summation above exp(Y²); the omitted log–log length is O(log Y). Therefore the probability that any selected p≤A lacks a witness at cutoff Z is o(1/log Y): sum the per-prime upper bound p^(-1) exp(−c(log Y)^2). This error bound also holds for actual integers by total variation.

Above A, cancellation might depend on primes exceeding Z. No such uncontrolled cancellation occurs with probability 1−o(1/log Y). To see it, for A<p≤Y² the reciprocal mass in [Z,X] of q≡1 mod p is O(log Y/p) by Siegel–Walfisz, since the log–log length is 2 log Y. Sum 1/p times this bound, giving O(log Y/A)=o(1/log Y). For p>Y², even allowing all q≤X the corresponding reciprocal sum is O((Y+log p)/p): use the progression directly up to p² and Brun–Titchmarsh above p². Summing against 1/p is O(1/Y) by comparison to an integral over integers. These union bounds apply unchanged to actual n, because the probability that distinct p and q both divide n is at most 1/(pq), and to the Bernoulli model. Thus, outside an absolute o(1/log Y) event, we may use the truncated coupled model for G, declaring all selected primes ≤A to cancel.

## 2. The small sum with its exact coefficient

In the truncated Bernoulli model put S=∏_(p≤A, selected) p. Whether any prime p>A cancels depends only on the coordinates above A, since every witness q≡1 mod p has q>p. It is independent of S. The probability of any such cancellation is o(1): selection in (A,Y] costs at most O(log log Y/log Y) by Mertens (or the prime number theorem on that range), and possible pairs p>Y, q≡1 mod p have expected count O(1/log Y), by summing (Y+log p)/p² over primes using the prime number theorem. For L≤A any high cancellation forces G>L. Hence
\[
 \Pr(G\le L)=(1+o(1))\Pr(S\le L)+o(1/\log Y).
\]
Here the errors are uniform, and \(\Pr(S\le L)\) is at least \(\Pr(S=1)\asymp1/\log Y\). The exact Bernoulli weights give
\[
 \Pr(S\le L)=\prod_{p\le A}(1-1/p)
                        \sum_{d\le L}\frac{\mu(d)^2}{\varphi(d)}.
\]
The identical argument with S=d and fixed d proves the fixed-atom assertion. Mertens gives the coefficient. For completeness, the Dirichlet series of μ²/φ is ζ(s+1)H(s), with Euler factors of H equal to \((1+p^{-s}/(p-1))(1-p^{-1-s})\). The coefficient sequence of H is absolutely summable with a positive small power moment (any power <1/2 suffices), and H(0)=1. Convolving with 1/n and summing, the harmonic sum gives log L+O(1).

## 3. A sharper stability range without Hölder loss

In the scalar k-copy collision law of [Shannon](https://github.com/eliottcassidy2000/math/commit/a942a7e8d07491e7ad4467134c1ec479c1706985), the exact-radical leading constant remains valid up to \(h=L/X^2\) whenever \(L\ge1\) and
\[
                    L^{k-1}\log(2L)=o(\log Y).
\]
In particular one may take \(L=(\log Y/(\log\log Y)^{1+\epsilon})^{1/(k-1)}\), any fixed ε>0.

Every participant n in a nonexact collision is close to a distinct reduced fraction, so rational separation forces its reduced denominator at least X/L, its radical r≥X/L, and G(r)≤L. Write its radical multiplicity \(m_r=\#\{n\le X:\operatorname{rad}(n)=r\}\). Instead of applying Hölder to the eligible-integer count, expand the restricted moment \(\sum_r m_r^k\) into k-tuples \(n_i=r a_i\). For eligible r every a_i≤L. Put T=rad(∏_i a_i), so T|r, and r≤X/max_i a_i. Dropping squarefreeness for an upper bound, the possible r divisible by T are at most
\[
 O\!\left(\frac{X}{T\max_i a_i}\frac{\log(2L)}{\log Y}\right).
\]
Indeed, conditional on divisibility by T, r/T is uniform to \(\lfloor X/(T\max a_i)\rfloor\) and no prime in (L,A] divides T. Apply the same Kubilius comparison to r/T (this cutoff is \(X/(\log Y)^{O_k(1)}\)). Uniformly, any selected p in (L,A] then has a witness among the primes of r/T below Z except with probability o(1/log Y). A successful such witness precludes G(r)≤L, so the restricted count is bounded using the no-selection probability ∏_(L<p≤A)(1−1/p) ≪ log(2L)/log Y. These estimates only use support, so the temporary relaxation of squarefreeness is harmless.

Sum the bound over all a_i; the series \(\sum 1/(T\max a_i)\) converges as in Shannon's proof. This gives the restricted kth moment \(O(X\log(2L)/\log Y)\). Any h-cell of readings contains O(1+L) distinct ratios by rational spacing. Group adjacent cells to cover diameter-h clusters, use the power-mean bound with multiplicities, and retain only eligible participants. The total nonexact k-copy probability is \(O(X^{1-k} L^{k-1}\log(2L)/\log Y)\), which is lower order in the stated range. Nothing here excludes individual nonexact tuples or settles the local derivative problem.
