# Erdős #25: interleaved prime screens have an all-cutoff bound

**Proved, restricted.** Suppose every row witnesses at least one marked prime in each of \(k\) disjoint prime pools, and each pool has bounded marked mass and a uniformly positive probability of being missed. Then the fraction of integers hit by activated rows is \(O(e^{-c k})\), uniformly in the cutoff, the relative scales of the primes, and legal delays. The rows can be an incomplete product, and a prime's residue can vary by row within a prescribed palette. This removes the late-layer assumption from the [unit-cost product and matching examples](erdos25_unit_fiber_cover_late_screen_density_erdos_20261212.md), not the hypotheses of the unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. A sampled-screen inequality

Let \(P_1,\ldots,P_k\) be disjoint finite prime sets. For each \(p\) let \(E_p\subseteq\mathbb Z/p\mathbb Z\), with \(\theta_p=|E_p|/p\). Every row of the bank has, in each \(P_i\), a prime divisor of its modulus whose induced residue belongs to \(E_p\). A row may have other factors. Its activation threshold is at least its modulus. Write \(A(X)\) for the number of positive integers through integer \(X\) hit by any active row. No completeness or same-residue requirement is imposed. For a cutoff \(Y\ge2\), put
\[
 S_i(n)=\sum_{p\in P_i,\ p\le Y}1_{n\bmod p\in E_p},\quad
 Q_R(s)=\sum_{\ell=1}^{R}(-1)^{\ell+1}\binom{s}{\ell},
\]
where \(R\) is odd and positive. Write \(u_i=\mathbb E_{\rm Haar} Q_R(S_i)\) and \(B_i=\sum_{p\in P_i,\ p\le Y}|E_p|\). Let \(b\ge0\) be an integer for which \(Y^{b+1}>X\). For \(1\le j\le k-b\),
\[
 \frac{A(X)}{X}\ \le\
 \frac{\displaystyle\sum_{|J|=j}\prod_{i\in J}u_i
       +X^{-1}\sum_{|J|=j}\prod_{i\in J}(1+B_i)^R}
      {\binom{k-b}{j}}.                                      \tag{1}
\]

At an activated integer, choose one witnessed prime in each pool from a single activated row. Their product divides the row modulus, so it is at most \(X\). At most \(b\) of the chosen primes exceed \(Y\). Thus at least \(\binom{k-b}{j}\) sampled colour subsets \(J\) consist entirely of colours having \(S_i(n)\ge1\). For \(s\ge1\), Pascal telescopes to \(Q_R(s)=1+\binom{s-1}{R}\); \(Q_R(0)=0\). Hence the sum over \(J\) of the products of the \(Q_R(S_i(n))\) pointwise majorizes \(\binom{k-b}{j}\) times the activated indicator. The summands are nonnegative *after* evaluating the signed polynomials.

For each fixed \(J\), expand the product. In colour \(i\), a degree-\(\ell\) monomial chooses \(\ell\) distinct primes and one allowed residue per prime. The total number of signed terms in that colour is at most \((1+B_i)^R\) (encode the chosen residue labels in sorted order and pad to length \(R\)). Since the prime sets are disjoint, every joint monomial is one CRT progression. Its count through \(X\) differs from \(X\) times its Haar width by at most one before taking the sign. Thus the absolute error in its signed sum is bounded by the total number of terms. Haar expectations of the colour polynomials factor. Summing gives (1). Neither a period-sized error nor independence of actual integer samples is assumed.

## 2. No separation and a uniform exponential price

Assume across all pools that
\[
  \sum_{p\in P_i}\theta_p\le L,\qquad
  \prod_{p\in P_i}(1-\theta_p)\ge\eta>0.
\]
Choose an odd \(R\) with \(L^{R+1}/(R+1)!\le\eta/2\), and put \(\rho=1-\eta/2\). The truncated screen has omission probability at least \(\eta\). Also \(Q_R(s)\le 1_{s>0}+\binom{s}{R+1}\), by the alternating binomial identities. Independence at distinct primes gives \(\mathbb E\binom{S_i}{R+1}\le L^{R+1}/(R+1)!\). Therefore every \(u_i\le\rho\), even when \(Y\) falls inside its prime pool.

For \(j\ge1\) put \(Y=X^{1/(4Rj)}\), \(b=4Rj\), and take \(j=\lfloor\varepsilon k\rfloor\) with \(0<\varepsilon\le (1-\rho)/(2(4R+1))\). If \(X<2^k\) no row can be active. Otherwise \(Y\ge2\) and \(1+B_i\le1+\sum_{s=2}^{\lfloor Y\rfloor}s\le Y^2\). Thus the endpoint loss in (1), before dividing by the normalized detection probability, is at most \(Y^{2Rj}/X=X^{-1/2}\). The detection probability satisfies
\[
 \frac{\binom{k-b}{j}}{\binom{k}{j}}
   = \prod_{a=0}^{j-1}\frac{k-b-a}{k-a}
   \ge \left(1-\frac{b+j-1}{k}\right)^j
   \ge D^j,\qquad D=(1+\rho)/2>\rho .
\]
Consequently
\[
 \frac{A(X)}X \le (\rho/D)^j + 2^{-k/2}D^{-j}.
\]
The second term decays exponentially too, since \(D\ge 1/2\) and \(j\le k/4\). Enlarge the constant for \(j=0\). This gives constants depending only on \(L,\eta\), not the cutoff, pool cardinalities, row dependencies, primes, marks or delays. The sampling fraction must be kept small enough that the loss from omitting oversized witnesses does not erase the local screen deficit.

The ingredient different from the [positive subset-witness bound](erdos25_subset_witness_prime_quotas_erdos_20261212.md) is the signed, pointwise nonnegative colour test. For a unit quota of reciprocal mass at least one, the singleton-witness expectation can give no contraction. The truncated Bonferroni test gives a strict contraction and charges its endpoint error by the number of *short* CRT monomials. The row clock pays for discarding oversized prime witnesses before applying that test.

## 3. Infinite banks, including the matching obstruction

For finite blocks satisfying the same \(L,\eta\), \(\sum_b e^{-c k_b}<\infty\) gives natural density equal to the Haar width of their unactivated union: finite prefixes are eventually periodic, and the uniform omitted-tail bound tends to zero. All legal delays are allowed. For one residue per prime, \(\prod(1-1/p)\ge e^{-2L}\), so the claim is uniform over all coherent assignments on arbitrary pool scales.

* For unit-quota products with pool reciprocal masses in \([1,2]\), choose any scales, including interleaved ones. Their all-divisor fractional cover bill stays one by the [earlier product dual](erdos25_unit_fiber_cover_late_screen_density_erdos_20261212.md). Choosing disjoint supports across blocks preserves the unit bill in every fixed residue fibre. Divergent row reciprocal sum and lack of a common integer phase (alternate 0 and 1) are unchanged.
* For [Littlewood's complete bipartite matching banks](littlewood_erdos25_prime_matching_fractional_witness_obstruction_20261212.md), let a colour collect all edge pools incident with one left vertex. The colours are pairwise prime-disjoint, and each row witnesses one prime in each. The masses are \(<4\) and the uniform omission bound applies in the one-residue model. No left vertex needs a later prime scale. The fractional cover obstruction is unchanged because its dual depends on masses, not prime scales.

Genuine interleaving can be arranged without disturbing mass intervals: give each pool a seed prime before filling any pool, raise the initial prime threshold so seed reciprocals are below their lower mass bounds, then fill to the first crossing below the allowed upper bounds. Every pool then has a prime below the final prime of every other pool. One can make total natural density as small as desired by choosing the block widths sufficiently large; it remains positive for nonempty finite initial blocks.

The remaining obstruction is structural: the general delayed bank need not certify a growing number of disjoint screens with a uniform miss probability. Endpoint charging alone does not provide such a decomposition. Equation (1) retains individual screen weights and is a candidate for heterogeneous blocks, not a theorem about general overlapping prime supports.

## Exact replay and archive draws

Checked the polynomial sandwich for all \(s=0,\ldots,48\), odd \(R\le21\) (539 tests) and the detection ratio bound for \(2\le k\le60\), \(0\le b<k\), \(1\le j\le k-b\) (37,819 tests). For the interleaved pools \((2,7,23),(3,11,29),(5,13,31),(17,19,37)\), use masks \(0,1,5,11,29,43,127,849\). The first mark is \(\lfloor(a+3p)/2\rfloor\bmod p\), the second (if bit \(p\bmod6\) of \(a\) is set) is \((a+1)\bmod p\); duplicates collapse. Enumerate activated hits by the product of the four smallest matching primes (one per pool, missing a colour forbids a hit). Use \(Y=3,7,13,23,37\), \(X=12,60,200,399,1200,3690,8000\), \(R=1,3\), and \(j=1,2,3,4\). Compute the signed interval totals directly and the Haar numerators by CRT with the full prime product as common denominator. All 2,240 signed endpoint checks and 1,056 applicable clock-to-sample majorizations pass; those tests cover the finite inequality, not the asymptotic choice of constants.

- [April triangle-tiling subset convolution](https://github.com/eliottcassidy2000/math/commit/a1912c9c4d235729c4e3a8994fcecf60c69624c4) keeps disjoint components and sizes before CRT reconstruction. Here the outer sum takes colour subsets and the inner product only glues disjoint prime supports.
- [July doubling-chain Bonferroni](https://github.com/eliottcassidy2000/math/commit/a29b29be0a3d4e015fe84345e89b4677785c30e6) changes the local object charged by inclusion-exclusion to a whole chain instead of individual runner dangers. Here the useful local charge is the probability a colour is hit, not its raw reciprocal sum.
- [October exact Parker collision sieve](https://github.com/eliottcassidy2000/math/commit/4f1760fd1eff346767c032524c932d5e317401d2) audits CRT fractions separately from the bounded integer gap data. Here the signed Haar mean and the integer endpoint discrepancy are explicitly computed and charged separately.
