# Prime target rows have a singular, atomless numerator-density law

For a prime target row \(\ell\), let \(\delta(\ell)\) be the fraction of numerators \(m\ge4\) for which the prescribed \(+1\) prefix can force first Type II row \(\ell\). The [exact product and extremes](https://github.com/eliottcassidy2000/math/blob/8579dbab7bf08f0686722360436d19ef6f59139a/research/erdos_straus_fixed_row_minimal_numerator_period_prime_density_extrema.md) give the values at individual \(\ell\). When \(\ell\) is drawn uniformly from the primes up to \(X\), the variable \(\delta(\ell)\log\ell\) converges in law to
\[
 Z=e^{-\gamma}\prod_p\bigl(1+p^{-1}+\dots+p^{-V_p}\bigr),
 \qquad
 \Pr(V_p\ge j)=\frac1{\phi(p^j)}\quad(j\ge1),
\]
with the \(V_p\) independent. Its support is the whole interval \([3e^{-\gamma}/2,\infty)\), but its law is **atomless and carried by a set of Hausdorff dimension zero**. All fixed positive moments converge. In particular its mean is
\[
 e^{-\gamma}\prod_p\left(1+\frac{p}{(p-1)(p^2-1)}\right).
\]
This is a distribution of densities over prime target rows; neither the averaging nor the conclusion is over the input primes at a fixed numerator.

## The Euler product and the moments

The previous product divides by the Mertens product over \(p<\ell\), leaving factors \((1-p^{-v_p(\ell+1)-1})/(1-1/p)\), except when the threshold at \(p\) is saturated. In that case use \(1/(1-1/p)\) instead. These changes matter only at \(p\mid\ell+1\); each changes its factor by \(O(1/\ell)\) since \(p^{\lfloor\log_p(\ell-1)\rfloor+1}>\ell-1\). All prime divisors of \(\ell+1\) are below \(\ell\) for \(\ell\ge5\). Mertens and the \(O(\log\ell)\) bound on the number of factors show that \(\delta(\ell)\log\ell=(e^{-\gamma}+o(1))\prod_p F_p(v_p(\ell+1))\), where \(F_p(j)=\sum_{i=0}^j p^{-i}\).

For finitely many coordinates, the fixed-progressions prime theorem and CRT give exactly the independent limiting valuations displayed above (finite tails follow from the same theorem at a fixed larger power). In the infinite model \(\sum_{p>2}\mathbb E\log F_p(V_p)\ll\sum_p p^{-2}<\infty\). The empirical tails satisfy the same vanishing \(L^1\) bound uniformly in the limit: for \(y<p\le\sqrt X\), [Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) bounds the empirical divisibility probability by \(O(1/(p-1))\); for \(p>\sqrt X\), any \(\ell+1\le X+1\) has at most two such factors. Truncate first, then let \(y\to\infty\).

For a fixed moment power \(r>0\), define multiplicative coefficients \(f_r(p^j)=F_p(j)^r-F_p(j-1)^r\) for \(j\ge1\), and \(f_r(1)=1\). They are nonnegative and \(f_r(p^j)\ll_r p^{-j}\). Expanding the \(r\)th power gives a divisor sum \(\sum_{d\mid\ell+1}f_r(d)\). For \(d\le\sqrt X\) the empirical divisibility probability is \(O(1/\phi(d))\) by Brun–Titchmarsh, and \(\sum_d f_r(d)/\phi(d)\) converges absolutely. For \(\sqrt X<d\le X+1\), use the trivial integer count to bound the empirical probability by \(O(\log X/d)\); since \(f_r(d)\le C_r^{\omega(d)}/d\), this entire tail is \(o(1)\). Termwise limits by the fixed-progressions prime theorem now give \(\mathbb E Z^r=e^{-r\gamma}\prod_p\mathbb E F_p(V_p)^r\). The bounded averages also absorb the preceding relative Mertens and saturation errors (first remove finitely many small \(\ell\)). For \(r=1\), summing \(p^{-j}/\phi(p^j)\) gives the stated factors.

## Full interval support, but no atoms

The 2-coordinate is at least \(F_2(1)=3/2\), and the others are at least 1. The positive terms \(\log(1+1/p)\) for odd primes tend to zero and have divergent sum. Their finite subset sums approximate any nonnegative real from below to any positive tolerance: start far enough out that no single summand exceeds that tolerance, then take terms until the target is reached or nearly reached. Set \(V_2=1\) and prescribe \(V_p=1\) on the selected subset and 0 on all other odd primes through a sufficiently large cut. This fixed finite assignment has positive probability; beyond the cut the expected logarithmic tail tends to zero. This proves that every neighborhood in the stated interval has positive mass.

Write \(V_p=B_p R_p\) at odd primes, where \(B_p\) is the Bernoulli event of valuation at least one and \(R_p\) is its independent positive conditional value. Realize \(B_p=J_p C_p\), with \(J_p\) of probability \(2/(p-1)\) and \(C_p\) an independent fair coin. Condition on \(J_p,R_p\) on the first finitely many odd primes and all other coordinates. Among the \(N\) slots with \(J_p=1\), a given logarithmic sum has an antichain of fair-coin patterns, because every weight is strictly positive. A uniform chain of subsets hits an antichain at most once, bounding its size by \(\binom N{\lfloor N/2\rfloor}\). Thus its mass is \(O((1+N)^{-1/2})\). The independent \(J_p\) have divergent frequency sum, so \(N\to\infty\) almost surely with the cut. Dominated convergence gives no atoms.

## Zero-dimensional concentration from long prime gaps

Work with logarithms. For a finite sample of the variables \(V_p\) through \(p\le x\), let its information be minus the logarithm of its probability. The expected information is the sum of their entropies. For \(j\ge1\), \(\Pr(V_p=j)=p^{-j}\); the zero outcome has probability \(1-1/(p-1)\). Thus each entropy is \(O((\log p)/p)\), including a bounded contribution at 2, and the sum is \(O(\log x)\) by Chebyshev and partial summation. There is an absolute \(C\) so the configurations of information at most \(C\log x\) carry at least half the probability. There are at most \(x^C\) such configurations.

Fix \(A>1\). The independent event \(V_p=0\) on \(x<p\le x^A\) has probability \(\prod_{x<p\le x^A}(1-1/(p-1))\to 1/A\) by Mertens. The expected logarithmic tail after \(x^A\) is \(O(x^{-A})\), so it is at most \(x^{-A/2}\) with probability \(1-o(1)\). The prefix, gap and tail use disjoint coordinates. For every large dyadic \(x\), therefore, a union of at most \(x^C\) intervals of length \(x^{-A/2}\), based on the typical prefixes and including the constant \(-\gamma\), contains a probability bounded below in terms of \(A\). The limsup of these unions has positive probability and Hausdorff dimension at most \(2C/A\), by summing the \(s\)th powers of the lengths over dyadic scales for \(s>2C/A\).

Saturate that limsup under translations by differences of any finitely many coordinate contributions. These generate a countable additive group, so saturation does not increase the dimension. The event of membership is unchanged by changing any finite list of \(V_p\)'s. By the independent tail zero-one law its probability, already positive, is one. Intersecting the full-measure sets for integer \(A\to\infty\) gives a set of dimension zero. Exponentiation preserves this dimension by restricting to bounded intervals. Thus the support is a half-line, but the law is singular continuous.

The [fixed-fiber ledger atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) keeps the shared prefix information as individual addressed prime coordinates. Here it gives both the local moment product and the contrast between full topological support and a zero-dimensional typical set. Neither the limiting law nor its sharp extremes settle Erdős–Straus.
