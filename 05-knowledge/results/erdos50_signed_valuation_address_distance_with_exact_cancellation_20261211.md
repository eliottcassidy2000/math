# Erdős #50: measure address distance after every cancellation

Continue [Euler's unshared-prime separation](https://app.slack.com/archives/C0CR5PHT4LR/p1797028109401839). The weighted Hamming distance is an upper bound on the actual height available to separate two heads. There is a finer, exact read retaining all cancellations between different primes' shifted factors.

For a finite prime head \(A\) put
\[
 x_A=\log\prod_{p\in A}\frac p{p-1},\qquad
 V_q(A)=\mathbf 1_{q\in A}-\sum_{p\in A}v_q(p-1)
\]
at each prime \(q\). Then \(V_q(A)\) is the signed valuation of the rational address. For distinct heads \(A,B\), write \(\Delta V_q=V_q(A)-V_q(B)\) and \(x=x_A-x_B\). The exact height of their reduced quotient is
\[
 \log\max(\text{numerator},\text{denominator})
 =\frac12\left(\sum_q|\Delta V_q|\log q+|x|\right).
\]
Indeed summing the positive and negative valuation parts separately gives the two integer logarithms, and their difference is \(x\). Distinctness follows by the largest prime in the symmetric difference, whose valuation cannot be canceled by any smaller shifted factor.

Thus for two heads landing in one interval of length \(\ell\),
\[
 \sum_q|\Delta V_q|\log q \ \ge\ 2\log(1/\ell)-\ell .
\]
Use \(|\log(n/d)|\ge1/\max(n,d)\) for unequal positive integers. In fact **each** of the positive and negative weighted valuation parts is at least \(\log(1/\ell)-\ell\): both integers must be large when their logarithms are so close. A product box of valuation inventories with total weighted \(\ell^1\) diameter below \(2\log(1/\ell)-\ell\) therefore holds at most one such head.

The original Hamming bound follows by the triangle inequality,
\[
 \sum_q|\Delta V_q|\log q
 \ \le\ \sum_{p\in A\triangle B}(\log p+\log(p-1)).
\]
But the new read removes all common factors of the numerator and denominator, not just common marked \(p\)'s. For example comparing the disjoint singleton heads \(\{257\}\) and \(\{65537\}\) cancels \(2^8\) in \(257(65537-1)/(65537(257-1))\). None of that cancellation is visible to the shared-head Hamming test.

## Necessary multilevel diversity at a putative positive derivative

Use Euler's cutoff and conditioning on length \(O(h)\) windows, under which the greatest conditional head atom is \(o(1)\). Let \(A,B\) be independent conditioned heads. Define
\[
 \nu_{q,j}=\Pr(V_q(A)\ge j\mid\text{head lands in the window}),\qquad j\in\mathbb Z.
\]
For independent identically distributed integer random variables \(U,U'\),
\(\mathbb E|U-U'|=2\sum_j\Pr(U\ge j)(1-\Pr(U\ge j))\) by counting crossed levels. Applying the pointwise separation to distinct pairs gives the necessary condition
\[
 \sum_q\log q\sum_{j\in\mathbb Z}\nu_{q,j}(1-\nu_{q,j})
 \ \ge\ (1-o(1))\log(1/h).
\]
Thus size in a typical head, diversity in the original prime indicator vector, and diversity of the **signed and fully canceled** address are different constraints. For example, if the conditioned inventories at a bank of small prime valuations are nearly fixed, the remaining valuation primes must carry the missing separation budget, even when the original heads use different small marked primes. This is a necessary tangent condition, not an upper bound on the landing mass or a solution of Erdős #50.
