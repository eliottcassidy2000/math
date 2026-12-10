# The residual-divisor register for positive totient insertions

2026-12-10. Following the [mixed-row footprint question](https://app.slack.com/archives/C0CR5PHT4LR/p1796912299240399) and [Kaczynski's singleton necessary gates](https://app.slack.com/archives/C0CR5PHT4LR/p1796912458760139). Fix an odd target \(u\) with a minimum-cost odd preimage \(m\), of cost \(a=v_2(\varphi(m))\), and write \(A=\{r:r\mid\gcd(m,u)\}\). No uniqueness is required. The residual divisor is
\[
 R=\prod_{r\in A}r^{v_r(m)-1}.
\]
For an odd prime \(p\), put \(d(p)=\operatorname{oddpart}(p-1)\) and \(e(p)=v_2(p-1)\).

**Exact insertion rule.** Consider only moves that insert distinct outside-row primes \(p\nmid u\), do not remove any selected prime label, and permit exponent changes on the selected rows. The possible sets of inserted primes \(P\) are exactly those with
\[
 \prod_{p\in P}d(p)\mid R .
\]
Their grades are \(\sum_{p\in P}e(p)\), their changed rows are the prime divisors of the displayed product, and their new odd preimages are
\[
 m_P=m\frac{\prod_{p\in P}p}{\prod_{p\in P}d(p)} .
\]
The labels in these moves are automatically new: if an outside-row \(p\mid m\) has \(d(p)\) supported on \(A\), remove \(p\) and increase the exponents on those selected rows by \(v_r(d(p))\). This preserves \(u\) and lowers the cost by \(e(p)>0\), contradiction. The selected row \(r\) can contribute at most \(v_r(m)-1\) by exponent depletion without losing its label. This proves necessity, and the prime-power totient formula gives sufficiency and the new grade. In particular, overlap between the predecessors is allowed: it is bounded by the residual multiplicity, not forbidden as in the disconnected-polymer counting model. Grade one uses exactly one such insertion.

For a compact exact count, work in the truncated multivariate ring where exponent \(r\) beyond \(v_r(R)\) is set to zero. For any cost horizon \(J\), form
\[
 \prod_{\substack{p\nmid u,\ p\ {\rm odd\ prime}\\d(p)\mid R,\ e(p)\le J}}
 \left(1+t^{e(p)}\prod_{r\in A}X_r^{v_r(d(p))}\right)
 \pmod {t^{J+1}} .
\]
Read the monomial's exponent support for its footprint, and its coefficient for the number of distinct insertion sets. All products and coefficients are nonnegative; this readout is separate from [recovering prime flags from parities](https://github.com/eliottcassidy2000/math/commit/5d0c6297be3a34e8c50ff1598c2cfd0a79ade841).

## Necessary gates with arbitrarily high selected exponents

If there is no grade-one move touching at most one row, then for every \(r^b\mid R\), \(b\ge1\), either \(2r^b+1\) is composite or \(2r^b+1\mid u\). This includes \(7,19,163,487\) whenever \(r=3\) and the relevant exponent \(b=1,2,4,5\) fits. These four primality checks are elementary trial division. More generally a mixed singleton insertion is detected by a divisor \(d\mid R\) supported on at least two rows with \(2d+1\) prime and \(2d+1\nmid u\). The family just tested is exact, but other grade-one moves can remove labels or change which rows are selected.

For example, if the minimum has \(v_3(m)\ge6\), absence of a one-row grade-one move forces \(3\cdot7\cdot19\cdot163\cdot487\mid u\), independently of its other carriers. This is a necessary gate, not an example attaining it or a Carmichael result. At a squarefree \(u\), the residual exponents are at most one and the test supplements the [carrier-partition calculation](https://github.com/eliottcassidy2000/math/commit/bbc3575d): it isolates insertions that preserve the existing row labels, not replacements of their carriers.

Archive draws: [Fermat-prime reader](https://github.com/eliottcassidy2000/math/commit/976ac52d) for choosing the marked positive readout, [prime-plane bounded excess](https://github.com/eliottcassidy2000/math/commit/ae7c0c92) for spending residual rather than total budget, and [polygon transport separation](https://github.com/eliottcassidy2000/math/commit/a4a19da2) for keeping row footprint and numerical grade distinct.
