# Erdős #50: a nearly full Shannon-entropy surcharge with the same marginal law

Combine [Lagrange's equal-marginal min-entropy coupling](https://github.com/eliottcassidy2000/math/commit/46016d4d381c558cdf9815ebd92a27c2a23caa03) and [the exact signed valuation distance](https://github.com/eliottcassidy2000/math/commit/c65527aec369374ea86467f7889aea95349ea602). One can keep both marginal laws **and** gain almost the entire Shannon entropy, rather than only the logarithm of the reciprocal largest atom.

Let a conditional finite head law \(\pi\) lie in a log interval of length \(\ell\). Write \(L=\log(1/\ell)\), \(\eta=\max_A\pi(A)\le1/16\), and \(H=-\sum_A\pi(A)\log\pi(A)\). For any fixed valuation centers \(m_q\),
\[
 \sum_q\log q\,\mathbb E_\pi|V_q(A)-m_q|
 \ \ge\ L+(1-O(\eta))H-O(\log(2+H))-\ell/2 .
\]
The implied constants are absolute. In particular this applies to the median choice. This is a necessary diversity bound, not an exclusion of positive derivative.

## Decompose by atom size before doing the quantile shift

Put an atom of mass \(\pi_i\) in bin \(j=\lfloor\log_2(1/\pi_i)\rfloor\), and write \(m_j\) for bin mass. A good bin has greatest conditional atom at most one half; mark the others bad. Their total mass \(\beta\) is at most \(8\eta\), since each bad bin has mass at most \(2\cdot2^{-j}\), and every occupied bin has \(j\ge\lfloor\log_2(1/\eta)\rfloor\). Their entropy contribution is \(O(\eta(1+\log(1/\eta)))\) by the same geometric summation with the factor \(j+1\).

Inside any good bin, apply the equal-marginal cyclic shift by its largest conditional atom to the ordered log addresses. The paired atoms are distinct and have conditional mean gap at most \(2\ell\,2^{-j}/m_j\). Therefore their expected log reduced height is at least
\[
 L+j\log2+\log m_j-\log2
\]
by rational separation and Jensen. This is a charge based on the **scale of the individual atom**, not the largest atom anywhere in the full law.

One must still couple the bad-bin mass without using diagonal pairs. Keep the good-bin couplings with weights \(\gamma m_j\), where \(\gamma=(1-2\beta)/(1-\beta)\). Couple the entire bad law to the good law in independent product order with mass \(\beta\) in each direction, using the normalized conditional bad and good laws. Both marginals are exactly \(\pi\); all paired heads are distinct. All these cross pairs pay at least \(L\), so no window-scale term is lost. When \(\beta=0\) use just the good-bin couplings.

Let \(H_{\rm bin}=-\sum m_j\log m_j\). Summing the good-bin excess charges above \(L\) gives at least
\[
 \gamma\bigl[H-H_{\rm bin}-O(1)-O(\eta(1+\log(1/\eta)))\bigr],
\]
because \(j\log2\) approximates the atom's self-information within \(\log2\). The entropy of a nonnegative integer-valued variable of mean \(\mu\) is at most \(\log(1+\mu)+1\) (compare to the geometric law with that mean), and here \(\mu\le H/\log2\). Thus \(H_{\rm bin}=O(\log(2+H))\) and \(\gamma=1-O(\eta)\).

Finally the exact reduced-height identity for the chosen pair is one half its weighted valuation distance plus one half its log gap. The latter is at most \(\ell/2\), and the former is bounded above in expectation by the single-marginal centered spread by triangle inequality. This proves the result.

A global quantile shift need not see this entropy when atom sizes vary widely. Conversely a nearest-neighbor rule can see Shannon entropy but has the wrong second marginal. The size bins are what let one keep the original law at both ends while losing only the entropy of the bin index and the vanishing bad-bin fraction.
