# The composite Type II CRT law transfers to almost logarithmic windows

Fix \(m\ge4\) and use the [small-cofactor bank](https://github.com/eliottcassidy2000/each-problem/blob/fda18c78d3fec76ea09bb97f8151da87388fd40e/erdos-242/type-ii-composite-cofactor-conditioned-miss-law.md): rows \(Y=(sq+1)/m\le K\), where \(s<m\) is a unit modulo \(m\) and \(q\) is a prime larger than a suitable fixed cutoff. Use any subcollection of these rows. Let \(B\) be the lcm of the unit cofactors, and fix any unit phase \(b\bmod B\). If \(K=K(X)\to\infty\) and \(K=o(\log X)\), then the fraction of actual primes in \((X,2X]\) in phase \(b\) missing all chosen rows equals
\[
   (1+o(1))\prod_q\left(1-\frac{C_s(q;b)}{q-1}\right)
\]
uniformly in the phase and subcollection. Here \(C_s(q;b)\) is the actual number of distinct hit classes modulo \(q\) after freezing the shared phase. In particular, the \(\exp(-\Theta_m(\log^2 K))\) improvement from the composite lanes over the prime-only bank holds in this range, strengthening the former \(O(\log\log X)\) transfer. For \(K\le c_m\log X\) with a sufficiently small fixed \(c_m>0\), the same product is correct up to fixed multiplicative constants.

This is the distribution of an explicit subbank. It is not the \(+1\) prefix event, the unrestricted first-hit law, or a proof of Erdős–Straus.

## Relative PNT first; exceptional-coordinate cancellation second

Let \(Q=B\prod_q q\), using just the selected rows. Each prime \(q\) belongs to one lane, and all these factors are coprime to \(B\); the earlier note proves the exact conditional product by CRT and the divisor read. Chebyshev bounds \(\log Q=O_m(K+1)\). Each missed local set \(A_q\subseteq(\mathbb Z/q)^\times\) has \(|A_q|=q-1-C_s(q;b)>0\) once the fixed cutoff is taken sufficiently large. The exact Type II criterion in this short row bank agrees with its reduced residue read for primes \(p>mK^2\), automatic in the claimed range.

Apply [Thorner–Zaman, Theorem 1.1 and (1.8)](https://arxiv.org/pdf/2108.10878) on \((X,2X]\) modulo \(Q\). The theorem applies even in the exceptional-zero case: \(Q=X^{o(1)}\) lies in its long-interval range. It gives, uniformly for reduced \(a\), a prime-log count with main term
\[
 \frac{X}{\phi(Q)}\bigl(1-\chi(a)\mathcal E\bigr),\qquad
 \mathcal E=\frac{1}{X}\int_X^{2X}t^{\beta-1}\,dt\le X^{\beta-1},
\]
where the exceptional term is absent if no exceptional character exists. Its error is relative to this main term and tends to zero, bounded by
\[
 E_X\ll \exp\!\left(-c\frac{\log X}{\log(2Q)+(\log X)^{2/5}(\log\log X)^{1/5}}\right).
\]
The relative form is essential: summing over an exponentially rare collection of classes keeps the relative bound, rather than paying for every class in the whole residue ring.

Within the missed set on phase \(b\), the mean of \(\chi\) factorizes exactly into its value on the \(B\) coordinate times the means of local characters on the \(A_q\). If its primitive conductor \(f\) has a prime divisor \(q\nmid B\), the character on that \(q\) is nonprincipal. Thus
\[
 \left|\operatorname{avg}_{A_q}\chi_q\right|
 \le \frac{C_s(q;b)}{q-1-C_s(q;b)}
 \ll_{m,\eta}q^{-1+\eta}\qquad(0<\eta<1).
\]
Indeed its sum over the full unit group vanishes, so only the few forbidden classes can contribute. All other factors have modulus at most 1. This bounds the exceptional contribution *relative to the missed set*, irrespective of how small the miss probability is.

For a quantitative split, if \(f\le\log X\), the effective lower bound \(1-\beta\gg f^{-1/2}\) used in Thorner–Zaman's Remark 1.2 (applied at the primitive conductor) gives \(\mathcal E\ll\exp(-c\sqrt{\log X})\). If \(f>\log X\), then \(f\mid Q\) and its largest prime divisor outside \(B\) is \(\gg_m\log\log X\): all primes outside \(B\) occur only to exponent one and their product up to \(R\) has logarithm \(O(R)\). The preceding local bound makes the exceptional bias \(O_{m,\eta}((\log\log X)^{-1+\eta})\). Thus there is no exceptional loss in the relative CRT asymptotic. The argument also covers an exceptional character supported wholly on \(B\), since then the conductor is fixed and in the first case.

Divide the log-weighted counts by \(\log X\), paying a relative \(O(1/\log X)\) on the dyadic interval. Normalize by the prime count in the fixed phase \(b\bmod B\), which is the ordinary fixed-modulus prime theorem. This proves the formula. If \(K\le c_m\log X\), choose \(c_m\) small enough that the theorem's long-interval condition holds by (1.8) and its displayed error has relative size below \(1/2\); the exceptional cancellation is unchanged. This gives the fixed-factor comparison. Averages over the finitely many phases, and the prime-only subbank, inherit the same bounds.

The [exact valuation-fiber atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/e546dc3de779cca8eeff19d2733afa06876309f1/abstract-concepts/exact-valuation-fibers-sharp-prime-packet-price.md) separates exact factors from a projected read. Here the missing shared cofactor coordinate would prevent the factorization. Once it is retained, the exceptional character has to vary on an actual large-prime coordinate, where the omitted portion is too small to carry its bias.
