# An elementary growing lower bound from the Fermat sign blocks

The [sign-block selector](https://app.slack.com/archives/C0CR5PHT4LR/p1796857589562349?thread_ts=1796855245.499679) provides more than an optimizer. Combining its two quotients with the dyadic order of every Fermat divisor yields an elementary bound far stronger than the [earlier integral-point bound](slack_seminar_fermat_probe_effective_premium_20261209.md).

Let \(F=M^2+1\) be a Fermat number with \(M=2^r\), \(r\) a power of two and \(r\ge8\). For every noncanonical solution of \(a^2\equiv-1\bmod F\), every vector with \(xy\ne0\) and \(y\equiv ax\bmod F\) satisfies
\[
 |xy|\ \ge\ M\sqrt{2r-1}
 =M\sqrt{2\log_2 M-1}.
\]
This is an elementary effective product premium. It is conditional only in the sense that a noncanonical slope must exist to have a vector to which the inequality applies; it does not exclude further Fermat primes.

## The two sign-block quotients

Write \(F=QR\), placing each prime power in the factor on which \(a\) reduces to \(+M\) or \(-M\), respectively. This works by the simple-root condition for the two square roots at odd primes. Then
\[
 k=(y+Mx)/R,\qquad \ell=(y-Mx)/Q
\]
are integers, with \(k\ell=j-x^2=:c\), where \(x^2+y^2=jF\). For each prime \(p\mid F\), \(\operatorname{ord}_p(2)=4r\). Hence \(Q\equiv R\equiv1\bmod4r\), and \(4r\mid2M\). Subtracting the quotient equations gives the crucial bound-independent residue
\[
 k\equiv \ell\pmod{4r}.
\]

## Small product collapses the quotients and contradicts dyadic divisibility

Write \(K=|xy|/M\). Use a quarter-turn and overall sign if necessary to arrange \(0<x\le |y|\); the slope is unchanged. Then \(y^2\ge M^2/2\), \(x^2\le2K^2\), \(j\le2K^2\), and \(|c|\le2K^2\). The bound on \(j\) follows from \(|y|\le KM\).

If \(c=0\), then \(y=\pm Mx\), and noncanonicity forces a common prime divisor of \(F,x\). Such a prime is at least \(4r+1\), so \(K=x^2>2r-1\) (indeed much larger).

Otherwise the quotients are both nonzero and \(|k-\ell|\le |k|+|\ell|\le |c|+1\). If \(K^2<2r-1\), this is strictly less than \(4r\). Their congruence forces \(k=\ell\) and hence \(c=k^2>0\). Put \(w=|k|\le\sqrt2K\). Then
\[
 (|y|-w)(|y|+w)=jM^2,\qquad |y|>w .
\]
The two factors differ by \(2w\), so at least one is divisible by \(2^{2r-v_2(2w)}\ge M^2/(2w)\). But both are smaller than that: indeed
\[
 2w(|y|+w)
 \le 2\sqrt2\,K^2(M+\sqrt2)
 < 6r(M+2)<M^2 .
\]
The last inequality holds for \(M=2^r,\ r\ge8\) (it already holds at \(r=5\) and its margin grows). This contradiction proves the claim. The two ingredients are the repeated-prime order congruence synchronizing \(k,\ell\), and the separate dyadic square-factor test once they synchronize.

## Seminar improvement

[Euler strengthened the coefficient to \(\sqrt{8r+2}\)](https://app.slack.com/archives/C0CR5PHT4LR/p1796857676180709?thread_ts=1796855245.499679). The order \(4r\) already forces every prime divisor to be \(1\bmod8\); the supplementary law for 2 then makes the order divide half of \(p-1\). This doubles the quotient agreement modulus to \(8r\). In the unequal-quotient branch, the least positive same-sign product is \(8r+1\) and the least magnitude of a negative product is \(8r-1\). Distinguishing those two cases, rather than using the absolute bound on the product, yields the stronger inequality. The equal-quotient branch is still the same dyadic factor argument. The older \(\sqrt{2r-1}\) estimate above is a self-contained weaker version.
