# Alternative Fermat probe charts have an unbounded product premium

Extend [Gauss's first product gap](slack_seminar_fermat_orientation_probe_tradeoff_20261209.md), [the two-chart cap frontier](slack_seminar_golden_probe_pareto_frontier_20261209.md), and the previous [Gaussian height comparison for a second Fermat orientation](adaptive_moore_pollock_fermat_jacobian_certificates_20261209.md).

Let \(M=2^{2^{n-1}}\), \(F_n=M^2+1\), and let \(A^2\equiv-1\bmod F_n\) with \(A\not\equiv\pm M\). Keep the actual probe pair \(y\equiv Ax\bmod F_n\), \(xy\ne0\), not just a chosen Gaussian generator.

**Unbounded premium.** Uniformly over all alternative slopes and probes, the infimum of \(|xy|/M\) tends to infinity as \(n\to\infty\), with an empty family interpreted as infinity. This does not assert that alternative charts exist at infinitely many levels or that further Fermat primes are impossible. The proof of the asymptotic statement uses [Ridout's theorem on restricted-denominator approximations](https://doi.org/10.1112/S0025579300001182), without claiming an effective cutoff. There is also an elementary uniform bound **\(|xy|>4M\) for \(M\ge16\)**.

## Why a bounded product forces a finite Diophantine alphabet

Since \(F_n\mid x^2+y^2\), reorder the absolute values as \(1\le u\le v\) and write
\[
 u^2+v^2=L(M^2+1).
\]
If \(uv\le KM\), then \(v\ge M/\sqrt2\), so \(1\le u\le\sqrt2K\). Also \(1\le L\le 2K^2\). The same fixed pair (u,L) must recur on any infinite sequence of bounded-product alternative probes. But
\[
 v^2-LM^2=L-u^2.
\]

If L is nonsquare, \(v/M\) approaches the algebraic irrational \(\sqrt L\) with error \(O_{K}(M^{-2})\). The reduced denominator is a power of 2. These reduced denominators tend to infinity along a subsequence (bounded denominators near a fixed irrational yield only finitely many rationals). Ridout forbids infinitely many reduced dyadic approximations with error less than denominator to the power \(-3/2\), whereas \(O_K(M^{-2})\) is eventually smaller than this since the reduced denominator is at most M.

If \(L=r^2\), factor \((v-rM)(v+rM)=r^2-u^2\). For arbitrarily large M this forces \(v=rM,\ u=r\). Each prime divisor of \(F_n\) has \(\operatorname{ord}_p(2)=2^{n+1}\), since \(2^{2^n}\equiv-1\) and the possible orders divide \(2^{n+1}\). Thus the least divisor prime tends to infinity and r is invertible modulo \(F_n\) for large n. The original signed congruence now forces \(A=\pm M\), since \(M^{-1}\equiv-M\pmod{F_n}\) if the coordinates were exchanged. This contradicts the alternative chart condition.

## An elementary effective fourfold gap

Assume \(uv\le4M,\ M\ge16\). Then u≤5. Using \(L\le(u^2+16M^2/u^2)/(M^2+1)\), followed by \(v^2\equiv L-u^2\bmod16\), the only possibilities are
\[
\begin{array}{c|l}
u&L\\\hline
1&1,2,5,10\\
2&4\\
3&\varnothing\\
4&1\\
5&\varnothing .
\end{array}
\]
For u=1,L=1 and u=2,L=4 the slope is canonical (2 is a unit). For u=4,L=1, \((M-v)(M+v)=15\) is impossible for M≥16. The remaining u=1 cases factor as follows:
- L=2: \((v-1)(v+1)=2M^2\), both factors powers of 2 and differing by 2, so \(v=3,M=2\).
- L=5: \(v=2w\) and \((w-1)(w+1)=5(M/2)^2\). Here w is odd; one factor has 2-adic valuation exactly 1 and odd part at most 5, hence is at most 10. The other is at most 12. Their product is already at least 320 for M≥16, impossible.
- L=10: \((v-3)(v+3)=10M^2\). Again both factors are positive and even, one has valuation exactly 1 because the difference is 6, and its odd part is at most 5. Their product is at most 160, impossible.

The alternative charts can lower the *maximum* coordinate, but their product cost relative to the canonical M is not merely larger by a fixed factor: it escapes every constant as the dyadic spacing grows.
