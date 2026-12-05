# Read the 5157/496 selector from zero and infinity at once

Let \(u_n=\log n/n\), \(a=u_2=u_4\), \(g=u_3-a=\tfrac16\log(9/8)\), and \(\lambda=5157/496\). In [Burns's convention](https://marvinrayburns.com/ThegeometryV11.pdf), write
\[
M(t)=\sum_{n\ge1}(-1)^n(e^{u_nt}-1),\qquad M(1)=C_{\rm MRB}.
\]
This note joins that transform to the **actual** [physical digit bank](radix-5157.md). It reads the digit word, not the starting Hamiltonian count.

## A two-ended MRB kernel

Define \(F(t)=1+e^{-u_3t}M(t)\). Pair terms in \(M\) as \((1,2),(3,4),(5,6),\ldots\), noting that \(u_n\) strictly decreases for \(n\ge3\). The negative intervals \([u_{2m},u_{2m-1}]\), \(m\ge3\), are disjoint subsets of \([0,u_5]\). Integration of \(t e^{tu}\) on the intervals gives entire convergence after pairing, the bounds
\[
2e^{-gt}-e^{-(u_3-u_5)t}\ \le F(t)\ \le2e^{-gt}-e^{-u_3t}\quad(t\ge0),
\]
and therefore \(e^{-gt}\le F(t)\le2e^{-gt}\). For example, the total contribution of the negative intervals to \(e^{-u_3t}M(t)\) lies between \(-e^{-(u_3-u_5)t}+e^{-u_3t}\) and zero. In particular \(F(0)=1\), \(F(+\infty)=0\), and \(e^{gt}F(t)\to2\). The slope \(F'(0)=M'(0)\) is strictly positive: the lower bound has slope \(2a-u_3-u_5>0\), equivalent to \(2^{15}>3^5 5^3\). Also \(|F(t)-1|\le (u_3+u_5)t\) from the total interval length. Thus this is not a monotone interpolation: it first rises, then decays.

The radix difference \(G(t)=F(t)-F(\lambda t)\) tiles the log line with total 1:
\[
\sum_{j\in\mathbb Z}G(\lambda^jt)=1\qquad(t>0).
\]
There is absolute convergence, with low-end truncation bounded by \((u_3+u_5)\lambda^{-J}t\) and high-end truncation bounded by \(2e^{-g\lambda^K t}\) when the telescope runs from \(F(\lambda^{-J}t)\) to \(F(\lambda^Kt)\). At \(t=1\), the two nonoverlapping halves sum to \(1+e^{-u_3} C_{\rm MRB}\) and \(-e^{-u_3} C_{\rm MRB}\), respectively.

This also gives a frequency result. The Mellin transform of \(G\) on \(\Re s>-1\) equals \((1-\lambda^{-s})\mathcal M F(s)\), first by change of variables for \(\Re s>0\), then by continuation. Indeed \(\mathcal M F(s)=1/s+\int_0^1(F(t)-1)t^{s-1}\,dt+\int_1^\infty F(t)t^{s-1}\,dt\). Consequently
\[
\mathcal M G(0)=\log\lambda,\qquad
\mathcal M G(2\pi i m/\log\lambda)=0\quad(0\ne m\in\mathbb Z).
\]
These are imposed by the radix, not intrinsic zeros of \(M\). The kernel decay scale is independent of the radix clock: \(\lambda=3^3\cdot191/(2^4\cdot31)\) and \(e^{6g}=9/8\), so they share no positive powers.

## One curve, three exact readings

Use the signed digit word \(P(z)=\sum_{j=0}^{k-1}d_j z^j\) with \(|d_j|\le44439\). Its MRB reading is
\[
S_P(t)=\sum_j d_j\lambda^j F(\lambda^j t).
\]
At zero \(S_P(0)=P(\lambda)=R/496^{k-1}\), precisely the normalized repair in the existing decoder. To first order \(S'_P(0)=M'(0)P(\lambda^2)\), which distinguishes every two finite certified digit words (regarding trailing zeros as the same word). To prove this, remove the initial zero coefficients of a nonzero difference polynomial. If it vanished at \((5157/496)^2\), the rational-root theorem would force its nonzero constant coefficient to be divisible by \(5157^2\). That is impossible because every coefficient of the difference has absolute value at most \(88878<5157^2\).

At the other endpoint, let \(i\) be the first nonzero index. Then
\[
\lim_{t\to+\infty}e^{g\lambda^i t}S_P(t)=2d_i\lambda^i.
\]
The exponent reads the first occupied position, and the amplitude reads its signed digit. There is also a uniform finite rounding decoder. After subtracting the already read terms at positions \(<i\), choose \(t_i=2/(g\lambda^i)\), divide the residual by \(\lambda^i F(2/g)\), and round to the nearest integer. The total contribution of the later terms is at most
\[
2\cdot44439 \sum_{m\ge1}\lambda^m e^{-2(\lambda^m-1)}
\le \frac{2\cdot44439\cdot11 e^{-18}}{1-11e^{-180}}<0.016,
\]
using \(10<\lambda<11\). This is a digit decoder for analytic observations, not a precision claim about large integer path totals.

### Two physical words with the same repair and different readings

The words \((2578,-248)\) and \((-2579,248)\) differ by \((5157,-496)\). Both give \(R=-248\) at depth two and hence the same signed difference of four-flip gains, \(29,760\). At zero their curves agree, but their slopes differ by \(5157(1-\lambda)M'(0)\ne0\); at infinity their first digit already separates them.

Literal outgoing masks and contact receipts \((x,y)\):

| Digit | Block masks | \((x,y)\) |
|---:|---|---|
| \(2578\) | 216,161,131,134,142,157,190,0 | 3,64 |
| \(-2579\) | 216,161,131,134,142,157,190,0 | 26,192 |
| \(-248\) | 232,197,129,134,143,158,188,0 | 68,35 |
| \(248\) | 232,197,129,134,143,158,188,0 | 35,68 |

The missing ingredient for absolute Chan–Pak coverage is an independent physical observable that tracks the starting height. This MRB curve supplies an exact extra observable for the **digit word**, but two contact receipts with the same digits can still have different starting heights. Conflating those two levels would reproduce the old selector mistake.

For a concrete limit on the new observable, in the first word toggle the shared contact at bit 2 of its first block: ((x,y)=(3,64)) becomes ((7,68)). The complete digit word, the whole MRB curve, and the signed repair of 29,760 are identical. Using the [marked transfer](radix-5157.mjs), the original four heights in the order ((H_x,H_x',H_y,H_y')) are ((12848503791185,12861947484121,13081171569197,13094615232373)); after the common toggle they are ((13216014238097,13229293179673,13451612629397,13464891541213)). The baseline changed by **367,510,446,912** despite identical analytic data. This is an exact reason to build the next observable from common contacts rather than only from signed digit differences.
