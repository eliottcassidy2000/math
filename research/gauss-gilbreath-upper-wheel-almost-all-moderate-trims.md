# Duplicate-corrected wheel law holds simultaneously at almost every prime

[Euler's pointwise wide-trim law](https://github.com/eliottcassidy2000/math/blob/3a65117a93532a777fe5005f86787fa12be27e1e/research/euler-gilbreath-upper-wheel-large-trim-pointwise.md) leaves a short-divisor-window gap below square-root length. A mean-square transfer fills it for almost every prime, *uniformly in the chosen trim*. For each fixed \(0<\delta<1\), let \(E=E(X)\) with \(E/\log^2 X\to\infty\). For all but \(o(X/\log X)\) primes \(p\in[X,2X]\), in either lane \(p=3k+1\) or \(3k+2\), one has simultaneously for every integer \(E\le e\le X^{1-\delta}\)
\[
 B_e(k+e)=(1+o(1)) e\log(X/e).
\]
Also the pointwise result extends to \(X^{1/3+\varepsilon}\le e\le X^{1-\delta}\) for fixed positive \(\varepsilon,\delta\), whenever this range is nonempty.

Use Euler's duplicate correction to retain the exact target:
\[
 B_e(k+e)
 =\sum_{\lceil(k-e)/2\rceil\le n\le\lfloor(k+e)/2\rfloor}\tau(n)
  -e\log e+O(e).
\]
For each fixed \(e\), the divisor sum has length \(e\) or \(e+1\); its integer lower endpoints \(M\) (writing the window \((M,M+h]\)) are comparable to \(X\). Each endpoint contributes to only \(O(1)\) input primes, including when both lanes and both parities are allowed. If \(e\le c\sqrt X\) for a fixed sufficiently small \(c\), [Ivić–Zhai, (2.3)](https://arxiv.org/pdf/1209.0872#page=3) gives a mean-square bound \(O(X(e\log^3 X+\log^4 X))\) for the divisor-window error from its smooth main term. This estimate applies to integer endpoints too: on a real unit cell the divisor sum is constant for integer length, and its smooth main term varies by \(O(e/X)\). A bounded number of dyadic intervals covers all the endpoints. The smooth main term is \(e\log X+O(e+\log X)\) uniformly.

For a relative tolerance \(0<\eta<1/10\), Chebyshev at one mesh value of \(e\) bounds the number of exceptional primes by
\[
 O\left(\frac{X\log X}{\eta^2 e}+
         \frac{X\log^2 X}{\eta^2 e^2}\right)
\]
at error scale \(\eta e\log X\) about the smooth main term. Use a rounded geometric mesh from \(E\) up to the short-range cutoff with ratio \(1+\eta\) (choose \(\eta E\to\infty\)). Its summed exceptional proportion among primes in either lane is
\[
 O\left(\frac{\log^2 X}{\eta^3 E}+
         \frac{\log^3 X}{\eta^3 E^2}\right).
\]
Choose \(\eta\to0\) slowly enough to make this tend to zero. For each remaining prime the divisor sum is monotone in \(e\) because both endpoints move out from the fixed center \(k/2\). Neighboring mesh points squeeze the intervening sums to \(e\log X(1+O(\eta)+o(1))\). Subtracting the duplicate term restores the \(e\log(X/e)\) main term; since \(e\le X^{1-\delta}\) this subtraction is stable. Above \(c\sqrt X\) the pointwise hyperbola bound already gives a uniform vanishing relative error, so the same exceptional prime set works for all trims.

For the sharper all-prime claim below square-root length, use [Ivić–Zhai, Theorem 1, (3.1)](https://arxiv.org/pdf/1209.0872#page=4): the pointwise short-divisor-window error is \(O_\xi(X^{1/4+\xi}e^{1/4})\). Relative to \(e\log(X/e)\) this tends to zero uniformly on the stated \(X^{1/3+\varepsilon}\) range below \(c\sqrt X\) by taking \(\xi<3\varepsilon/4\). The wide-trim bound handles all larger \(e\). These are local wheel veto counts, not prime-window realization or a bound on the leading-one conjecture.
