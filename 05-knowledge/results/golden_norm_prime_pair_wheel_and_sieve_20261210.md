# The golden-norm prime wheel on the first nontwin Pell rail
December 10, 2026. [The first nontwin Pell rail](https://app.slack.com/archives/C0CR5PHT4LR/p1796887083054809) requires simultaneous primality of
\[
 f_-(K)=K^2-K-1,\quad f_+(K)=K^2+K-1,\qquad K\equiv2\bmod4
\]
(\(K\equiv6\bmod8\) for the hexagonal slice). The local rule, unconditional upper bound, and conditional counting prediction are distinct results.

## Exact local wheel and ending pairs

After parametrizing the displayed progression, let \(\nu(p)\) count residues making either value zero mod \(p\). At 2 it is 0 because both values are odd. At 5 it is 2, one root for each polynomial. For other odd primes it is 4 if \(p\equiv\pm1\bmod5\), and 0 otherwise: the discriminant is 5, and common roots are impossible because the difference is \(2K\) and the common value at \(K=0\) is \(-1\). The affine parametrization is invertible at every odd prime, so these counts are identical for the triangular and hexagonal progressions. They show no local obstruction.

In particular, all prime pairs on this rail have last digits only \(1\) and \(9\). After removing the roots \(K\equiv2,3\bmod5\), the three allowed residue classes \(0,1,4\bmod5\) give ordered ending pairs \((9,9),(9,1),(1,9)\), respectively. Any finite wheel including 5 and other odd primes gives these three types exactly equal candidate weights by CRT. This is **not** a statement of unconditional equality of prime counts. Both factors are \(1\bmod4\); the hexagonal slice further requires the smaller prime to be \(5\bmod8\) and the larger one \(1\bmod8\).

## A common constant and an unconditional upper bound

The progression-parametrized singular series is
\[
 \mathfrak S=\prod_p\frac{1-\nu(p)/p}{(1-1/p)^2}
 =\frac{5}{3\,L(1,\chi_5)^2}
 \prod_{p\equiv\pm1\ (5)}\frac{1-4/p}{(1-1/p)^4}
 \prod_{\substack{p\equiv\pm2\ (5)\\p>2}}(1-p^{-2})^{-2}.
\]
Here \(\chi_5\) is the quadratic character modulo 5. To obtain the absolutely convergent expression, divide each local factor by \((1-\chi_5(p)/p)^2\). The exceptional ratios at 2 and 5 are \(16/9\) and \(15/16\), giving \(5/3\). The usual finite Fourier expansion of \(-\log(2\sin(\pi a/5))\) gives \(L(1,\chi_5)=2\log((1+\sqrt5)/2)/\sqrt5\). Numerically the resulting series is about \(10.83\); the remaining log factors are \(O(p^{-2})\).

The two parametrized polynomials are distinct, irreducible (their discriminants have square class 5) and have positive leading coefficients. The [polynomial upper-bound sieve, Ford equation (3.7)](https://ford126.web.illinois.edu/sieve2023.pdf#page=35) gives \(O(T/\log^2 T)\) simultaneous prime values for \(K\le T\). Since the product base is \(K^4-3K^2+1\), this gives an unconditional \(O(X^{1/4}/\log^2 X)\) bound for bases at most \(X\) on this rail. All deeper rails have only \(O(X^{1/6})\) candidates even before primality: at their step \(2r+1\), \(r\ge3\), the base \(S_{2r+1}(Y)\) is at least \((2Y-1)^{2r}\), by the recurrence; sum over \(r=O(\log X)\). Thus the same sieve-order upper bound holds for the entire nontwin semiprime mechanism.

## Prediction, not a prime-pair theorem

[Bateman–Horn](https://www.ams.org/mcom/1962-16-079/S0025-5718-1962-0148632-7/S0025-5718-1962-0148632-7.pdf) predicts, for base at most \(X\), asymptotics \(\mathfrak S X^{1/4}/\log^2X\) for triangles and half that for hexagons. Indeed \(K\le X^{1/4}(1+o(1))\), the progression densities are \(1/4,1/8\), and the two prime logs contribute \(4\log^2K\). Applying the conjecture separately to each surviving class modulo 5 predicts thirds for the three ending types: substituting the class removes its two forbidden roots from the local behavior, multiplying the singular factor at 5 by \(5/3\), and the progression has one fifth as many arguments. No lower bound or infinitude of simultaneous prime golden norms is asserted.
