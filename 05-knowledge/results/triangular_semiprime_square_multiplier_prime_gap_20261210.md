# A prime-gap dictionary for triangular square multipliers

December 10, 2026. Combine [Gauss's planar Pell classification](https://github.com/eliottcassidy2000/math/commit/861528d70e1713ddf98e9f0a64e330152aa711e9) and [Euler's two Lehmer factors](https://app.slack.com/archives/C0CR5PHT4LR/p1796886893750559). When the square-multiplier base is a semiprime, the two factors become a pair of primes. Their **difference** determines exactly whether the triangular or hexagonal pair exists.

Let \(Q=p(p+2k)\), with \(p,p+2k\) distinct odd primes and \(k\ge1\). Define
\[
Y=1+\frac{p^2-1}{2k(p+k)}.
\]
There is a positive triangular pair with ratio \(Q^2\) if and only if \(Y\) is an odd integer at least three. If it exists it is unique. It is a hexagonal pair if and only if \(Y\equiv3\pmod4\). In particular:

- For twins (\(k=1\)), \(Y=(p+1)/2\). There is exactly one triangular pair if \(p\equiv1\pmod4\), and exactly one hexagonal pair if \(p\equiv5\pmod8\).
- For every fixed \(k>1\) the smaller prime satisfies \(p+k\mid k^2-1\). Thus only the twin gap can have an **unbounded** such family; existence of infinitely many eligible twins is not asserted.
- Gaps \(4,6,8,10\) give no pair. At gap \(12\), the only pair of primes is \(29,41\), giving \(Y=3\), \(Q=1189\), and a hexagonal pair with smaller value \(1\).
- The even semiprime base \(Q=2p\) with \(p\) odd prime always gives one triangular pair, the triangular root family at \(Y=p\), but never a hexagonal pair. No prime-square semiprime base gives a positive triangular pair.

## Proof

Writing the triangular numbers as \((X^2-1)/8\) and \((Y^2-1)/8\), with \(X,Y\ge3\) odd, gives
\[
X^2-(Y^2-1)Q^2=1.
\]
All its positive coefficient solutions are \((Y+\sqrt{Y^2-1})^j\), \(j\ge1\): the coefficient-one unit is the least positive one greater than \(1\), and division by its powers puts any other integral norm-one unit back in that interval. The recurrence in \(j\) shows \(Q\equiv j\bmod2\).

Suppose \(Q\) is odd and \(Q>1\), so \(j\ge3\) is odd. Let \(\eta^2=Y+\sqrt{Y^2-1}\). The two factors
\[
L=\frac{\eta^j-\eta^{-j}}{\eta-\eta^{-1}},\qquad
R=\frac{\eta^j+\eta^{-j}}{\eta+\eta^{-1}}
\]
are integers: on the odd indices both obey the recurrence with coefficient \(2Y\), and start at \(1,2Y+1\) and \(1,2Y-1\), respectively. Both exceed \(1\) and are odd. They satisfy
\[
Q=LR,\qquad (Y-1)L^2-(Y+1)R^2=-2.
\]
The latter follows by subtracting the squared difference and sum of \(\eta^{\pm j}\), using \((\eta\mp\eta^{-1})^2=2(Y\mp1)\). It implies \(\gcd(L,R)=1\). Also \(L>R\) for \(j>1\), since \((\eta^{2j}-1)/(\eta^{2j}+1)\) strictly increases with \(j\). Thus for a semiprime both must be the two distinct primes, \(L=p+2k\) and \(R=p\). Substituting and isolating \(Y\) gives the formula above.

Conversely, if \(Y\) from that formula is an odd integer at least three, use
\[
X=\frac{(Y-1)(p+2k)^2+(Y+1)p^2}{2}.
\]
The two terms in the numerator differ by \(2\). Consequently \(X^2-1=(Y^2-1)Q^2\), and \(X\equiv Y\pmod4\) because both squared primes are \(1\bmod8\). This proves existence, uniqueness, and the hexagonal criterion: centered hexagonal indices are precisely \(3\bmod4\). For the fixed-gap bound reduce \(p^2-1\) modulo \(p+k\). For \(k=2,3,4,5,6\), the only prime candidates from the divisor test are respectively none; \(5\); \(11\); \(3,7,19\); \(29\); applying the odd-integral test yields just \(29\) at \(k=6\).

If \(Q=2p\), its Pell step is even and the recurrence modulo \(Y\) shows \(Y\mid Q\). Since \(Y\ge3\) is odd, \(Y=p\). Its second step has coefficient \(2Y\), and coefficients increase, so no other step is possible. At that step \(X=2Y^2-1\equiv1\pmod4\), so it never gives a hexagonal pair. This also excludes the even prime-square base \(4\); odd prime-square bases are excluded by the coprime odd factors above.
