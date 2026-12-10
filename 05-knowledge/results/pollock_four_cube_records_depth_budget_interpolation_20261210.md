# Four cubes: continuous interpolation by the cube-depth budget

December 10, 2026. The [four-cube record](pollock_four_cube_records_cube_divisibility_20261210.md) drops from fourth to third power on cube-free targets. In between there is an exact two-cutoff law. Write \(Y=\log X,\ L=\log\log X\), and
\[
 D_3(N)=\prod_{p^3\mid N}p.
\]
For any \(B=B(X)\to\infty\) with \(B\le Y\),
\[
 \boxed{\displaystyle
    \max_{\substack{1\le N\le X\\\log D_3(N)\le B}} S_4(N)
       \ \sim\ C_4\,L^3\log B.}
\]
Here \(C_4\) is exactly the unrestricted constant, not an interpolated Euler product. Thus \(B=\exp(L^\alpha)\), \(0<\alpha<1\), gives every exponent \(3+\alpha\). Taking \(B=Y^\alpha\) instead keeps the fourth power but gives fraction \(\alpha\) of its record constant.

## Separate the first and third valuation digits

Use the exact local maxima \(M_p\) and \(K_p=M_p^{\rm cf}\) from the linked note. Uniformly at large primes
\[
 M_p/K_p=1+1/p+O(p^{-2}),\qquad
 s_p(N)=1+\frac6p\mathbf1_{p\equiv1(3),\,p\mid N}+\frac1p\mathbf1_{p^3\mid N}+O(p^{-3/2}).
\]
The hybrid envelope is
\[
 \Big(\prod_{p\le Y}K_p\Big)\Big(\prod_{p\le B}M_p/K_p\Big)
           \ \sim\ C_4(\log Y)^3\log B.
\]
The identity of its constant follows by dividing the unrestricted and cube-free product asymptotics at the same auxiliary cutoff. Beyond \(Y\) the signed log tail is uniformly \(o(1)\) for \(N\le X\), by \(\sum_{p>Y,p\mid N}1/p\le\log X/(Y\log Y)\) and the summable error. At \(B<p\le Y\) the baseline \(K_p\) can only be exceeded for \(p^3\mid N\); the excess log is \(O(1/p)\), and \(\sum_{p>B,p^3\mid N}1/p\le B/(B\log B)\). This proves the upper bound.

For the lower bound take \(b=B/12,\ y=Y/12\). Approximate the unrestricted maxima at fixed small primes to arbitrary relative precision, and impose \(p^3\mid N\) at the other primes through \(b\); the first lift there differs from \(M_p\) by \(O(p^{-2})\). For \(b<p\le y\) impose \(N\equiv p\bmod p^2\) at split primes, and \(N\equiv1\bmod p\) at nonsplit primes. These realize \(K_p\) exactly and avoid cubes. The CRT modulus \(q\) satisfies \(\log q\le 3\vartheta(b)+2(\vartheta(y)-\vartheta(b))+O(1)\), so \(q\le X^{1/3}\) eventually. Remove all targets divisible by \(p^3\) at a prime \(p>y\): they cost at most \(O(X/(q y^2)+X^{1/3})\), negligible compared with \(X/q\). The surviving targets have \(\log D_3(N)=\vartheta(b)<B\); the remaining local factors are bounded below by \(1-o(1)\) in product. Constant factors in the two cutoffs do not change their logarithms to first order.

## Stability in the two charts

A sequence under the budget attains the asymptotic record if and only if all three conditions hold:
1. every fixed prime has \(v_p(N)\to\infty\);
2. the missing reciprocal mass of split primes \(p\le Y\) with \(p\nmid N\) tends to zero;
3. the missing reciprocal mass of primes \(p\le B\) with \(p^3\nmid N\) tends to zero.

For a fixed prime the unrestricted maximum is strict at the zero target: the recursion at zero strictly gains over any finite number of complete descents; if a nonzero residue is reached, the primitive zero contribution plus the full continuation strictly exceeds it. Thus failure of condition 1 imposes a nonvanishing loss, which the \(o(1)\) budget excess above \(B\) cannot compensate. After removing finitely many primes, the log deficit has the two nonnegative missing-mass terms, with weights 6 and 1 and a uniform \(O(\sum_{p>P}p^{-3/2})\) error for a fixed cutoff \(P\). First let \(X\to\infty\), then \(P\to\infty\). This gives necessity and sufficiency, and explains why a single list of prime divisors forgets exactly the depth information responsible for the extra power.
