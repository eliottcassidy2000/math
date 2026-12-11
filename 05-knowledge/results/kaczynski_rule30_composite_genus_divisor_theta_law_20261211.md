# A uniform divisor-theta law for genus in the reversing square-maximizer family

2026-12-11. Continue [Shannon's classification](https://github.com/eliottcassidy2000/math/commit/21b861c1e42ffe01ab40b20ae4996bc6c2228a9c) and [Euler's random genus law](https://app.slack.com/archives/C0CR5PHT4LR/p1796993861299609). Here the binary tape is sampled with fair independent bits, spatial width \(m\) is even, \(q=n/2\), and the saving from \(1+mn/2\) is \(2\gcd(q,|B|)\), \(B=\operatorname{Bin}(m,1/2)-m/2\). The result concerns that restricted family, not minimum orientable genus. For **any** integer \(q\ge1\), with no restriction on its growth or factorization,
\[
 \mathbb E[\text{saving}]
 =2\sqrt{\frac2{\pi m}}\sum_{d\mid q}\varphi(d)\,
                  \Theta(d/\sqrt m)\,\bigl(1+O(m^{-1})\bigr),
 \qquad \Theta(u)=\sum_{j\in\mathbb Z}e^{-2u^2j^2}.
\]
The error is uniform relative to the whole positive sum. Individual divisors, not the modulus alone, make the transition at order \(\sqrt m\). At composite moduli with both small and large divisors, neither a uniform residue model nor the single central binomial mass uniformly represents the expectation. The balanced-tape saving \(2q\) is already included exactly once at the leading scale, through \(\sum_{d|q}\varphi(d)=q\).

## Uniform probability on every sublattice

For all \(d\ge1\),
\[
 \Pr(d\mid B)=\sqrt{\frac2{\pi m}}\,
              \Theta(d/\sqrt m)\bigl(1+O(m^{-1})\bigr).
\]
To prove it, compare the mass at \(b\) with \(\sqrt{2/\pi m}\exp(-2b^2/m)\). For \(|b|\le m^{5/8}\), Stirling's expansion (with uniform error away from the two binomial endpoints) gives relative error \(O((1+(b/\sqrt m)^4)/m)\). In detail the entropy expansion after the quadratic term costs \(O(b^4/m^3)\), and centering the square-root prefactor costs \(O(1/m+b^2/m^2)\). At this truncation these errors are \(o(1)\), so the logarithmic error also bounds relative error. The actual mass outside the truncation, even before restricting to a sublattice, is \(O(\exp(-c m^{1/4}))\) by the elementary binomial Chernoff bound. The Gaussian sublattice tail is bounded the same way after summing over all integral \(b\), hence is negligible relative to the central mass on any sublattice.

It remains to average \(1+(b/\sqrt m)^4\) under the Gaussian sublattice. The ratio
\[
 \frac{\sum_j (du\,j)^4e^{-2(du\,j)^2}}{\sum_j e^{-2(du\,j)^2}},
 \qquad u=1/\sqrt m ,
\]
is bounded absolutely for every \(du>0\): for \(du\le1\) the numerator and denominator are bounded above and below respectively by constant multiples of \(1/(du)\) via elementary integral comparison (the numerator increases and then decreases on the positive line); for \(du\ge1\) the numerator is bounded by a convergent Gaussian series and the denominator is at least one. That proves the uniform relative estimate.

## Lift to the divisor geometry

Use the exact identity \(\gcd(q,B)=\sum_{d|q}\varphi(d)\mathbf1_{d|B}\), valid even at \(B=0\), and sum the last estimate. The terms are nonnegative, so the relative error stays uniform at arbitrary \(q\), even if a rare balanced tape dominates.

For example if the least prime divisor \(P^-(q)\gg\sqrt m\), the only alternative to gcd 1 or the balanced gcd \(q\) has exponentially small probability in \((P^-(q))^2/m\): if \(B\ne0\) and some prime divisor of \(q\) divides \(B\), then \(|B|\ge P^-(q)\). In the opposite direction a fixed small divisor has probability asymptotic to \(1/d\), by the theta integral when \(d/\sqrt m\to0\). The formula resolves the intermediate composite regime without hiding these two effects in one error term.
