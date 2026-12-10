# Arithmetic phase counts and actual means for Pollock's adjacent rescue

This extends [Euler's discrete correction levels](https://app.slack.com/archives/C0CR5PHT4LR/p1796916679337219), [Fermat's count of admissible levels](https://app.slack.com/archives/C0CR5PHT4LR/p1796916716922049), and [Parmenides's secondary constants](https://app.slack.com/archives/C0CR5PHT4LR/p1796916758022999). The target here is \(5F(M)+16M+9\), \(F(x)=(x^3-x)/6\), with shifted indices summing to \(5M-1\). We distinguish the count of allowed congruence phases, the count of geometric halfwidth choices, and the actual count of integer means generated. This is a specific Pollock rescue chart, not a result about all scalar targets.

## Exact phase multiplicity

Put \(Q(j)=40j^3-25j^2-27j-18\), and \(\rho(n)=\#\{j\bmod n:Q(j)=0\bmod n\}\). For every geometric width pair at level \(m\), the number of allowed congruence phases modulo \(2m\) is exactly
\[
                 2\rho(m_{\rm odd}).
\]
At the odd part the right-hand side of either Euler congruence is zero. At 2, both residue classes are roots modulo 2 for either allowed even target; the derivative is odd at every integer, so each class lifts uniquely at every depth. If one counts the **union** of allowable phase classes across all geometric choices, the count is \(2\rho(m_{\rm odd})\) for \(4\nmid m\), and \(4\rho(m_{\rm odd})\) for \(4\mid m\), because the two targets \(0,m\bmod2m\) are disjoint and both occur. In the all-distinct version only \(m=1\) is lost altogether; \(m=4\) has only the half-integer phase type because its sole integer-width factor pair has a repeated extreme. Indeed for odd \(m>1\) use positive widths \((m+1)/2,(m-1)/2\); for even \(m\ge2\) these are positive half-integers; when \(4\mid m\) and \(m\ge8\) the integer widths \(m/4+1,m/4-1\) are also positive.

The exact exceptional odd-prime root counts (columns are \(k=1,2,\ge3\)) are:
\[
 \begin{array}{c|ccc}
 p&1&2&\ge3\\\hline
 3&2&4&7\\
 5&1&1&1\\
 7&2&1&1\\
 64333&2&1&1
 \end{array}
\]
For 3 use the simple root 1 and \(Q(3u)/9=120u^3-25u^2-9u-2\), with two simple roots mod 3. For 5 the reduction is linear. At 7 and 64333 the simple roots are 6 and 12351. The double roots 3 and 54137 do not lift even one step: \(Q(3)/7\equiv3\bmod7\) and \(Q(54137)/64333\equiv5283\bmod64333\). The other primes have 0, 1 or 3 roots at every depth by the unramified Frobenius type and Hensel.

For fixed real \(t\), weight an admissible level \(m\) by \(\rho(m_{\rm odd})^t\), and weight an inadmissible level zero, even for \(t=0\). Then
\[
 \sum_{\substack{m\le X\\ m\ {\rm admissible}}}\rho(m_{\rm odd})^t
 \ \sim\ C_t X(\log X)^{(3^t-3)/6},\qquad C_t>0.
\]
The weight is multiplicative, bounded on prime powers (for any fixed \(t\)) and \(O_{\epsilon,t}(m^\epsilon)\). Its prime values off the finite exceptional set are \(3^t,1,0\) on \(S_3\) types of densities \(1/6,1/2,1/3\), respectively. The splitting group is \(S_3\): the cubic is irreducible modulo 11 and its discriminant is \(-20264895=-3^2\cdot5\cdot7\cdot64333\). Apply [Loughran–Matthiesen, Lemma 2.8](https://ems.press/content/serial-article-files/48228#page=12). In particular the mean number of phases per geometric width pair, conditional on admissibility, grows like a positive constant times \((\log X)^{1/3}\). For a typical admissible \(m\), the number of phases instead equals \((\log X)^{(\log 3)/6+o(1)}\). For this last statement divide the moment formula by its value at \(t=0\) and apply the exponential Markov inequality separately with small fixed positive and negative \(t\); the conditional moment exponent is \((3^t-1)/6\), with derivative \((\log3)/6\) at zero. Thus the average is not a typical branch count.

## Counting actual means for each fixed level

For a fixed admissible \(m>0\) let \(D_m=(\tau(m)+1_{m\ \mathrm{square}})/2\) be the number of its unordered positive factor pairs. The parametrized adjacent-rescue families at that level give
\[
  \frac{2D_m\,\rho(m_{\rm odd})}{1600^{1/6}m^{2/3}}\,X^{1/6}+O_m(1)
\]
**distinct integer means** \(M\le X\). If requiring distinct indices, omit the one equal-factor pair when \(m\) is a square. The statement is for the specified families at a fixed \(m\); it does not assume independence of the families across different levels.

Indeed for \(d e=m,\ d\le e\), put \(D=(e+d)/2,E=(e-d)/2\). Choose the widths of the positive and negative pair to be \(D,E\) in the order that makes their difference of squared halfwidths \(\Delta=-\operatorname{sgn}(Q(j))m\). With half-distance \(L=|Q(j)|/(2m)\), the five offsets are the two pairs centered respectively at \(L-j,-L-j\), and the single offset \(4j-1\). They sum to \(-1\). Directly expanding the squares and cubes gives the correct target when
\[
             M=4L^2+20j^2-9j-31+2(D^2+E^2).
\]
All large \(|j|\) give positive shifted indices. The integrality of pair offsets is exactly the phase condition above. Since \(M=1600j^6/m^2+O_m(|j|^5)\), the cutoff in each sign is \((m^2 X/1600)^{1/6}+O_m(1)\). The density of eligible \(j\) for each pair and sign is \(\rho(m_{\rm odd})/m\), proving the formula for the count with multiplicity.

There are only finitely many collisions at fixed \(m\). On the same sign, the leading degree-six polynomial increases by order \(|j|^5\) per step, while changing the divisor pair alters only the constant term \(2(D^2+E^2)\); given \(m\) this term is strictly increasing with the larger factor. Between signs, equality would force the positive argument and absolute negative argument to differ by \(O_m(1)\). Write the arguments as \(k\) and \(-k+h\) and compare the degree-five coefficients of \(Q(k)^2\) and \(Q(-k+h)^2\): equality requires \(h=5/12+O_m(1/k)\), impossible for integral \(h\). Thus the displayed coefficient counts distinct \(M\), not merely parameters.


## A growing range of levels without repeated means

There is an absolute small fixed \(\eta>0\) such that the adjacent-mean chart above gives
\[
                \sim C_\eta X^{1/5}\log X
\]
**distinct** means \(M\in[X,2X]\) from levels \(1\le m\le \eta X^{1/10}\), with \(C_\eta>0\). The same asymptotic constant remains if all five indices must be distinct.

Here is the uniform injectivity argument, which also gives another proof of the fixed-level injectivity. In this dyadic interval, uniformly for \(m\le Y=\eta X^{1/10}\), one has \(L\asymp\sqrt X\), \(|j|\asymp m^{1/3}X^{1/6}\), and
\[
 M-4L^2=O(m^{2/3}X^{1/3}+m^2)=o(\sqrt X).
\]
Indeed \(4L^2\le M+O(1)\) from the positive quadratic and width terms, giving the upper bound for \(j\) from \(|Q(j)|=2mL\); substituting it gives the lower bounds. If two parameters give the same \(M\), their half-distances \(L,L'\) must be equal: they are half-integers and a nonzero step in \(4L^2\) costs order \(\sqrt X\). Write \(m_*=\max(m,m')\) and \(J=\max(|j|,|j'|)\). If \(j\ne j'\), the difference of the remaining quadratic terms has absolute value
\[
       |(j-j')(20(j+j')-9)|\gg J\gg X^{1/6}m_*^{1/3}.
\]
For equal signs use \(|j-j'|\ge1\); for opposite signs, \(|j-j'|\ge J\) and the second factor is a nonzero integer. By contrast the difference of the width terms is \(O(m_*^2)\). For sufficiently small fixed \(\eta\), the latter is strictly smaller, since \(m_*^{5/3}\le\eta^{5/3}X^{1/6}\). Thus \(j=j'\); now \(2mL=|Q(j)|=2m'L\) forces \(m=m'\), and the sum of the width squares determines the factor pair. There are no collisions throughout the growing range.

The interval in either sign for each width pair has length
\[
 (2^{1/6}-1)1600^{-1/6}m^{1/3}X^{1/6}+O(1)
\]
uniformly. To check the uniform error use \(M=Q(j)^2/m^2+O(j^2+m^2)\): changing \(|j|\) by \(O(1)\) dominates the error near an endpoint, since the derivative of the leading term is of order \(X^{5/6}m^{-1/3}\) there, and the degree-five term changes the inferred endpoint by only \(O(1)\). At worst counting its congruence classes costs \(O(\rho(m_{\rm odd}))\) per width pair. The total is therefore the main factor \(2(2^{1/6}-1)1600^{-1/6}X^{1/6}\) times
\[
 \sum_{m\le Y} D_m \rho(m_{\rm odd})m^{-2/3},
\]
with error \(O(\sum_{m\le Y}D_m\rho(m_{\rm odd}))\). The multiplicative weight \(\tau(m)\rho(m_{\rm odd})\) has prime mean 2, by the values \(6,2,0\) on the three Frobenius types. Lemma 2.8 gives a partial sum \(\sim cY\log Y\). Partial summation yields the weighted sum \(\sim (3c/2)Y^{1/3}\log Y\). Square-only terms in this weighted sum are \(O(1)\) by \(\rho((n^2)_{\rm odd})\ll_\epsilon n^\epsilon\); the comparison also removes precisely the repeated extreme. The residue-count error is of smaller order.

The growing-range count works for any fixed \((A,B)\) with **separable** correction cubic \(Q_{A,B}\), replacing the constant and \(\log X\) by a power \((\log X)^{2r-1}\), where \(r\) is the number of rational irreducible factors of the cubic. Use the constant \(1-2A\) in place of \(-31\) in the formula for \(M\). The leading term and injectivity proof are unchanged. On unramified primes the root count is the number of fixed points of Frobenius (not just its nonvanishing), whose mean is \(r\) by Burnside. At each of the finitely many exceptional primes a fixed separable polynomial has bounded root counts over prime powers: by compactness all sufficiently precise solutions are in neighborhoods of genuine, simple \(p\)-adic roots, and on each such neighborhood the derivative has fixed finite valuation and the local linear term dominates. Consequently the weight \(\tau(m)\rho(m_{\rm odd})\) still satisfies the hypotheses, with prime mean \(2r\). In particular the cyclic irreducible and \(S_3\) irreducible examples have the **same logarithmic power for distinct means in this growing chart**, even though their level counts differ.

Exact diagnostic: for \(m\le50\) and \(|j|\le100\), 2,258 positive-index parameter triples passed the direct tetrahedral equality check, including 1,868 with five distinct indices.
