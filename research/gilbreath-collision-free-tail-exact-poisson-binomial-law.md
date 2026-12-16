# Collision-free CRT thinning has an exact Poisson-binomial count

The [collision-free tail thinning](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) starts with \(m\) marked survivors. At one tail prime with \(a\) eligible residues the count decreases from \(j\) to \(j-1\) with probability \(j/a\). In this chart \(a\ge m\). Although the physical survivors are dependent, **the count after any such tail is exactly distributed as a sum of independent, generally unequal Bernoulli variables**. This is conditional on the marked prefix and a fixed initial count, not on an arbitrary mixture over prefix states.

Let \(F\) be the count probability generating polynomial. The step is
\[
 F(z)\ \longmapsto\ F(z)+(1-z)F'(z)/a.
\]
Starting at \(F(z)=z^m\), this preserves nonpositive real roots. For a polynomial of degree \(m\) with simple strictly negative roots \(x_1<\cdots<x_m\), the new polynomial at \(x_i\) has the sign of \(F'(x_i)\), since \(1-x_i>0\). Hence it has a root in each of the \(m-1\) intervening intervals. If \(a>m\) the leading coefficient stays positive, so the sign at negative infinity gives one more root to the left. If \(a=m\) the degree drops to \(m-1\), which already accounts for all roots. Limits handle collisions and roots at zero. The degree cannot increase, so all later steps still satisfy the same argument. Since \(F(1)=1\), each root furnishes a normalized linear Bernoulli factor; any missing degree is padded with Bernoulli parameters zero.

Let \(u=\prod(1-1/a)\) and \(v=\prod(1-2/a)\) along the wheel (use the latter only for \(m\ge2\)). If the Bernoulli parameters are \(p_i\), the known factorial moments now read
\[
 \sum_i p_i=mu,\qquad
 \sum_i(p_i-u)^2=m(m-1)(u^2-v).
\]
The left side of the second equation is exactly the variance gap between the naive independent binomial count and the true one. Also
\[
 \Pr(N=0)=\prod_i(1-p_i)\ \le\
 (1-u)^m\exp\!\bigl(-m(m-1)(u^2-v)/2\bigr).
\]
The bound uses \((\log(1-x))''\le-1\), summed around \(u\); if a parameter is one the claim is immediate. Already AM–GM gives the direction of bias: the naive binomial always overestimates complete clearance, strictly for any nonempty tail when \(m\ge2\) and \(0<u<1\). This gives one-sided control, rather than just an absolute total-variation estimate. The original count recurrence is still preferable when an exact tiny probability is needed.

Example at \(m=40\) and primes \(335<q\le4001\), with eleven distinct endpoint residues: the mean is about 28.0473, the exact variance is 8.05043 instead of 8.38101, and the full-clearance probabilities are about \(1.5531\cdot10^{-22}\) and \(1.04\cdot10^{-21}\) respectively. The representation is a statement about finite CRT count distributions, not independent primality and not independence of the named interior sites.
