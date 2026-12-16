# Two-step wheel balancing has an exact threshold crossover
Use the [equal-mean comparison](https://github.com/eliottcassidy2000/math/blob/5e24a33bef15c1d7c6c8a8854a6d5376fbb430e4/research/gilbreath-collision-free-equal-mean-wheel-majorization.md). Kick the two modified rates to the end, keep singleton survival fixed, and let \(\Delta>0\) be the increase in their product. Write \(a_j\) for the probability that the other steps leave count \(j\). At any threshold \(k\ge0\), the existing two-step identity applied to the threshold indicator gives:
\[
  \Pr_{\rm balanced}(N\le k)-\Pr_{\rm original}(N\le k)
   =\Delta[(k+2)(k+1)a_{k+2}-(k+1)k a_{k+1}].
\]
Only prefix states \(j=k+2\) and \(j=k+1\) contribute. At zero this is the two-survivor gate. The identity is valid for mixtures of prefix laws too.

If the prefix is [Poisson-binomial](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md), the difference has **at most one sign change, from positive to negative**, ignoring zeros. Indeed the sequence \(b_k=(k+2)(k+1)a_{k+2}\) consists of the coefficients of the second derivative of its generating polynomial. Its roots remain real and nonpositive by Rolle interlacing; Newton inequalities imply that \(b\) is log-concave with contiguous support, hence unimodal. The bracket is \(b_k-b_{k-1}\) with zeros outside the support. This establishes a single crossover for one equal-mean two-rate transfer, not for arbitrary mixtures or concatenations of transfers.

For the three-site example with one prior eligible count 7 and replacement \((4,9)\to(5,6)\), \(\Delta=1/180\) and the prefix probabilities at two and three are \(3/7,4/7\). Gains at thresholds \(0,1,2,3\) are \(1/210,1/70,-2/105,0\). Thus balancing helps both complete clearance and at-most-one survivor in this case, yet lowers the chance of at most two. This prices near-clearance without claiming ordinary stochastic dominance or modeling actual prime occurrence.
