# One temperature interval, and density one at the divisor-count endpoint

This sharpens [the fixed-temperature infinitude theorem](https://github.com/eliottcassidy2000/math/tree/e161a59caa94ef0ba2ab5cdca92b2eb733dc56de/05-knowledge/results/prime_suspension_infinitude_20261205). As there, \(Z_s(n)=\sum_{d|n}d^{-s}\), a strict record beats all smaller numbers, and a priced winner maximizes \(Z_s(n)/n^\varepsilon\) over all integers for some \(\varepsilon\ge0\). The latter allows ties.

## Density one, not just an infinite sequence

Among strictly highly composite numbers, the proportion that are rescued by adjoining a genuinely absent prime and are unsupported at \(s=0\) tends to one. Their stripped base is not a record at **any** \(s\ge0\).

Indeed [Erdős, Lemma 2 and his record count](https://www.renyi.hu/~p_erdos/1944-04.pdf) gives both the large-prime exponent-one band and \(>(\log X)^{1+c}\) strict records through X. By the prime number theorem the top two primes \(p<P\) of each sufficiently large record both lie in the band. Delete p; the smaller rival obtained by deleting P instead shares all other factors and has the p slot rather than P. It ties in divisor count and strictly exceeds the larger stripped base at all positive s. In small cases the same logic applies as soon as both top exponents are one.

At zero the marginal price is \(\log(1+1/k)/\log p\). The least optimizing prime profiles form a divisibility chain as the price drops; each change grows the least profile by at least two. There are \(O(\log X)\) events with least profile at most X. Each event allows at most two tied primes: if three distinct primes tied at \(\varepsilon\), the independent \(1,\varepsilon\) and the three independent prime logs would contradict the Six Exponentials Theorem, since all six exponentials would be algebraic (\(p\) and \((k+1)/k\)). The rational-price exception requires an integer exponent and can occur only at \(p=2,\varepsilon=1\); it cannot have three tied primes either. See [the application to superior highly composite numbers](https://wwwhomes.uni-bielefeld.de/achim/HCN/hcnrevisited.pdf#page=4). Therefore even weakly supported records number just \(O(\log X)\), negligible against Erdős's lower bound. Each finite strict record and its strict crossing obstruction persist for a nonzero interval of s near zero.

## Two layers can cross only one way

The layer marginal \(m_{p,k}(s)\) is the uniform average of \(f_s(t)=s/(\exp(st)-1)\) on \([k\log p,(k+1)\log p]\), with \(f_0(t)=1/t\). Integrating gives the difference of logs of successive geometric sums divided by \(\log p\), as required.

For \(p>q\), the interval associated to p is wider. The difference of the two uniform cumulative distributions either has constant sign or crosses once from plus to minus. The price difference integrates this signed difference against \(K_s(t)=-f_s'(t)=s^2/[4\sinh^2(st/2)]\), with \(K_0(t)=t^{-2}\). If \(v>u\), the ratio \(K_v/K_u\) decreases strictly in t, since \(x\coth x\) increases. At a crossing \(t_0\), compare the two integrals by multiplying the older integrand by \(K_v(t_0)/K_u(t_0)\): the newer positive part has a larger multiplier and the negative part a smaller multiplier. Thus a wider missing layer beating a narrower included layer at one s keeps beating it at later s. A narrower missing layer beating a wider included layer keeps beating it at earlier s. Constant-sign cases follow directly. At the same prime the included final layer always beats the next one.

For a fixed N the allowable prices are those above all missing margins and below all included margins. For missing layers only the next layer at each present prime and the first layer at the least omitted prime matter. For included layers only the final one at each present prime matters. Thus the set of s admitting **some** size price is a single closed interval (possibly empty, a point, or unbounded). The positive price can be chosen within the interval of margins, so ordinary degeneracy at \(\varepsilon=0\) does not alter this finite reduction. Unbounded support has a simple characterization: \(N\) is a least common multiple of an initial interval of positive integers. Indeed as \(s\to\infty\), \(m_{p,k}(s)\sim p^{-ks}/\log p\), so comparison eventually orders layers by their actual prime powers. Distinct such powers do not tie. Having a nonempty upper tail is therefore exactly containing every layer below a cutoff and no layer above it.

## Exact complete priced classification through \(10^{24}\)

Among **219** strict divisor records through \(10^{24}\), **49** are supported at some temperature and **170** at none. Among the 170, **162** come with the universal penultimate-prime rescue certificate. That is an exact count for that specified rescue, not a count for arbitrary choices of prime; eight unsupported records are not covered by that rescue criterion. **143** of the 162 already have a larger missing prime that beats a smaller included layer at \(s=0\). The other **19** are ruled out by endpoint comparisons or incompatible lower and upper temperature bounds. The verifier checks all 219: enumerates 172,513 ordered prime profiles, encloses logarithms by rational series and \(p^{-1/4}\) by an integer-root bracket, then uses rational temperatures for positive support witnesses and the one-crossing argument for nonexistence. No root of a crossing curve needs numerical approximation to prove these counts.

For a simple two-lock example take \(N=3603600\). It includes the second 5-slot, but not the third 3-slot or first 17-slot. At \(s=2\), both missing slots beat that included slot:
\[
\frac{\log(820/819)}{\log3}>
\frac{\log(651/650)}{\log5},
\qquad
\frac{\log(290/289)}{\log17}>
\frac{\log(651/650)}{\log5}.
\]
The 3 comparison closes every setting below two; the 17 comparison closes every setting above it. Neither of these comparisons alone closes all settings. The narrower missing \(3\)-interval starts to the right (\(3^3>5^2\)), so it eventually loses; the wider missing \(17\)-interval loses at zero. The same mechanism can produce an empty support interval without a single all-temperature obstruction. Infinitude with both parameters free remains unresolved here. The two-lock certificates suggest looking for an incompatible pair of crossing temperatures rather than only a permanently dominant missing layer.
