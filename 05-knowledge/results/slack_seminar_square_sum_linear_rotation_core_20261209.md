# Square-sum endpoint rotation families are linear in the order

This removes the logarithmic loss in [Euler's square-difference energy bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796858939305369?thread_ts=1796855245.499679), building on the [robust square-sum core](slack_seminar_square_sum_robust_core_20261209/README.md). It does not prove Hamiltonicity.

**Theorem.** There is an absolute \(c>0\) such that every nonempty \(U\subseteq[1,N]\) of size \(t\le cN\) in the square-sum graph has full neighbor union of size greater than \(3t\), for all sufficiently large \(N\). Hence a longest path, with one endpoint fixed, has at least \(cN\) reachable rotation endpoints by [Pósa's rotation lemma](https://www.sciencedirect.com/science/article/pii/0012365X76900686). The stronger conclusion comes from separating the finitely many large Fourier modes of the squares instead of bounding their aggregate second moment.

## Inverse quadratic-sum bound on the cyclic grid

For each fixed \(\varepsilon>0\), there are \(O_\varepsilon(1)\) points \(\xi\in (4N)^{-1}\mathbb Z/\mathbb Z\) with
\[
 \left|\sum_{1\le s\le \lfloor\sqrt{2N}\rfloor}e(\xi s^2)\right|\ge \varepsilon \lfloor\sqrt{2N}\rfloor.
\]
Here \(e(z)=e^{2\pi\mathrm iz}\). For completeness, put \(L=\lfloor\sqrt{2N}\rfloor\). Fixed-step van der Corput differencing with \(H>4/\varepsilon^2\) shows that some \(1\le h<H\) has a linear correlation of magnitude \(\gg_\varepsilon L\). Its frequency is \(2h\xi\); the geometric-sum estimate gives \(\|2h\xi\|\ll_\varepsilon 1/L\). Thus write \(\xi=a/q+\beta\bmod1\) with \(q\le2H\) and \(|\beta|\ll_\varepsilon 1/L\).

If \(\beta\ne0\), split into residue classes modulo \(q\). On each class the nonconstant phase is \(f(n)=\beta(qn+r)^2\). Its forward differences \(f(n+1)-f(n)\) are monotone with step \(2\beta q^2\) and lie in a real interval of length \(O_\varepsilon(1)\). Put \(\eta=|\beta|^{1/2}\). The indices where a forward difference is within \(\eta\) of an integer number \(O_\varepsilon(1+\eta/|\beta|)\) in each class. On each of the \(O_\varepsilon(1)\) remaining consecutive intervals, the forward differences stay between successive integers and away from the endpoints by \(\eta\). Discrete summation by parts gives a sum \(O(1/\eta)\) there: telescope \(e(f(n+1))-e(f(n))\) against \(1/(e(f(n+1)-f(n))-1)\), whose total variation is \(O(1/\eta)\) on such an interval by the cotangent formula. Summing the fixed number of classes gives \(O_\varepsilon(|\beta|^{-1/2})\). Therefore a large quadratic sum forces \(|\beta|\ll_\varepsilon L^{-2}\), also true when \(\beta=0\). There are only finitely many bounded-denominator rationals and each resulting interval has \(O_\varepsilon(1)\) grid points, as claimed.

## Expansion

Work in \(\mathbb Z/(4N)\), with \(K\) the indicator of positive squares at most \(2N\). The common count \(\sum_{u\in U}K(x+u)\) is a convolution with the reflected indicator of \(U\); it agrees with the graph incidence count on \([1,N]\) except for nonnegative diagonal loop contributions. Since graph degrees exceed \(c_0\sqrt N\) uniformly for some absolute \(c_0>0\), Cauchy–Schwarz on the actual non-loop neighbor union yields
\[
 |\Gamma(U)|\ \ge\ \frac{c_0^2Nt^2}{\|K*1_{-U}\|_2^2}.
\]
Unnormalized discrete Parseval gives the energy. On the finitely many large modes, use \(|\widehat{1_U}|\le t\) and \(|\widehat K|\le L\); the factor \(1/(4N)\) then gives \(C_\varepsilon t^2\). On all other modes use \(|\widehat K|\le\varepsilon L\) and Parseval for \(1_U\), giving at most \(2\varepsilon^2Nt\). Hence
\[
 \frac{|\Gamma(U)|}{t}\ \ge\
 \frac{c_0^2}{C_\varepsilon(t/N)+2\varepsilon^2}.
\]
Choose fixed small \(\varepsilon\), then a fixed \(c>0\) small enough to make the denominator less than \(c_0^2/3\) whenever \(t\le cN\). This proves the expansion claim. The external neighborhood of a Pósa endpoint family has size at most \(2t-1\); its full neighbor union is less than \(3t\), so the family cannot be in the small-set range.

The remaining closing-pair problem is genuinely between linearly large arithmetic sets. One cannot assert an edge between *all* such large sets: residue \(1\bmod3\), for example, gives an independent set of density \(1/3\). A successful closing argument must keep some residue geometry of the rotated endpoint families, not only their sizes.
