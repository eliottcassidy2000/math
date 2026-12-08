# Euler-product approximation and a controlled spike/deficit test

Companion to the [Farey prime-count budget](FAREY-BUDGET.md). The standard Erdős #50 law corresponds to no tilt below. The new signed response does **not** assert a spike or deficit for the untilted rare sector itself.

## 1. Product height is different from the reduced denominator

For a finite prime subset \(S\) let \(\rho(S)=\prod_{p\in S}(1-1/p)\) and \(D(S)=\prod_{p\in S}p\). There is only one \(\rho(S)\) per squarefree \(D\), not a full grid of possible numerators. For \(\tau>1\) define
\[
W(\tau)=\{x\in(0,1): |x-\rho(S)|< D(S)^{-\tau}\text{ for infinitely many finite }S\}.
\]
Then \(\dim_H W(\tau)=1/\tau\), and the lower dimension can be approached inside every open subinterval. This is a spectrum in **unreduced product height**, not the usual rational approximation spectrum.

The upper bound follows by covering with one interval per squarefree \(D\): the sum of their \(s\)-powers converges for \(\tau s>1\). For the lower bound take \(\lambda>\tau+1\), scales \(P_n\) with \(\log P_{n+1}=\lambda\log P_n+O(1)\), and choose one prime in every \([P_n,2P_n)\), starting at arbitrarily large \(P_1\). The omitted suffix in log coordinates is \(O(1/P_{n+1})\), hence likewise in ratio coordinates, whereas \(\log D_n=(\lambda/(\lambda-1)+o(1))\log P_n\). Thus every resulting limit is in \(W(\tau)\). To place the set in an interval, append these primes to a fixed prefix with product in that interval; finite products are dense by divergence of \(\sum_p1/p\) and prime displacements tending to zero. The [repo's prime-cylinder geometry](../erdos50_weighted_tangents_20261207/README.md) can be reused without its slope estimate: the number of length-\(n\) prefixes is \(M_n=P_n^{\lambda/(\lambda-1)+o(1)}\) by the prime number theorem. Distinct siblings are \(\gg P_n^{-2}\) apart by the derivative of \(-\log(1-1/p)\) and the suffix is \(o(P_n^{-2})\); the same separation for level \(n\) follows by considering the first differing mark. On the equal-weight branching law, for \(P_{n+1}^{-1}\le r<P_n^{-1}\) a ball meets \(O(1+rP_n^2)\) level-\(n\) cylinders, giving mass \(O_s(r^s)\) for each \(s<1/(\lambda-1)\), by testing at the two endpoints and the break at \(r=P_n^{-2}\). The logarithm and exponentiation are bi-Lipschitz on the compact range in question. Take \(\lambda\downarrow\tau+1\).

Outside \(W(\tau)\) and the countable finite-product anchors one has \(|x-\rho(S)|\ge c_xD(S)^{-\tau}\) for **all** finite subsets, by reducing \(c_x\) for the finitely many exceptions. Apply the jumping-prefix proof (with \(D_i\) in place of the reduced denominator) to get
\[
K\ge\frac{\log\log(1/h)}{\log(1+\tau)}-O_x(1).
\]
For \(1<\tau<e-1\), the leading coefficient is larger than 1. Thus outside an explicit exceptional set of dimension \(1/\tau\), the unconditioned typical prime-count sector cannot supply any landings, even for irrational centers. This does not bound the dimension of the finite-positive-derivative set: it says which sector would have to supply the tangent at those points. Lebesgue-a.e. \(x\) admits every \(\tau>1\), counted via rational choices of \(\tau\).

By contrast the classical totient law almost surely has infinite approximation exponent in this height. For each fixed integer \(M\ge3\) choose \(X_n\) so fast that the deterministic prime log-budget through \(X_{n-1}^M\) is \(o(\log X_n)\). In the independent block \((X_{n-1}^M,X_n^M]\) require the accumulated selected log-prime sum through \(X_n\) to be at most \(2\log X_n\) and no selected primes in \((X_n,X_n^M]\). The first condition has probability bounded below by partial summation and Markov; the second has probability \(\sim1/M\) by Mertens; the conditions and successive blocks are independent. Infinitely many such blocks occur almost surely. Independently of this step, Markov and summability show the total real displacement beyond \(X_n^M\) is at most \(X_n^{-M+1}\) eventually almost surely. The prefix through \(X_n\) has product at most \(X_n^3\) on the successful blocks. Therefore the a.s. approximation exponent is at least \((M-1)/3\) for every \(M\). There are almost surely infinitely many activated primes, so the prefix products eventually grow. This recovers a zero-dimensional carrier, but does not settle an exceptional pointwise derivative question.

## 2. Tilt the physical prime weights, not the list of addresses

Fix a rational non-anchor center \(t=-\log(A/B)\). Let \(\mu_\gamma\) be the law with independent activation probabilities \(\gamma/(p-1+\gamma)\), for a fixed \(\gamma>0\). The original law is \(\mu_1\). On the first \(y\) primes the likelihood ratio to \(\mu_1\) is exactly
\[
Z_y(\gamma)\,\gamma^K,\qquad Z_y(\gamma)=\prod_{p\le y}(1+(\gamma-1)/p)^{-1}\asymp_\gamma (\log y)^{1-\gamma}.
\]
Let \(L=\log(1/h)\) and \(\kappa=1/\log2\). Every address within \(O(h)\) of the center has \(K\ge\kappa\log L-O_B(1)\) by the Farey budget. It follows that **if the original law has finite positive derivative at this rational non-anchor**, then:

* For \(0<\gamma<1\), the two one-sided slopes of \(\mu_\gamma\) tend to zero. Its centered difference quotient is \(O_{\gamma,B,t}(L^{\,1-\gamma+\kappa\log\gamma})\).
* For \(1<\gamma<2\), both one-sided slopes of \(\mu_\gamma\) tend to \(+\infty\); each is \(\gg_{\gamma,B,t} L^{\,1-\gamma+\kappa\log\gamma}\). At \(\gamma=2\) this gives a positive lower bound, not divergence.

The exponent \(1-\gamma+\log_2\gamma\) is positive inside \((1,2)\), vanishes at 1 and 2, and is negative below 1. It is maximized at \(\gamma=\kappa\), where it equals the same \(I(\kappa)\) that appears in the Chernoff bound. This is the exponential change-of-measure dual, not a new universal upper bound.

For the full-law comparison take \(y=h^{-1}L^C\) with \(C\) a sufficiently large fixed constant. The original finite head has its hypothesized tangent and centered mass \(O(r+h)\) by the mean-tail comparison. For \(\gamma<1\), the tilted head's centered mass is bounded by \(O_\gamma(L^{1-\gamma}(r+h))\) everywhere in a fixed neighborhood, by the global head likelihood upper bound \(\gamma^K\le1\). The independent tilted real tail has mean \(O_\gamma(1/(y\log y))\). Applying the same Lipschitz probe comparison as for the original head, multiplied by \(L^{1-\gamma}\), costs \(O_\gamma(h L^{-C-\gamma})\). Choose a nonnegative compact Lipschitz probe majorizing the whole rescaled window. Within its support the stronger likelihood bound \(O(L^{1-\gamma+\kappa\log\gamma})\) holds; choose \(C\) to make the tail error smaller than this bound times \(h\). The upper estimate in fact needs just an original bounded centered quotient, not a positive slope. For \(\gamma\ge1\) take head mass inside a closed interval strictly inside either desired one-sided \(h\)-window. Original finite positive slope gives \(\gg h\) mass there, the likelihood ratio gives the lower estimate, and the independent real tail is smaller than the window margin with probability \(1-o(1)\). No tilted bounded-slope assumption is used.

A literal deletion variant of the upper estimate uses independent random keep/delete marks on all primes, each kept with probability \(1/4\); on the retained set use the original \(1/p\) activation rates. The law averaged over the random alphabet then uses probability \(1/(4p)\). Its head normalizer is \(\asymp L^{3/4}\), its per-activation likelihood is at most \(1/4\), and the same comparison gives average centered mass divided by \(h\) of size \(O(L^{-5/4})\), at any rational non-anchor where the original law has bounded centered quotient. By summability at \(h=e^{-n}\) and monotonicity between consecutive scales, for almost every such prime alphabet its CDF has zero derivative at that center. There are countably many rational centers, so this holds simultaneously at all of them meeting the hypothesis. This is a genuine deficit for thinned alphabets, not an assertion about recombining the prime colors.

## Remaining target

The untilted law could still balance its rare, tall addresses to give a flat tangent. The next test should control the landing-conditioned distribution *inside* the anomalous count sector, not approximate the conditional law using its globally typical prime count. Neither Hausdorff approximation spectra nor the above perturbations decide the original #50 question.
