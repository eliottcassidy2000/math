# The unmarked critical wheel profile is Poisson, not a wrapped normal

In the [Perez Ibarra–Flores Rodriguez independent-retention model](https://arxiv.org/html/2612.17568v1#S1.SS3), the [marked endpoint limit](https://github.com/eliottcassidy2000/math/commit/d5a99ee3dd7b5cd6f10386f6d958db8baf250c6d) is a wrapped Gaussian on a single wheel column. Discarding that marking gives a different critical law, at the larger scale identified by the [logarithmic cutoff](https://github.com/eliottcassidy2000/math/commit/984a1c9a2717b264c0d12c6106c87051b0cc8965).

Write \(\Sigma=\sqrt{V_*}\log x_*\) for the endpoint's physical Gaussian scale, \(Q\) for its even primorial wheel modulus, and \(\delta=\varphi(Q/2)/(Q/2)\) for the density on odd sites. Here \(x_*\asymp n\log n\) is the expected-rank crossing, \(V_*\asymp n\) is the count variance, and the same typical exposed-start conditions as in the marked local limit apply. Let \(M=2^{k-1}\) be the number of odd low words, and
\[
 \lambda=\frac{2M}{\Sigma\delta}.
\]
If \(\lambda\to\lambda_0\in(0,\infty)\), the unmarked total-variation distance from uniform tends to
\[
 \frac12\mathbb E|Z_{\lambda_0}-1|,\qquad
 Z_\lambda=\lambda\sum_{u\in\Pi}\phi(\lambda u),
\]
where \(\Pi\) is a unit-intensity Poisson process on the line and \(\phi\) is the standard Gaussian density. The point process is a limit over a **uniformly sampled residue class**, not an independence claim about retained endpoints as a sequence. This does not apply to the actual primes or to higher apex bits.

## 1. Gaussian weights reduce the question to a random translate of the wheel

Use odd coordinates \(s=(x-1)/2\), \(\mu=(x_*-1)/2\), \(\sigma=\Sigma/2\), \(R=Q/2\). The local limit gives \(o(1)\) in total variation from the normalized weights
\[
 \frac1{\delta\sigma}\phi((s-\mu)/\sigma)\,{\bf1}_{(1+2s,R)=1}.
\]
The normalization tends to one by the wheel-period Riemann estimate. For a uniformly chosen low word \(v\in\{0,\ldots,M-1\}\), set \(a_0=\lfloor\mu/M\rfloor\) and substitute \(s=v+M(a_0+j)\). The mass at \(v\), divided by \(1/M\), is
\[
 \lambda\sum_{j\in\mathbb Z}\phi\bigl(\lambda\delta(j+\theta_v)\bigr)
             {\bf1}_{(U_v+j,R)=1},
\quad
 \theta_v=v/M-\{\mu/M\},\quad
 U_v=(1+2v)(2M)^{-1}+a_0\bmod R .
\]
In particular \(2M\) is invertible modulo R. Uniform \(v\) gives \(U_v\) within \(O(R/M)\) in TV of uniform on the wheel, and each class probability is at most \((1+O(R/M))/R\). Since \(R=n^{o(1)}\) while \(M=n^{1/2+o(1)}\), the wheel discrepancy tends to zero. The shift \(\theta_v\), which need not be independent of \(U_v\), has absolute value at most one. It may be removed: for each j the difference is bounded by \(\lambda\delta\) times a local supremum of \(|\phi'|\). The mean of the coprimality indicator is at most \((1+O(R/M))\delta\); summing the derivative bounds gives \(O(\delta)\) expected absolute error for \(\lambda\) in compact subsets of \((0,\infty)\). The clock origin therefore disappears from the limiting law.

## 2. A random primorial translate has a Poisson local process

Here \(R=\prod_{3\le p\le y}p\), \(y\to\infty\), and let \(U\) be uniform modulo R. Then the points \(\delta j\) for which \((U+j,R)=1\) converge locally to \(\Pi\). A factorial-moment proof, in the spirit of [Gallagher's mean singular series](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DCE557AC8750333E68426FCEEC11858C/S0025579300016442a.pdf/on_the_distribution_of_primes_in_short_intervals.pdf), is short in this exact model, because CRT gives the tuple probabilities with no prime-tuple hypothesis.

Put \(H=1/\delta\asymp\log y\). For a fixed number m of distinct offsets \(j_i=O(H)\), the joint probability divided by \(\delta^m\) is
\[
 \prod_{3\le p\le y}\frac{1-\nu_p/p}{(1-1/p)^m},
 \qquad \nu_p=|\{j_i\bmod p\}|.
\]
Take \(w=c\log H\) with c small. Above w, the factors with no collision have logarithms \(O_m(p^{-2})\). The collision primes divide the nonzero product of pairwise differences, of size \(H^{O_m(1)}\). There are \(O_m(\log H/\log w)\) such primes above w and each log-factor is \(O_m(1/w)\). Their total contribution, as well as the noncollision sum, is \(o(1)\) uniformly in the tuple. Thus only primes up to w matter for the averaged moments.

The small-prime period is \(L=\prod_{3\le p\le w}p\le H^{1/2}\), by a sufficiently small c and the standard Chebyshev bound. In each interval of length comparable to H, averaging over an offset agrees, up to a relative \(O(L/H)\) in every residue probability, with averaging uniformly modulo L. The normalized small-prime product has average exactly one over independent uniform offset residues, by CRT (or average first over U). Removing equal offsets costs \(o(1)\), since their proportion is \(O_m(1/H)\) and the normalized small-prime product is bounded by \(O_m(w^m)\). This computes all joint factorial moments of counts in finitely many disjoint bounded scaled intervals, yielding independent Poisson counts of intensities equal to their lengths.

For the Gaussian weighting, truncate the scaled interval first. The omitted expectation is bounded by the Gaussian tail integral plus \(o(1)\), because each offset has probability exactly \(\delta\) for uniform U and at most \((1+O(R/M))\delta\) for \(U_v\). The weights on the truncated interval give convergence in distribution by the point-process limit; tail removal completes it. The likelihood ratio has limiting mean 1, and the normalized endpoint law has mean 1 exactly under the uniform low word. Alternatively test the bounded continuous function \(\min(t,1)\), since TV for a mean-one nonnegative likelihood is \(1-\mathbb E\min(t,1)\). This proves the proposed profile.

## 3. The dyadic block boundary does not alter the **unmarked** limit

The marked local-limit proof works for the physical Gaussian across a boundary as follows. The central band has length \(O(\Sigma\log n)=o(x_*)\), and meets at most one boundary. The mean increment integrated on either side has slope \(1/\log x_*\) to leading order. In the estimate for the expected rank the incomplete cycles now cost at most the sum of the two wheel periods divided by \(\log x_*\); both periods are \(n^{o(1)}\). The Poisson-binomial local limit is on the count sum itself and does not require equal retention probabilities on the two sides. Thus one obtains the same pointwise Gaussian approximation on each side, with its own indicator and normalization density, and \(o(1)\) total error after summing over the central band, as in the one-block proof.

In the cited model \(y_k=\log(2^k)\exp[-\sqrt{\log\log(2^k)}]\); \(y_{k+1}-y_k\to0\). Adjacent blocks therefore either keep the same wheel or adjoin one prime \(\ell\to\infty\). In odd coordinates the finer wheel changes only the removal of one residue modulo \(\ell\) in each coarse wheel column, and its probability normalization multiplies by \(\ell/(\ell-1)\). Over any half-line the Gaussian weights of the removed sites have total \(O(\ell^{-1}+Q_{\rm fine}/\Sigma)\): use a complete fine-period average and the bounded total variation of the Gaussian times the half-line indicator to control the incomplete-period and quadrature errors, summing over the removed classes. The normalization change costs \(O(1/\ell)\) as well. Thus replacing the fine side by the coarse wheel has \(o(1)\) total-variation cost before residue projection. The two scales \(\Sigma\delta\) differ by a factor \(1+o(1)\). This removes the interior condition for the **unmarked** result without asserting that the two distinct mark alphabets have a common wrapped-normal limit.

## Shape of the limiting curve

Its Laplace transform is \(\exp[\int_{\mathbb R}(e^{-t\lambda\phi(\lambda u)}-1)\,du]\). Its variance is \(\lambda/(2\sqrt\pi)\). Consequently as \(\lambda\downarrow0\) the profile is \(\sqrt{\lambda}/(2\pi^{3/4})(1+o(1))\): the standardized Poisson integral tends to a normal by expanding its characteristic function, and the bounded second moments give convergence of the first absolute moments. As \(\lambda\to\infty\), writing \(a=\sqrt{2\log(\lambda/\sqrt{2\pi})}\), a point in \([-a/\lambda,a/\lambda]\) alone contributes at least one. This event has probability \(1-e^{-2a/\lambda}\); the Gaussian contribution outside has mean \(O(1/(\lambda a))\). Hence \(1-\mathrm{TV}\sim 2\sqrt{2\log\lambda}/\lambda\). These last limits describe the profile after taking the critical scaling limit; they do not replace the independent proofs for a modulus diverging above or below its critical scale.

The curve is strictly increasing in \(\lambda\). Equivalently write the weighted sum in physical units as \(h^{-1}\sum_{v\in\Pi_h}\phi(v)\) with \(h=1/\lambda\). Thin an intensity-\(h_2\) process independently to intensity \(h_1<h_2\). Given the larger process, the conditional expectation of the normalized smaller sum equals the normalized larger sum, so Jensen for \(|z-1|\) gives monotonicity. It is strict: with positive probability the larger process has enough points in a fixed central interval that retaining all of them gives a normalized smaller sum above one, and its weighted contribution outside that interval is below one on the smaller normalization. The latter positive-probability event follows by requiring a surrounding finite annulus empty and applying Markov to the independent remaining tails. Conditionally one can either retain or discard all the central points with positive probability, proving strict Jensen. The same coupling or the Laplace formula gives continuity at every positive intensity; tails can be truncated uniformly in a compact intensity interval.

**Transfer.** The [marked local limit](https://github.com/eliottcassidy2000/abstract-structures/commit/bcf7dd67ee8c356f52fc2f7387417deba7d868c4), the [squared-discrepancy wheel scale](https://github.com/eliottcassidy2000/abstract-structures/commit/3ab1a72dfc535563e7f5cb378557a229f0c41d56), and the [mixed difference-set counting measure](https://github.com/eliottcassidy2000/math/commit/a700dfb8ab0d96c83394a8f4d6fee93b7e517d07) distinguish different measures on the same observation space. Here forgetting the wheel label creates a random translated sieve, not a smoothed single wheel column.
