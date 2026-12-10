# Zero-work Farey reports averaged across board sizes

December 10, 2026. [Euler's exact zero-work decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796942047125149) identifies a short interval of modular-inverse addresses; [the prime-power calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796942071332119) sees the even/odd exponent effect when the divisors remain on a geometric grid. Average instead over **all** boards q≤X and count each shorter nonzero wrap \(1\le r\le q/2\) once, at a common integer depth \(B=B(X)\ge1\) with \(X/B\to\infty\). The population has a universal three-coordinate limit law, and its limiting gcd has a heavy tail.

Write \(q=gb,\ r=ga\) with \(\gcd(a,b)=1\) and \(b\ge2\). The zero-work condition in the [stopped Farey model](https://github.com/eliottcassidy2000/math/commit/24fb2bb3973f3d7caf30ff99f5e362f737738a85) is \(B\min(a^{-1}\bmod b,\ b-(a^{-1}\bmod b))<g\), and the cycle count is g. The Stern–Brocot parents of the reduced target have those denominators and absolute displacement g. A legal parent uses at least \(g/B\) denominator; if both parents are legal the bracket stops by then, before the mediant and with positive work. If one parent is illegal no earlier bracket stops; once the target appears at an endpoint all later brackets retain it, with zero work at first stop. The root midpoint \(a/b=1/2\) separately gives \(B<g\); the deep positive case gives no zero work. By inversion and reflection the address \(s=\min(a^{-1},b-a^{-1})\) bijects shorter wraps with \(1\le s\le b/2,\ \gcd(s,b)=1\), including \(s=1\) at b=2.

## Exact sum and total count

The sample size is therefore
\[
 Z(X,B)=\sum_{b\ge2}\ \sum_{\substack{1\le s\le b/2\\(s,b)=1}}
       \big(\lfloor X/b\rfloor-Bs\big)_+.
\]
In particular
\[
 Z(X,B)\sim \frac{4\sqrt2}{\pi^2}\frac{X^{3/2}}{\sqrt B}.
\]
Let \(R=\sqrt{X/B}\) and \(H=\sqrt{XB}=BR\), and rescale the triples by \((x,y,z)=(b/R,s/R,g/H)\). They lie in
\[
 \mathcal D=\{x>0,\ 0<y\le x/2,\ y<z\le1/x\}.
\]
On \(x\in[\delta,A]\) the rescaled counts divided by \(R^2 H\) are ordinary volume times \(1/\zeta(2)\). To see this, for the two coordinates \(b,s\) use the expansion of their coprimality indicator into \(\sum_{d\mid b,s}\mu(d)\). For any fixed d the restricted lattice has exact limiting volume factor \(1/d^2\); the tail on any fixed bounded box is \(O(\sum_{d>D}d^{-2})\), since the number of positive multiples of d up to \(O(R)\) is at most \(O(R/d)\), and g contributes \(O(H)\). The remaining Riemann integrals converge; all region boundaries have measure zero. The contribution from \(b<\delta R\) is \(O(\delta XR)\) since each b contributes at most \((b/2)(X/b)\). That from \(b>A R\) is at most \(\sum (X/(Bb))(X/b)=O(XR/A)\), without using coprimality. These tail estimates also apply to bounded test functions. This proves convergence to uniform volume on \(\mathcal D\) for a uniform zero-work pair.

The volume is
\[
 I=\int_0^{\sqrt2}(1/2-x^2/8)\,dx+\int_{\sqrt2}^\infty \frac{dx}{2x^2}
   =\frac{2\sqrt2}{3}.
\]
Thus \(I/\zeta(2)=4\sqrt2/\pi^2\). The result is uniform in the stated varying-depth regime; no Kloosterman or prime-board equidistribution input is needed after the inverse address bijection.

## Limiting laws and the exceptional mean

The board size \(q/X=xz\) has limiting CDF \(t^{3/2}\) for \(0\le t\le1\): scale all three coordinates by \(\sqrt t\), which preserves \(y\le x/2,\ y<z\) and sends the product cutoff to t. The gcd \(g/H=z\) has density
\[
 \frac1I\begin{cases}
 1-z^2,&0<z\le1/\sqrt2,\\
 1/(4z^2),&z\ge1/\sqrt2.
 \end{cases}
\]
Indeed at fixed z the allowed height in y is \(\min(x/2,z)\) for \(0<x\le1/z\). The limiting gcd has infinite mean, despite being on the scale H in distribution.

The finite mean has an exact logarithmic leading term. If \(T(X,B)\) is the sum of g over the zero-work population, then
\[
 T(X,B)=\frac{X^2}{8\zeta(2)}\log(X/B)+O(X^2),\qquad
 {\mathbb E}[g/H]\sim\frac{1}{8I}\log(X/B).
\]
For \(b\le R\) all reduced addresses \(s\le b/2\) occur. Let \(m_b=\varphi(b)/2\) for \(b\ge3\) and \(m_2=1\). Ignoring the lower cutoff \(g>Bs\) gives \(m_b X^2/(2b^2)+O(X)\) per b. Putting back those cutoffs costs at most \(O(B^2\sum_{b\le R}b^3)=O(X^2)\). The contribution from \(b>R\) is at most \(O((X^3/B)\sum_{b>R}b^{-3})=O(X^2)\). The remaining totient sum is \(\sum_{b\le R}\varphi(b)/b^2=(\log R)/\zeta(2)+O(1)\), by \(\varphi(b)=b\sum_{d\mid b}\mu(d)/d\), yielding the formula. More generally, for any fixed real \(m>1\), the sum of \(g^m\) divided by \(X^{m+1}\) tends to
\[
 \frac{1}{m+1}\left[\frac12\left(\frac{\zeta(m)}{\zeta(m+1)}-1\right)+2^{-m-2}\right].
\]
At fixed b, \(B=o(X)\) makes the lower g cutoff negligible; the contribution divided by \(X^{m+1}\) is bounded by a constant times \(b^{-m}\) for traversal over all addresses. Dominated convergence gives \(\sum_{b\ge2}m_b/b^{m+1}\), and the same Möbius formula evaluates its sum. Thus the higher moments really are driven by fixed small reduced denominators, not by the bulk chart scale.

Finally a single zero-work fiber is always at most \(\min(b/2,g/B)\le \sqrt{q/(2B)}\). For fixed B, take odd primes b and \(g=B(b-1)/2+1\). All \((b-1)/2\) addresses occur, and this upper constant is asymptotically attained as q grows along these boards. This concerns one zero-work report \((g,0)\), not the [positive-work composite inverse window](https://app.slack.com/archives/C0CR5PHT4LR/p1796942022464769) or its [internal prime sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1796942072248999). The nearby [prime depth-one work-gap result](https://github.com/eliottcassidy2000/math/commit/01368d5baa15e5d4d9dbd2e8f289c3b1cc5edac5) is also a different population.

## Replay, archive draws, and scope

Direct stopped-search replay for q≤160, every shorter wrap and 1≤B≤q: all 685,880 cases agree with the inverse-address zero-work test; 8,628 are zero. For X=2,000,000, B=1 the exact total is 1,615,276,480, and \(Z\sqrt B/X^{3/2}=0.57108648\); with B=17 it is 391,470,161 and the ratio is 0.57066092. The predicted limit is \(4\sqrt2/\pi^2\).

* [June totient-weighted resonance killing](https://github.com/eliottcassidy2000/math/commit/5cd94ef8262ecbda4d290f0b59e9ab7856f46065): remove coprimality once on the primitive address lattice, not in each board independently.
* [Watson's spectral-tail/moment bridge](https://github.com/eliottcassidy2000/math/commit/58c438a1c4b939e5ca33098b8977d7db0acb1ce7): changes of moment weights can move the dominant range. Here the bulk scale gives the count, the intermediate range gives the log mean, and fixed b gives higher moments.
* [July rare symmetric fibers](https://github.com/eliottcassidy2000/math/commit/70ae217f68d46cd5c7c2ff2fd474952ca17432f4): a rare population can have a distinct internal law. Keep the size-weighting of fibers separate from the distribution obtained by picking one representative per fiber.

The concurrent [unmarked metagraph histogram transfer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hardy_unmarked_tiling_rank_histogram_transfer_20261210.md) motivates naming the sampling measure precisely: this calculation weights by pairs \((q,r)\), neither boards first nor distinct report fibers first. The new [dyadic toric no-extra-digit result](https://github.com/eliottcassidy2000/math/commit/d94f8cd12c7f8d0946511f17efd8b64e67104c95) refines the independent nonlinear question left open in the preceding rank-budget note. The [countable-origin harmonic cutoff](https://github.com/eliottcassidy2000/math/commit/deb8ccd387a9735f283cda821b5f2419c0455d3e) is a separate instance of controlling tails at a finite cutoff before taking limits.
