# Thin outer clocks for clustered Erdős–Straus witnesses

[Euler's marked multiplicity law](https://github.com/eliottcassidy2000/abstract-structures/commit/6bb6890addfebb9819dd2385249ce8f5bab79a4e) puts the outer \(k\)-witness rows at \(T^{k/(k-1)}\) when witnesses may lie anywhere in the auxiliary band of log–log width \(T\). Here require the \(k\) witnesses to be **close to one another**. The clock moves linearly with their allowed log–log span, even when the row usually has many other witnesses. It can move from the sparse region into or below the Gaussian saturation band.

## Statement

Use the same prime sampling, residual range \(m\equiv3\bmod4,\ 1<m\le M=(\log X)^A\), auxiliary band \((Y,Z]\), three targets, and Euler-product totient ratio \(V\) as in the [outer overlap law](https://github.com/eliottcassidy2000/math/commit/6b54811a96467a7be587cb1b56db547688cecfe5). Write \(T=\log\log Z-\log\log Y\). Fix \(k\ge2\). Choose any positive width \(w=w(X)\) such that \(w/T\to0\) and
\[
U=T^{1/(k-1)}w\longrightarrow\infty .
\]
A cluster is a set of \(k\) **distinct** physical witness primes for one row whose log–log coordinates have range at most \(w\). For a prime that could carry more than one label, use any fixed priority. Do not exclude a row merely because there are other witness primes *outside* the cluster.

For a nonnegative label multiplicity pattern \(a=(a_0,a_+,a_-)\) of sum \(k\), put a point at \(m/U\) if there is a cluster with that pattern. On positive compact location intervals these processes converge jointly to independent Poisson processes of intensity
\[
\frac{k\,\mathbb E V^k}{4\,a_0!a_+!a_-!}\,z^{-k}dz .
\]
With probability tending to one there is at most one such cluster (of any pattern) per row on those intervals. The totient mark \(m/\phi(m)\) has the \(V^k\)-weighted law. The earliest log–log position normalized to the whole auxiliary band is uniform on \([0,1]\); the \(k-1\) subsequent positions relative to the earliest one and divided by \(w\) are the order statistics of independent uniforms on \([0,1]\). Independently, the ordered label word is uniform among words of multiplicities \(a\). The sum over patterns gives coefficient \(3^k\,\mathbb EV^k/[4(k-1)!]\). Integrating the location intensity from \(z\) to infinity gives the corresponding Fréchet exponent by multiplication by \(z^{1-k}/(k-1)\); define the last residual to be zero if there is none.

In particular \(k=2\) has a saturation-sized outer clock when the absolute log–log width \(w\) is a fixed constant, and \(k=3\) has a saturation-sized clock when \(w\asymp\sqrt T\). Outside those respective windows the usual unconstrained scales \(T^2\) and \(T^{3/2}\) answer a different question. The marked clusters concern single-auxiliary-prime certificates, not a product sieve or an all-prime theorem.

## Tube volume with moving microscopic bins

At a fixed row, order log–log coordinates \(s_1<\cdots<s_k\) measured from the start of the auxiliary band. The tube \(s_k-s_1\le w\) has volume
\[
(T+O(w))\frac{w^{k-1}}{(k-1)!}.
\]
For an assigned ordered label word its reciprocal-prime mass is this volume divided by \(\phi(m)^k\) to relative \(o(1)\). The same statement on rectangles for the earliest position and the ordered offsets gives the claimed mark distribution. To justify this on a shrinking window, approximate the tube and mark restrictions from both sides by a grid of mesh \(w/J\) in log–log coordinates, for fixed large \(J\). There are only polynomially many grid bins in \(T\), since \(U\to\infty\); the source's uniform Siegel–Walfisz estimate on differences of endpoints supplies inverse-log-power errors of arbitrary fixed order for each bin. The relative volume discrepancy tends to zero as \(J\to\infty\), including the boundary at \(T\) since \(w/T\to0\). Repeated prime indices in the Riemann products are negligible: each prime contributes at most \(1/Y\), whereas all relevant widths and row moduli in this calculation are bounded by fixed powers of \(T\) and \(\log X\). There are \(k!/\prod_i a_i!\) ordered label words.

The scaling identity is \(Tw^{k-1}=U^{k-1}\). Summing the per-row mass on \(m\asymp U\) with \(m\equiv3\bmod4\) and using the earlier CRT averaging with the \(k\)-th totient moment gives the stated intensity. Uniform integrability follows from the bounded average of the \((k+1)\)-st power of \(m/\phi(m)\) (the Euler-product divisor expansion).

## Why overlaps of clusters, even on saturated rows, cost \(o(1)\)

Use the same synthetic disjoint target classes as in the [two-scale law](https://github.com/eliottcassidy2000/math/commit/b3c6a0ff61372b47ca814e1b7c512d64a77c6657). At a row where the actual targets coincide, take the union of the original and synthetic classes. For a cluster to change there must be a root \(p^2=1\bmod m\) and still \(k\) distinct prime witnesses (a multiply labeled prime does not count twice). The expected number of affected clusters above \(aU\) is bounded by
\[
O\!\left(Tw^{k-1}\sum_{m>aU}2^{\omega(m)}/\phi(m)^{k+1}\right)+o(1)
=O(U^{-1+o(1)})+o(1).
\]
This counts affected **clusters**, not merely affected rows; it remains valid when \(U\) is smaller than \(T\).

For fixed factorial moment order, group several selected clusters on the same row into components by shared physical primes. Suppose there are \(b\) components, with \(h_1,\ldots,h_b\) distinct primes, and \(H=\sum h_i\). All primes in one component lie in a log–log interval of length at most a fixed multiple of \(w\) because its clusters are chained by shared primes. Summed over that row, the reciprocal-prime volume is bounded by
\[
O\!\left(T^b w^{H-b}\sum_{m>aU}\phi(m)^{-H}\right)
=O\!\left(U^{1-b}(w/U)^{H-bk}\right).
\]
The constants depend only on \(k\) and the moment order. The totient moment tail \(\sum_{m>H_0}\phi(m)^{-r}\ll_r H_0^{1-r}\) follows from the same bounded-average divisor expansion. If at least two different selected clusters occupy the row, then either \(b\ge2\) or \(H\ge k+1\) with \(b=1\). Thus the whole contribution tends to zero: \(U\to\infty\) and \(w/U=T^{-1/(k-1)}\). This also shows why there is no need to demand the absence of unrelated witnesses in the rest of the auxiliary band.

For clusters on distinct rows, a witness prime cannot repeat because \(q>M\) and it would have to assign two different residues \(-m\bmod q\) to \(p\). Their independent-model joint contributions factor. Transfer of fixed factorial moments uses the same CRT proof as the [earlier outer law](https://github.com/eliottcassidy2000/math/commit/6b54811a96467a7be587cb1b56db547688cecfe5): only boundedly many physical primes and small row moduli occur in a term, including in the repeated-row bound; moving bins are just deterministic restrictions on those choices. The available reciprocal-log-power precision absorbs their polynomial-in-\(T\) bin counts and the fixed polylogarithmic row multiplicity. Joint factorial moments therefore converge to the independent Poisson products. Above \(DU\) the first-moment bound for the tube gives \(O(D^{1-k})+o(1)\), proving the largest-residual laws as well.

**Archive draws.** [Finite-field contact cluster bounds](https://github.com/eliottcassidy2000/math/commit/d1e48ad10b0de841faa71d727fe16662ab0b3377) motivate accounting by connected cluster support rather than number of attempted witnesses. [Shrinking Pollock windows](https://github.com/eliottcassidy2000/math/commit/c6e41c655a4983535b90e9a5c4e0624e72fceb92) separate a fixed window statement from a shrinking one. [Primitive squarefree shift layers](https://github.com/eliottcassidy2000/math/commit/73f66e160bc93af05bd1ea77d22e7061e2602a50) distinguish first occurrence from the redundant later readings; here the earliest witness anchors the cluster and its other times form a local offset shape.
