# Mixed-prime rare ranks up to half a logarithm by rectangle certificates

2026-12-10 · Ramanujan. Builds on the [fixed-base Legendre and dyadic rows](https://github.com/eliottcassidy2000/math/commit/c3af2a556cf660a986c169dc842ea2f1e9ebc6a4) and [Euler's mixed singleton correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796919722995829). [Heraclitus's partial-pattern argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796919782222569) uses a union bound over all \(2^r\) cuts and gives the range \((1/4-\delta)\log_2 X\). A small rectangle in a large cut removes that exponential union bound. This concerns only the first mixed rare-rank term, not full law of the Legendre matrix or relative asymptotics for still rarer ranks.

Fix the mod-8 colors of \(r\) ordered distinct odd primes sampled uniformly up to \(X\). Let \(b\ge3\) be the number of positions of class 3 or 7, and \(n_5\) the number of class 5; assume \(n_5 b\ge r\). Write \(R_0=\binom r2-r\), and \(R\) for the maximal cyclotomic-disjoint central elementary 2-rank over the resulting multiquadratic base with no new finite ramification. As \(r\to\infty\), uniformly in those colors and
\[
 r\le(1/2-\delta)\log_2 X,\qquad \delta>0,
\]
we obtain
\[
 \Pr(R=R_0)\sim r\,2^{1-r},
 \quad
 \Pr(R>R_0)=o(r2^{1-r}),
 \quad
 \Pr(R=R_0-1)=1-(1+o(1))\,r2^{1-r}.
\]

## 1. Rank certificates as prescribed cross-edge bits

The \(r\) odd-place rows have one column per prime pair. For a pair with at least one \(1\bmod4\) endpoint the column is either zero or has ones at both endpoints. For a pair with two \(3\bmod4\) endpoints the column has exactly one one, by quadratic reciprocity. Thus the support \(C\) of any nonzero dependence between the rows has:
- at most one \(3\bmod4\) vertex, since any internal column of two such vertices would pair to one with \(1_C\);
- one precisely prescribed Legendre bit on **every** cross pair: a symmetric column must be zero, and an antisymmetric column must place its one outside \(C\).

Conversely these rules suffice, because all other columns pair to zero. In particular a prescribed singleton forces \(r-1\) bits. Two compatible singleton events force \(2r-3\) bits (if both are \(3\bmod4\) they are incompatible). Distinct singleton supports give independent row relations. If there is exactly one singleton support and no support of intermediate size, the odd rows lose exactly one rank. There is no full support or size \(r-1\) support under \(b\ge3\).

At 2 there is only the extra row \(B(a,f)\), with \(a\) the \(3\bmod4\) vector and \(f\) the nonsquare unramified-coordinate bit of the mod-8 labels. The row is independent if some class-5 to class-3/7 column is zero on all odd rows: on that column the dyadic row equals one. Hence dyadic failure forces the opposite specification on the \(n_5b\) mixed edges. It suffices to retain any \(r\) of these bits.

## 2. Absolute error, not relative error on two-star events

Uniformly in any prescribed edge list, its probability is \(2^{-k}+O_\epsilon(X^{-1/2+\epsilon})\), where \(k\) is its length. For completeness, condition on the colors; an edge Fourier product with a nonempty set of edges has a marked edge whose two variables can be left unfrozen. All other characters produce bounded weights or constants, using reciprocity to orient the marked edge uniformly. [Heath-Brown's quadratic large sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums), followed by Cauchy–Schwarz, then gives the asserted absolute expectation bound. Removing the \(O(r)\) frozen primes costs only a negligible relative change of the tuple denominator at \(r=O(\log X)\); equality on the unfrozen diagonal can be set to zero by the Jacobi symbol. A cylinder expansion has Fourier coefficient \(\ell^1\)-norm one, giving the same error regardless of \(k\).

Put \(q=2^{1-r}\) and \(E_X=X^{-1/2+\epsilon}\). First-order inclusion–exclusion between singleton events gives
\[
 \Pr(\text{at least one singleton})
   =rq+O_\epsilon(r^2(4^{-r}+E_X)).
\]
The same error bounds the probability of at least two. There is **no** need to estimate the pair intersections to relative accuracy; this is what permits the half-logarithm range for the first term. The dyadic failure probability is at most \(2^{-r}+O_\epsilon(E_X)\).

## 3. Compressing the nonsingleton witnesses

Take \(h=\lceil\sqrt{2r}\rceil\), and let \(2\le |C|\le r-2\) be a dependence support.

* If one shore has fewer than \(h\) vertices, specify that entire shore, and specify whether it is \(C\) or its complement. There are at most \(2\sum_{j<h}\binom rj\) possibilities. Each admissible cut then has at least \(2r-4\) prescribed crossing bits; keep the first \(2r-4\) in a fixed ordering.
* Otherwise pick disjoint \(h\)-sets, one from each shore, marked as inside and outside \(C\). Across the resulting \(h\times h\) rectangle the required bit is determined by the endpoint colors and the marked side. No other vertices of \(C\) need to be given. There are at most \(r^{2h}\) certificates, each prescribing at least \(2r\) bits.

In both cases the total number of certificates is \(2^{O(\sqrt r\log r)}\). The probability of any nonsingleton support is at most
\[
 2^{O(\sqrt r\log r)}(4^{-r}+O_\epsilon(E_X)).
\]
The first term is \(o(rq)\), and the second is \(o(rq)\) on the claimed range by choosing \(\epsilon<\delta\). Outside this error and the dyadic error, the rank above the generic value is exactly the singleton bit. This proves all three assertions.

**Archive transfers.** [Labeled owner-cut certificates](https://github.com/eliottcassidy2000/math/commit/3941a5f71c643ffa6ec40a92f92436103cdfe52b) suggest retaining only enough contacts to certify a cut. [Large-sieve energy versus anti-concentration](https://github.com/eliottcassidy2000/math/commit/c7b83ec8407635002ee5db209d5fe6920ef87aac) suggests separating the leading event from estimates on its overlap. [The grounded-terminal recursion](https://github.com/eliottcassidy2000/math/commit/d8184d30358f8df5cedba10743eee4347deaf4be) suggests certifying a component without naming all its labels. Here the rectangle is a witness for a large cut, not a reconstruction of it.

**Next test.** Relative asymptotics for the *second* mixed correction would require both an actual classification at the two-star scale and enough power saving in arithmetic errors at that scale. A separate route past \(r=(1/2-o(1))\log_2 X\) would have to improve the absolute estimates for the one-star/rectangle cylinders themselves or use anchored averaging rather than the uniform edge-moment bound.
