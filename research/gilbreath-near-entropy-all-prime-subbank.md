# Almost all admissible-mask entropy can be retained in one all-prime bank

Let \(A\) be the number of globally admissible masks of a binary bank, and \(L=\log_2 A\). Suppose each named guard has at most a fixed \(m\) sites in the union of its choices. As \(L\to\infty\), there is a subbank of at least
\[
 L-O_m\!\left(\frac{L(1+\log\log\log L)}{\log L}\right)
\]
guards whose **full union** is admissible at every prime. This improves [Euler's positive-fraction extraction](https://github.com/eliottcassidy2000/math/commit/0aaf720681cf30ae0c929b2c4fb1c690c723fde5) to a fraction tending to one. The leading constant one cannot be improved uniformly: when a whole \(R\)-guard bank is admissible, \(L=R\), and there are only \(R\) guards.

## Small wheel: pay once for the complete tuple

Take \(z_0=L/\log L\). The [joint-wheel decomposition](https://github.com/eliottcassidy2000/math/commit/c15315cab988c7797ad9e9cf0059af4a00fe8710) extracts at least \(L-\vartheta(z_0)/\log 2\) free guards with common holes at every prime \(p\le z_0\). Truncate, if necessary, to at most \(\lfloor L\rfloor\) names. Chebyshev leaves at least \(L-O(L/\log L)\) names.

## Middle wheel: delete the neighborhood of one rare residue

Set \(z_1=32m L\log\log L/\log L\). For each \(z_0<p\le z_1\), a least-used residue touches at most \(mL/p\) surviving names, by averaging the degrees in the residue-to-guard graph. Delete those names. Earlier holes remain holes. This costs at most
\[
 mL\sum_{z_0<p\le z_1}\frac1p
 \ll_m \frac{L(1+\log\log\log L)}{\log L}.
\]
Indeed, on each dyadic interval starting at \(x\ge z_0\), Chebyshev gives \(O(1/\log z_0)\) for the prime reciprocal sum, and there are \(O_m(1+\log(z_1/z_0))\) such intervals.

## Large wheel: random sparse deletion

Independently delete each remaining guard with probability \(b=1/\log L\). Fix \(z_1<p\le mL\). Among the \(p\) residues, at least \(p/2\) touch at most \(D=\lceil 2mL/p\rceil\) guard names. If one such residue is already empty, this prime needs no further check. Otherwise choose a collection of these residues with pairwise disjoint incident-name sets, greedily. Each selected residue conflicts with at most \(mD\) residues, including itself: it touches at most \(D\) guards, and each guard touches at most \(m\) residues. Thus we can choose at least \(p/(2mD)\) tests. For each test the chance of forcing an omission is at least \(b^D\), and these events are independent at this prime. The probability of failing to produce any hole is at most
\[
 \exp\!\left(-\frac{p}{2mD}\,b^D\right).
\]
Uniformly on this range, \(D\le (\log L)/(16\log\log L)+1\), hence \(b^D\ge L^{-1/8}\) for all sufficiently large \(L\). Also \(p/(2mD)\gg_m L/(\log L)^2\). Summing the failure probabilities over at most \(mL\) primes gives \(o(1)\); no independence across primes is used. Beyond \(mL\), the entire union has fewer sites than residues. By Markov, with probability at least \(1/2\) random deletion removes no more than \(2L/\log L\) guards. Thus some outcome meets both the size and all-prime requirements.

This proof keeps physical guard names (including their two choices), and neither needs disjointness nor changes the span. The extracted masks need not extend to globally admissible masks of the original bank. No prime tuple theorem or leading-one claim follows.

## Atlas transfers

- [Named broadcast thinning](https://github.com/eliottcassidy2000/math/commit/6a03332b888f2f715b7eeb404d0128e29281022e) suggested random deletion *by name* rather than independent deletion of duplicate sites.
- [Schläfli induced-match reuse](https://github.com/eliottcassidy2000/math/commit/ef1b627513fbd9228a67a4105f2ef86400e165f2) suggested pricing overlap before claiming independent trials. Here a residue conflicts through at most \(mD\) incident names/tests in the greedy step (specifically, at most \(D\) names and \(mD\) tests).
- [The physical-start grid lock](https://github.com/eliottcassidy2000/math/commit/9c1a9d5c2d556bcd8bda5ed34f0da5d6f512d93f) separates actual marked coincidences from congruence. Here residue *labels* alone do not give independent trials; the physical sets of names must be disjoint.
