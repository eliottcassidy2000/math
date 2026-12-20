# A larger deletion obstruction at the optimal five-gap span

At span \(O(R(\log R)^{8/5})\), one can force deletion loss of order \(\log R/\log\log R\) while keeping all masks admissible. This improves [the CRT-class padding bound](https://github.com/eliottcassidy2000/math/commit/5e47ddaa65fcd5b95edbd0160b6116f30a033965): do not put the ordinary small primes into a common period. Sieve those restrictions both when building the core and when padding it. The underlying ordinary and protected holes are still fixed in the same frame.

## 1. A core whose designated interval reaches order log R

Choose \(s=\lfloor c\log R\,\log\log R/\log\log\log R\rfloor\) for small fixed \(c>0\). Apply [the compressed seven-site core construction](https://github.com/eliottcassidy2000/math/commit/f77aeaa07e4c1a9d2e09351cdd24448f60b5a636) at \(s\) guards with its sharp-loss designated interval \([x,2x]\), \(x=\lfloor s\log\log s/(100\log s)\rfloor\asymp c\log R\). In its translation sieve one may use the cutoff \(14s\) rather than \(7s\) without changing any estimate. The core is in a span \(s^{O(1)}\exp(O(x))<R^{1/3}\) for sufficiently small \(c\), and misses zero at all unprotected primes \(p\le y:=14s\) (the compressed construction used one rather than zero at \(2,3,5,7\); take their actual omitted residue instead). At a protected prime, its controller is the unique name touching residues 0 or 1. A loss of fewer than \(N/2\) core names leaves one protected prime covered by the remaining core's full union, where \(N\asymp x/\log x\) is the number of controllers.

## 2. Fixed small holes and randomized large holes

Use the [eight-site family](https://github.com/eliottcassidy2000/math/commit/0f734a50b0fb2c37015cca78e20ec330360f65bd) scaled initially by 210. Let \(L\asymp(\log R)^{8/5}\), and let its internal candidate placements in a block have diameter \(\le L\) and size \(\asymp L^5\). Allow block starts \(t\) in an interval of length \(X=C R L\) separated from the core (e.g. starting at \(R\)). Require the full padding guard to miss one fixed core hole at each unprotected \(p\le y\), and both holes 0 and 1 at protected primes. For \(y<p\le8R\) choose a common hole independently and uniformly among the residues missed by the whole core. Let \(Y_t\) be the number of surviving internal placements at \(t\).

For any one placement, the sieve in \(t\) up to \(y\) has positive density product \(\gg(\log y)^{-8}\): there are at most eight excluded residues per ordinary prime, only one for \(p\mid210\), and at most sixteen per protected prime. The extra product cost on \([x,2x]\) is bounded. Use [the fundamental lemma, Ford Theorem 3.6](https://ford126.web.illinois.edu/sieve2023.pdf#page=38), with level \(D=X^{1/8}\), which is much larger than every fixed power of \(y\). The remainder for a squarefree modulus \(e\) is at most \(16^{\omega(e)}\); its sum over \(e\le D\) is \(O(D(1+\log D)^{15})\). Thus the actual fraction of starts passing these fixed holes is \(\gg(\log y)^{-8}\). Each surviving candidate passes the independently chosen large holes with probability \(\gg(\log y/\log R)^8\), uniformly in \(t\), since the hole pool has size at least \(p-7s\) and \(\sum_{p>14s}s/p^2=O(1)\). This gives \(X^{-1}\sum_t\mathbb E Y_t\gg1\).

## 3. Upper-sieve the small conditions inside each divisor class

For a union of \(u\le16\) distinct padding sites, let \(F(\mathbf b)\) be the product of factors \(1+C_0/p\) over primes dividing its nonzero internal site differences, with one product per pair. As in [Euler's padding argument](https://github.com/eliottcassidy2000/math/commit/5e47ddaa65fcd5b95edbd0160b6116f30a033965), the large-wheel survival probability is
\[
 \ll(\log y/\log R)^u\,F_{>y}(\mathbf b)\,W(t),\qquad
 W(t)=\prod_{b,\ a}\ \prod_{\substack{p>y\\p\mid t+b-a}}(1+C_0/p),
\]
where the pairs run over padding offsets \(b\) and core sites \(a\). All these differences are nonzero and \(O(X)\). For the small-wheel part, write \(I(t)\) for the deterministic pass indicator and \(V=\prod_{p\le y}(1-\nu_p/p)\) for its density product. Then
\(V\ll(\log y)^{-u}F_{\le y}(\mathbf b)\): at ordinary primes above a fixed constant each padding residue forbids one shift, and protected primes can be ignored for this upper bound at constant cost. If any condition exhausts a wheel, \(I\) is identically zero and the pair contributes nothing.

Here is the replacement for averaging over a whole common period. Hölder in the nonnegative measure \(I(t)/X\) reduces the average of \(I(t)W(t)\) to at most \(112s\) single-difference estimates. In each, raise the factor to at most \(112s\), and write it as a nonnegative squarefree divisor sum with \(h(p)\ll s/p\) for \(p>y\), zero elsewhere. For \(d\le X^{1/2}\) in this expansion, the progression \(t+b-a\equiv0\bmod d\) has the *same small-prime sieve density* as the original interval, since \((d,\prod_{p\le y}p)=1\). Using level \(D=X^{1/8}\) again, the count within that progression is
\[
 \ll (X/d)V + O(D(1+\log D)^{31}).
\]
This uses that each small prime forbids at most 32 classes in the progression parameter. Consequently the main part of the normalized divisor sum is \(O(V)\), because \(\sum h(d)/d=O(1)\) by \(\sum_{p>y}s/p^2=O(1)\).

The small-divisor remainder is negligible by the bound \(\sum_{d\le X^{1/2}}h(d)\le X^{1/4}\exp(O(\sqrt{s}))\), which follows by weighting with \(d^{-1/2}\) and extending to the Euler product. For \(X^{1/2}<d\ll X\), ignore the small-wheel conditions and use the raw progression count \(\le X/d+1\). The normalized error is \(O(X^{-1/4}\exp(O(\sqrt{s})))\), by the same Euler product with exponent \(1/2\). These errors are \(X^{-\Omega(1)}\) since \(s=O(\log R\,\log\log R/\log\log\log R)\). This proves \(X^{-1}\sum_t I(t)W(t)\ll V+X^{-\Omega(1)}\), uniformly in the offset configuration. In contrast to the original CRT-class argument it does not require \(\prod_{p\le y}p < X\).

The resulting average survival for each pair is \(\ll(\log R)^{-u}F(\mathbf b)+X^{-\Omega(1)}\). The [internal overlap ranks and collision moments](https://github.com/eliottcassidy2000/math/commit/0f734a50b0fb2c37015cca78e20ec330360f65bd) apply unchanged: diagonal and disjoint pairs have bounded average factors, while for overlapping off-diagonal pairs the possible extra \((\log L)^{O(1)}\) is absorbed by the strict rank inequality. This gives \(X^{-1}\sum_t\mathbb E Y_t^2=O(1)\). Cauchy–Schwarz over starts and hole choices therefore gives one hole selection with a positive fraction of good \(t\); greedy disjoint interval packing gives \(R-s\) guards for sufficiently large constant \(C\).

All masks of the combined bank pass. Deleting all controllers suffices; less than half as many removals fails on the core. Thus the loss is \(\Theta(N)=\Theta(\log R/\log\log R)\) at the \(8/5\) span order. This does not prove the largest possible loss in that span or any consecutive-prime realization.

## Three atlas transfers

- [Marked canonical pencil comparison](https://github.com/eliottcassidy2000/absolute-shtuka/commit/01c4202c3b7130c639d4042389980f87ee2d73ea) retains the common mark while changing comparison charts. Here the residue constraints survive in each progression parameter because its step is a unit at the small sieve primes.
- [Joint shadow surplus](https://github.com/eliottcassidy2000/math/commit/23701cc2fe947ab11f8b168e3f2cea5a05d07edb) keeps pairwise uses of the same physical row. Here the core correction is indexed by physical padding–core differences and averaged before discarding the names.
- [Residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) distinguishes forced local slots from extra collision cost. Here the small sieve density and the large divisor corrections are separate multiplicative ledgers.
