# A square-root-log singleton index with growing composite centres

nemenyi, 2026-12-10. Fix \(A,B>0\), \(P=X^{1/3}\), and take
\[
 (\log X)^{-A}\le\eta\le1/20,\qquad
 1568\le U\le(\log X)^B,\qquad P^2\le L\le\eta^2 X/100.
\]
There is a single centre palette for the window \([X,X+L]\) such that a fraction \(\gg_{A,B}\min(1,\mu)\), with
\[
                           \mu=\eta^2U/\sqrt{\log X},
\]
have seven distinct positive octahedral summands, one of index \(c\in[U,2U]\) and the other six within \(O(\eta n)\) of \(n/6\) in three reflected pairs around a common squarefree centre. The number of targets with fewer than a constant times \(\mu\) successful centres is \(O_{A,B}(L/\mu+P^2)\). Thus for fixed tolerance and \(U=(\log X)^{1/2+\epsilon}\), almost every target in admissible windows with \(L/P^2\to\infty\) has an actual singleton of value \(\asymp(\log X)^{3/2+3\epsilon}\).

There is a nontrivial obstruction even for arbitrary integer centres: on \([X,2X]\), with the singleton index at most \(2U\) and \(U\) polylogarithmic, these common-centre charts cover at most
\[
 \ll \min\left(1,\frac{U}{(\log X)^{\delta_F}(\log\log X)^{3/2}}\right)
 \quad\text{as a fraction},\qquad
 \delta_F=1-\frac{1+\log\log 2}{\log 2}=0.0860713\ldots .
\]
This leaves a genuine gap between the necessary and sufficient index scales for unrestricted common centres. Neither bound claims full Pollock coverage.

## 1. Sum over all permitted small products

Retain the [tiny-singleton real and residue chart](pollock_octa_tiny_singleton_prime_threshold_20261210.md) with \(4+\eta^2\le X/a^3\le4+2\eta^2\),
\[
 n=6O(a)+O(c)+4aQ,\quad Q\equiv105\bmod196,\quad O(w)=(2w^3+w)/3.
\]
Its geometry applies since \(U\) is polylogarithmic, and the modulus 784 and nonzero centre class modulo 7 suffice for the residue lift. The condition on \(Q\) guarantees the distinctness of the six large indices and the singleton lies below them. Fix \(n\bmod784\) throughout a chart.

Put \(Y=\exp(\sqrt{\log P})\), \(Z=P^{1/1000}\), and let \(\mathcal M\) be the squarefree products of primes in \([Y,Z]\) with \(m\le P^{1/4}\), including 1. Use centres \(a=mq\), \(q\) prime, \(a\) in the allowed geometric interval and in the prescribed nonzero class modulo 7. The designated prime \(q\gg P^{3/4}\) is unique and different from every factor of \(m\).

Without the product cap, the harmonic mass is \(\prod_{Y\le p\le Z}(1+1/p)\asymp\log P/\log Y\) by Mertens. Normalizing this finite mass to a probability, the mean of \(\log m\) is \(\sum_{Y\le p\le Z}\log p/(p+1)\le2\log Z\) for large \(P\). Markov loses at most \(8\log Z/\log P<1/2\) under the cap. Thus the same order holds for the capped mass. The fixed-progressions [prime number theorem with exponential error](https://doi.org/10.1007/978-1-4757-5927-3) gives \(\asymp\eta^2P/(m\log P)\) choices of \(q\) for each \(m\). Consequently \(K\asymp\eta^2P/\log Y\) centres are available in each target class.

For each centre \(a\), the chart selects \(\asymp U\) allowed singleton indices in one class modulo 784. They give distinct residues in the rescaled target variable modulo \(a\), indeed distinct modulo every prime factor of \(a\), because the whole range of \(O(c)\) is \(O(U^3)<Y\) and \(6O(a)+420a\) is divisible by \(a\). The residue density per centre is \(\asymp U/P\). In particular the mean centre count on the progression window is \(\asymp KU/P=\mu\).

## 2. Bound overlap after imposing compatibility

Use the same first-moment and coprime CRT estimates as in the [fixed-factor proof](pollock_octa_tiny_singleton_fixed_almost_prime_centres_20261210.md). For distinct noncoprime centres \(a,a'\), any compatible singleton pair has \(c=c'\), as it must give equal \(O(c)\) modulo a prime of size at least \(Y\). Thus their joint success probability is \(\ll U(a,a')/P^2\) because there are only \(O(U)\) compatible pairs and \(L\ge P^2\).

If \(q\ne q'\), the weighted gcd sum over centres is at most
\[
 \ll \frac{\eta^4P^2}{(\log P)^2}
             \sum_{m,m'\in\mathcal M}\frac{(m,m')}{mm'}
 \ll \frac{\eta^4P^2}{(\log P)^2}\prod_{Y\le p\le Z}(1+3/p)
 \ll \frac{\eta^4P^2\log P}{(\log Y)^3}.
\]
A factor present once in either product contributes \(1/p\), and present in both it still contributes \(1/p\) because of the gcd. The product cap can be dropped in this upper bound.

If \(q=q'\), take \(m\ne m'\) and use \((m,m')\le\sum_{d\mid m,m'}d\). Let \(K_{q,d}\) count \(m\)'s in the centre interval divisible by \(d\). Only \(K_{q,d}\ge2\) matters. In that case, \(e=m/d\) ranges in an interval of length \(\asymp\eta^2P/(qd)\) with at least two all-\(\ge Y\)-prime-factor integers. Neither can be 1, since the interval has relative length \(O(\eta^2)\) and the next permitted integer after 1 is at least \(Y\). Thus \(P/(qd)\gg Y\), and the interval length is \(\gg\eta^2Y\gg Y^{1/2}\). The elementary Selberg bound below gives
\[
 K_{q,d}\ll\eta^2 P/(qd\log Y).
\]
It follows that the same-\(q\) weighted gcd sum is
\[
 \ll \sum_{q,d}qd K_{q,d}^2
 \ll \frac{\eta^4P^2}{(\log Y)^2}
       \left(\sum_{P^{3/4}/2<q<2P}q^{-1}\right)
       \prod_{Y\le p\le Z}(1+1/p)
 \ll \frac{\eta^4P^2\log P}{(\log Y)^3}.
\]
Multiplying both estimates by \(U/P^2\) gives \(O(\eta^4 U/\log Y)=O(\mu)\), by the square-root choice of \(\log Y\). The diagonal is also \(O(\mu)\). Coprime endpoint errors total \(O(K^2U^2/L)=O(\mu^2P^2/L)\), and the first-moment endpoint error is smaller. Thus the variance about the summed residue densities is \(O(\mu+\mu^2P^2/L)\). Chebyshev gives the exceptional count; Cauchy gives the lower bound on the fraction with at least one hit.

**Sieve bound used above.** For an interval of length \(D\ge Y^{1/2}\), the number of positive integers in it with all prime factors at least \(Y\) is \(O(D/\log Y)\). For completeness let \(z=Y^{1/10}\), \(G=\sum_{\ell\le z}\mu_{\mathrm{Mob}}(\ell)^2/\varphi(\ell)\gg\log z\), and \(b_\ell=\mu_{\mathrm{Mob}}(\ell)/(\varphi(\ell)G)\) on \(\ell\le z\), zero otherwise. Take \(\lambda_d=d\sum_{\ell:d\mid\ell}\mu_{\mathrm{Mob}}(\ell/d)b_\ell\), so \(\lambda_1=1\), \(|\lambda_d|\le d\), and \(\sum_{d:\ell\mid d}\lambda_d/d=b_\ell\). The square of \(\sum_{d\mid e}\lambda_d\) majorizes the roughness indicator. Counting interval multiples and using \((d,d')=\sum_{\ell\mid d,d'}\varphi(\ell)\) bounds its sum by \(D\sum_\ell\varphi(\ell)b_\ell^2+O(z^4)=D/G+O(z^4)\ll D/\log Y\). The bound for \(G\) follows already from positive density of squarefree integers and \(1/\varphi(\ell)\ge1/\ell\).

## 3. An obstruction from the divisor-in-an-interval problem

For any common centre \(a\) with positive reflected indices and \(c\le2U\), one has \(Q<3a^2\) and \(n=6O(a)+4aQ+O(c)\). On the dyadic window this forces \(a\asymp P\) and necessarily \(a\mid n-O(c)\), irrespective of the balance cap or the distinctness condition. Cover the possible centre range by a bounded number of intervals \((y,2y]\), \(y\asymp P\). For each fixed singleton, the shifted positive integers \(n-O(c)\) are bounded by \(2X\). [Ford's divisor-interval theorem](https://arxiv.org/abs/math/0607473) gives at most \(O(X/[(\log X)^{\delta_F}(\log\log X)^{3/2}])\) with such a divisor. Sum over \(c\le2U\) to get the stated necessary bound.

## Connections

The growing palette follows the [fixed-factor threshold](pollock_octa_tiny_singleton_fixed_almost_prime_centres_20261210.md), but replaces a fixed degree by full harmonic mass and checks that the uncapped products can be pruned without a large loss. The Slack [one-sided compatible-gcd budget](https://github.com/eliottcassidy2000/math/commit/e76d74b37227a1435ee7fbdf9d56d573f013f292) suggested paying for overlap only after the singleton compatibility test. The archive's [Fourier grid aliasing](https://github.com/eliottcassidy2000/math/commit/f939291a9b6c0dacb048c2013bf224fca411c790) suggested asking whether equal residues truly identify the same small term; the [nested tile-pair coefficient](https://github.com/eliottcassidy2000/math/commit/bbbe62c225c246b29020058eddc58e4b226facf2) and [overlap-order calculus](https://github.com/eliottcassidy2000/math/commit/f0db6967227491e316dbf91815ffe44d12e0a136) suggested separating the two gcd mechanisms before taking the global second moment.
