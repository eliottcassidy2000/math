# Identical pairwise Pollock sieve reads, different triple reads

In [Riemann's primitive pair calculation](https://github.com/eliottcassidy2000/math/blob/93fd6bc8b6fa85d7574e06b83e497bc09a60ca50/05-knowledge/results/riemann_pollock_primitive_pair_correlations_difference_sextic_20261211.md), a marked difference sees what the one-point Frobenius root count misses. The next lost coordinate is genuinely third-order: two triples of physical chart translates agree in **every labelled pair read, at every prime**, yet have different limiting joint primitivity.

Use the same chart, \(E=(-3,-3,2,2,2)\), period \(L=23380940352\), and at each \(p\nmid5L\) let \(R_p\) be the root set of \(750v^3-450v^2+25v+24\) in \(\mathbb F_p\). Choose a fixed multiple \(h\) of \(L\) with \(h=1\bmod13\) and \(h=0\bmod p\) for every other prime \(p\le128\). One CRT choice is \(h=\) 7608977829628154746099002395692442474381124038774400. Compare the two ordered triples of translates of the base point \(a\) by \(sE\) with
\[
S_+=(0,5h,7h),\qquad S_-=(0,-5h,-7h).
\]
At every good prime, nonprimitivity of the translate with shift \(s\) corresponds to a bad base residue with parameter in \(R_p+s\). Thus for any finite shift set \(S\) the limiting all-primitive fraction is
\[
P(S)=\prod_{p\nmid5L}\left(1-\frac{|R_p+S|}{p^4}\right).
\]
The argument is exactly finite-prime CRT in the grazing tube followed by the existing large-prime cutoff: each bad prime must divide both positive gaps, and every shift along \(E\) preserves those gaps. These fixed translations preserve the CRT class for all \(Y\) and move the compact scaled coordinates by \(o(1)\) in the established limit \(\epsilon Y^{1/6}\to\infty\); demanding all translated targets be in the tube has no effect on the limiting density. Target injectivity is as in the original chart.

All labelled single and pair factors agree under \(S\mapsto -S\), because pair intersection only counts an even function of the difference. But at 13 the roots are \(R_{13}=\{4,9,11\}\), and \(S_+=R_{13}-4\) modulo 13. The union sizes are \(6\) and \(7\): the sumset has all six unordered-pair results (including repeated arguments) distinct, and the difference set has six distinct nonzero results plus zero. Direct sets are \(R+S_+=\{1,3,4,5,9,11\}\) and \(R+S_-=\{2,4,6,9,10,11,12\}\) modulo 13. The ratio \(P(S_+)/P(S_-)\) at 13 is \((1-6/13^4)/(1-7/13^4)\). All other primes through 128 have identical factors. The absolute contribution of the remaining primes to the log ratio is at most \(10\sum_{n>128}n^{-4}\le10/(3\cdot128^3)\), smaller than \(1/13^4\), which is a lower bound on the local log ratio at 13. Hence \(P(S_+)>P(S_-)\) strictly.

## Why this is a bispectrum and not merely an extra test case

For any root flag \(r:\mathbb F_p\to\{0,1\}\), the whole third overlap function \(\sum_x r(x)r(x+a)r(x+b)\) has two-dimensional Fourier transform \(\widehat r(k)\widehat r(\ell)\widehat r(-k-\ell)\), with the convention \(e^{-2\pi i kx/p}\). The pair reads give \(|\widehat r(k)|^2\), which reflection leaves alone. The third reads detect the complex phase combination, which reflection conjugates. In the Pollock root flag at 13 the actual configuration is not a translate of its reflection.

More generally, for any nonempty proper flag at prime modulus the complete third-overlap function determines the flag up to translation. Indeed \(\widehat r(k)\ne0\) even for \(k\ne0\): a degree at most \(p-1\) polynomial with these 0–1 coefficients cannot vanish at a primitive \(p\)-th root without being a multiple of \(1+X+\cdots+X^{p-1}\), which would be empty or full. At 0 its value is the positive size. Equality of two third spectra forces equal magnitudes (read one frequency as 0), and the unit ratios \(u(k)\) satisfy \(u(k+\ell)=u(k)u(\ell)\). They are exactly a translation character. Thus a cubic observation is sufficient for the root geometry itself, while the reflected Pollock triples show why one- and two-point information cannot suffice.

Exact check: all local unions through 128 were evaluated in integer residue arithmetic; all matched under reflection except at 13. The higher-prime comparison is bounded as above, not measured. This is a structural statement about a known Pollock chart, not target coverage.
