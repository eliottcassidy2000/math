# Prime-restricted mean of the upper-wheel divisor ledger

[Euler's divisor census](https://github.com/eliottcassidy2000/math/blob/7d9a065871729e6a1bbc0d1252147370ab5c250d/research/euler-gilbreath-upper-wheel-divisor-mean.md) gives the mean over all formal selector counts. Restricting to actual prime wheel moduli changes each surviving offset by a Titchmarsh factor.

Fix \(e\ge0,\ j\in\{1,2\}\), and let \(p=3(r-e)+j\) run over prime values; ignore finitely many small wheels where the remainder law's upper-strip hypotheses are not yet met. Define \(S_{e,j}\) to be \(0\le s\le2e\) with \(s\equiv e+j-1\bmod2\), and set \(a_s=3(s-e)+j\). Then the mean of the number \(B_e(r)\) of bad folded displacements (including zero), over these primes at most \(X\), equals
\[
 C_6\left(\sum_{s\in S_{e,j}}\prod_{\ell\mid |a_s|}
   \left(1-\frac{\ell}{\ell^2-\ell+1}\right)\right)\log X
 +O_e(\log\log X),\qquad
 C_6=\prod_{\ell>3}\left(1+\frac1{\ell(\ell-1)}\right).
\]
An empty sum gives only \(O_e(1)\). For example at \(e=1\) the two factors multiplying \(C_6\log X\) are \(1\) and \(37/21\), since the shifts are \(1\) in the first lane and \(-1,5\) in the second.

## Proof

For \(p>3\) its oddness gives \(r\equiv e+j-1\bmod2\). The sieve ledger is thus a bounded periodic correction plus one term \(\tau((p-a_s)/6)\) per \(s\in S_{e,j}\). The nonzero shift \(a=a_s\) is a unit modulo 6, and the prime lane is exactly \(p\equiv a\bmod6\).

Here is the needed fixed-shift divisor mean. By the divisor hyperbola identity, the sum over \(p\le X\) of \(\tau((p-a)/6)\) on that prime lane is twice the count of \(d\mid(p-a)/6\) with \(d\le\sqrt{(p-a)/6}\), minus \(O(\sqrt X)\) central squares. An exceptional common prime factor of \(6d,a\) forces \(p\mid a\), a finite contribution. Cut at \(D=\sqrt X/(\log X)^M\) for a fixed sufficiently large \(M\). For \(d\le D\), allowing \(p<a+6d^2\) in the progression adds only \(O_a(D^2+1)\) candidates by the trivial integer count. The [Bombieri–Vinogradov plus Brun–Titchmarsh method](https://www.csun.edu/~sungjin/TitchmarshDivisorProblem.pdf) now applies with moduli \(6d\): below \(D\) the main term is
\(2\operatorname{Li}(X)\sum_{d\le D,(d,a)=1}1/\varphi(6d)\), with aggregate error \(O(X/\log X)\). For \(D<d\le O(\sqrt X)\), Brun–Titchmarsh and the reciprocal-totient sum below give an error \(O_a(X\log\log X/\log X)\).

The reciprocal-totient sum is
\[
 \sum_{\substack{d\le Y\\(d,a)=1}}\frac1{\varphi(6d)}
 =\frac{\log Y}{2}
 \prod_{\ell\mid a}(1-1/\ell)
 \prod_{\ell\nmid 6a}\left(1+\frac1{\ell(\ell-1)}\right)+O_a(1).
\]
Indeed \(\varphi(6d)=2d\prod_{\ell\mid d,\ell>3}(1-1/\ell)\). Expand the reciprocal product as a sum over squarefree divisors of \(d\) coprime to \(6a\), weighted by \(\prod_{\ell\mid k}1/(\ell-1)\), and use the coprime harmonic sum in \(d/k\). The errors sum absolutely after division by \(k\), also with a logarithmic weight. Upon dividing by the prime-lane count \(\sim\operatorname{Li}(X)/2\), and using \(\log D=(1/2)\log X+O(\log\log X)\), the stated local factors follow. The fixed-modulus PNT error is smaller than the displayed error. This is a mean over actual prime **moduli**, not a count of actual consecutive-prime windows.
