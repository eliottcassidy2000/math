# The upper-wheel prime-restricted mean has a shifted-divisor constant

[Euler's exact divisor ledger](https://github.com/eliottcassidy2000/math/blob/7d9a065871729e6a1bbc0d1252147370ab5c250d/research/euler-gilbreath-upper-wheel-divisor-mean.md) gives a formal mean over every integer \(r\). On actual prime wheel sizes the coefficient changes: the appropriate calculation is a finite sum of shifted Titchmarsh divisor problems.

Fix \(e\ge0\) and \(\delta=1,2\). Let \(p\le X\) run over primes \(p\equiv\delta\bmod3\), let \(r=(p-\delta)/3+e\), and let \(B_e(r)\) count bad folded displacements including zero. Define
\[
 A=\prod_{\ell\text{ prime},\,\ell\ge5}\left(1+\frac1{\ell(\ell-1)}\right),\quad
 W(a)=A\prod_{\ell\mid a}\frac{(\ell-1)^2}{\ell^2-\ell+1}.
\]
Let \(S_{\delta,e}=\{s:0\le s\le2e,\ s\equiv e+\delta-1\bmod2\}\). Then the mean of \(B_e(r)\) over the indicated primes is
\[
 \left(\sum_{s\in S_{\delta,e}} W(\delta-3(e-s))\right)\log X
 +O_e(\log\log X).
\]
If the sum is empty (the case \(e=0,\delta=2\)), \(B_e(r)=1\) exactly. The signed residue count is \(2B_e(r)-1\). Examples: at \(e=1\) the leading coefficients for \(\delta=1\) and \(2\) are respectively \(A\) and \(37A/21\), not the formal parity coefficients 1 and 2. The factor \(16/21\) comes from the shift 5.

## Shifted-prime divisor mean with the division by six retained

For fixed nonzero \(a\) coprime to six, take \(n=(p-a)/6>0\) and \(p\equiv a\bmod6\). We show
\[
 \sum_{p\le X,\ p\equiv a\bmod6}\tau((p-a)/6)
 =\frac{W(a)}2 X+O_a\left(\frac{X\log\log X}{\log X}\right)
\]
(omit the finitely many \(p\le a\)). This is the classical small-divisor method for the [Titchmarsh divisor problem](https://arxiv.org/abs/1807.09569), with the fixed factor six kept inside the congruence. Apply the divisor hyperbola in \(n\) to get twice the number of divisors \(d\le\sqrt n\), minus the square correction \(O(\sqrt X)\). Terms with \((d,a)>1\) can arise only for the finitely many prime divisors of \(a\).

Put \(Y=\sqrt X/(\log X)^C\), choosing \(C\) for the ordinary maximal Bombieri–Vinogradov theorem. For \(d\le Y\), replace the count of \(p\le X,\ p\equiv a\bmod6d,\ p\ge6d^2+a\) by \(\operatorname{Li}(X)/\phi(6d)\). The error from the omitted lower cutoff is bounded even by counting integers in the progression: it is \(O(\sum_{d\le Y}(d+1))=O(Y^2)\). Bombieri–Vinogradov controls the remaining error summed over these moduli by \(O(X/\log^2 X)\). For \(Y<d\le\sqrt{(X-a)/6}\), Brun–Titchmarsh bounds the contribution by
\[
 O\left(\frac X{\log X}\sum_{Y<d\ll\sqrt X}\frac1{\phi(6d)}\right)
 =O(X\log\log X/\log X).
\]
The harmonic estimate in this interval follows from the multiplicative expansion below.

For the main term, factor
\[
 \frac1{\phi(6d)}=\frac1{2d}\prod_{\ell\mid d,\,\ell\ge5}\left(1+\frac1{\ell-1}\right).
\]
Expanding the product over squarefree divisors and summing the coprime harmonic series gives
\[
 \sum_{d\le Y,\ (d,a)=1}\frac1{\phi(6d)}
 =\frac12\frac{\phi(|a|)}{|a|}
     \prod_{\ell\ge5,\,\ell\nmid a}\left(1+\frac1{\ell(\ell-1)}\right)\log Y+O_a(1)
 =\frac{W(a)}2\log Y+O_a(1).
\]
The product-weighted logarithmic sum converges absolutely since \(\sum_\ell \log\ell/[\ell(\ell-1)]<\infty\), justifying the bounded error. The same expansion with \(a=1\) justifies the harmonic interval estimate. The hyperbola factor two, \(\operatorname{Li}(X)\sim X/\log X\), and \(\log Y=(\log X)/2+O(\log\log X)\) give the displayed prime sum.

Finally Euler's parity restriction gives \(s\in S_{\delta,e}\). Each divisor argument \((r-s)/2\) equals \((p-a)/6\) with \(a=\delta-3(e-s)\), automatically nonzero and coprime to six. Sum the fixed-shift estimates and divide by \(\pi(X;3,\delta)\sim X/(2\log X)\); the bounded periodic correction contributes \(O_e(1)\). For sufficiently large \(p\) this fixed-e prime wheel satisfies the upper-wheel hypotheses. Thus this is a prime-restricted local wheel statistic, not a proof of an actual consecutive-prime selector window.

Archive cues: [Schläfli page restrictions](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2e/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) suggest conditioning on the physical host rather than averaging formal parameters; [joined-collar critical tilt](https://github.com/eliottcassidy2000/math/blob/4b935c9dff907abe7b95547ac06a6ee07fd26872/research/gilbreath-critical-tilt-unique-discrete-wheel-switch.md) suggests separating a local prime threshold from the continuous model; [the Mondrian fixed piece-count ladder](https://github.com/eliottcassidy2000/math/blob/c19c9260e5178d199ef82169b0ed1d751acbcc0e/research/mondrian-perfect-squares-all-piece-counts-from-24.md) motivates testing both parity families before unifying their rates. These are design cues only.
