# Almost-prime targets recover the cubic menu's Tutte polynomial

This complements Euler's dimensions-of-agreement law on unrestricted integers and the [sharp bounded prime budget](https://github.com/eliottcassidy2000/math/commit/5ca404186709a43219ef19cd083f3d5253f13014). A fixed number of obstructing primes gives not a logarithmic tail but a finite-field random matrix model with an exact limiting distribution.

Take any finite menu indexed by \(E\) of binary cubic forms with noncube ratios, whose directions lie in \(V=\mathbb F_3^d\). Let \(n\le X\) range uniformly over squarefree products of exactly \(k\) distinct split primes outside the fixed exceptional set. Let \(M_k\) count pairs that represent \(n\) at every prime outside that set; the edge must remain the same. Then as \(X\to\infty\) at fixed \(k\), the entire surviving labelled set has the law obtained by intersecting \(E\) with the kernel of a uniform \(k\times d\) matrix over \(\mathbb F_3\). In particular for \(A\subseteq E\), the joint survival probability tends to \(3^{-k\,\mathrm{rank}(A)}\). This is the original edge-moment rule now iterated in an arithmetic size-ordered sample, without treating prime factorizations as independent by assumption.

## Why size ordering gives the matrix law

The projective phase of a split prime is a row up to sign. By [Kummer–Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf#page=15), an absolute prime density \(1/(2\cdot 3^d)\) goes to the zero row and \(1/3^d\) to each nonzero sign pair. The factor \(1/2\) is the total split density.

For clarity the colored almost-prime count follows by the fixed-\(k\) Landau argument. For a fixed finite multiset with \(a_j\) factors in classes of prime densities \(\rho_j\), with \(\sum_j a_j=k\), the asymptotic is
\[
 \frac{X}{\log X}(\log\log X)^{k-1}\frac{k\prod_j \rho_j^{a_j}}{\prod_j a_j!}.
\]
Indeed fix \(0<\epsilon<1/(2k)\) and remove products with at least two factors bigger than \(X^\epsilon\). Choose one such factor other than the largest and sum the PNT upper bound for the largest over the other factors. The selected factor's reciprocal sum is \(O_\epsilon(1)\), while each of the \(k-2\) remaining factors costs \(O(\log\log X)\). This is lower order for \(k\ge2\). Products with no such factors are at most \(X^{k\epsilon}\). If exactly one large factor lies in class \(j\), fix all small factors with product \(m\) and use the PNT at \(X/m\). Uniformly \(X/m\ge X^{1-(k-1)\epsilon}\). Subtracting large-factor primes at most \(X^\epsilon\) costs \(O(X^{k\epsilon})\), and replacing \(\log(X/m)\) by \(\log X\) costs a relative \(O_k(\epsilon)\). The small-factor reciprocal sum is asymptotic to \((\log\log X)^{k-1}\prod_i \rho_i^{a_i-\mathbf1_{i=j}}/(a_i-\mathbf1_{i=j})!\), since repeated primes cost a convergent prime-square reciprocal sum. Sum over \(j\) and let \(\epsilon\to0\); \(k=1\) is the prime number theorem for the classes. Dividing by the all-split count gives the multinomial law of independent rows modulo sign. All kernels and ranks are invariant under independent signs on rows.

## The count without labels still reads the Tutte polynomial

For every \(j\), the limit of \(\mathbb E\binom{M_k}{j}\) is
\[
   \sum_{|A|=j} (3^{-k})^{\mathrm{rank}(A)}.
\]
The count distributions from \(k=1,\dots,d+1\) thus determine the number of subsets of every size and rank by polynomial interpolation, and hence determine the Tutte polynomial of the represented ratio matroid. Conversely those numbers determine every limiting unlabelled count distribution through the binomial moments. The labelled law at \(k=1\) alone determines the represented matroid. These assertions include parallel directions if distinct forms with those directions are counted separately.

## The thirteen-pair example

For the full projective plane take \(d=3\). At \(k=3\) the matrix rank counts out of \(3^9\) are \(1,338,8112,11232\) for ranks \(0,1,2,3\). In general the number of rank \(h\) matrices is
\[
   \prod_{i=0}^{h-1}\frac{(3^k-3^i)(3^d-3^i)}{3^h-3^i},
\]
by choosing the image and then a surjection to it. Thus the full menu survives at least once for all targets with at most two split prime factors, but on exactly three such factors it fails on a limiting \(416/729\) of targets. The four possible counts are \(13,4,1,0\) respectively. This gives the location and frequency of the breakdown at the very next prime budget, not merely a CRT witness.
