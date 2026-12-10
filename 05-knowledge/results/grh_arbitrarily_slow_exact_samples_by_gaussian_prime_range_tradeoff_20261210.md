# An arbitrarily slowly growing number of exact GRH marks, with a wider prime range

2026-12-10. A different tradeoff from the [compact growing-ramp grid](grh_polylog_exact_grid_growing_riesz_order_20261210.md) and [Gauss's reciprocal grid](https://github.com/eliottcassidy2000/math/commit/d14d71c314785d0dbd1853cfe915c0ebdf144de6). It trades the compact endpoint \(2X\) for \(X^{1+o(1)}\) primes, and keeps a **fixed** sampling-time window and arbitrarily slowly growing number of rational observations. It is a criterion, not a proof of the needed prime bound.

Fix a modulus \(q\). Let \(T=j\log2\), \(X=2^j\), and choose any integer schedule \(M=M(j)\to\infty\) with \(M\le T^{1/3}\). Set \(b=T/M\). At the \(M+1\) times \(t_k=T+k\log2/M,\ 0\le k\le M\), read the reduced residue-class Gaussian prime data
\[
 S_a(t_k)=\sum_{\substack{p\le Y\\p\equiv a\bmod q}}\log p\left[
 e^{-(\log p-t_k-\log2)^2/(2b)}-2e^{-(\log p-t_k)^2/(2b)}
 \right],
\quad
 Y=2^{j+\lceil 50j/\lfloor\sqrt M\rfloor\rceil+10}.
\]
Replace each summand by an exact rational approximation with absolute error at most \(2^{-10j}\); dyadic precision with analytic interval bounds on \(\log\) and \(\exp\) suffices. Test the exact rational sum \(2^{-j}\sum_{a,k}S_a(t_k)^2\) using these approximated readings. With \(q\) fixed, a bound \(\exp(o(T))\) on any unbounded subsequence of centers is equivalent to GRH for the primitive conductors dividing \(q\). If an off-line zero exists, the exponential rate is twice the largest rightward excess \(\Re\rho-1/2\) in the family. Thus \(M\) can grow, for example, like any prescribed iterated logarithm. Computation still reads a substantially wider prime range than the compact ramp, and Gaussian summands require certified numerical approximation rather than a product identity.

## The Gaussian flag

For one character include all prime powers first and use the Gaussian weights without cutoff. Normalize by \(e^{-t/2}\); the common squared test factor \(2^{-j}\) differs on the observed interval by at most a constant. The Mellin weight is
\[
 \sqrt{2\pi b}\,(2^s-2)e^{b s^2/2}.
\]
The pole at 1 cancels, and at each fixed nontrivial zero the factor \((2^\rho-2)\) is nonzero. The remaining zero sum has coefficients
\[
 A_{\rho,b}=-m_\rho\sqrt{2\pi b}\,(2^\rho-2)e^{b\rho^2/2}.
\]
Moving the contour to \(\Re s=-1/4\) gives a residue at zero and an error \(O_\chi(e^{-cT+O(b)}\,\operatorname{poly}(T))\) on the sampling window: the Gaussian decays in height on the new line and \(-L'/L\) there is \(O_\chi(\log(2+|\Im s|))\). The bounded-residue term at zero is \(O_\chi(\sqrt b\,e^{-t/2})\). For each fixed zero the new coefficient has magnitude \(e^{o(T)}\) and at least \(e^{-o(T)}\), since \(b=o(T)\). Total coefficient mass is \(e^{o(T)}\), using the fixed-character zero count and the Gaussian height factor.

Truncating at \(Y\) costs \(O(e^{-cT})\) even with the trivial upper bound on integers weighted by \(\log n\): split into unit log shells, whose mass is \(O((1+v)e^v)\), and bound
\[
 \exp(v-t/2-(v-t-O(1))^2/(2b)).
\]
For \(v\ge\log Y\) the squared-distance cost starts above \(100T\) and subsequent shells decay; \(b=T/M\) is smaller than the cutoff distance by a factor tending to zero. Prime powers cost \(e^{O(b)+o(T)}=e^{o(T)}\) in normalized readings, by the same log-shell sum with \(O(e^{v/2})\) mass instead. Rounding errors summed over all primes cost at most \(Y2^{-10j}e^{-T/2}=O(e^{-cT})\). Finite omission of primes dividing \(q\) is similarly harmless.

## A finite discrete annihilator, not a window norm

Fix one target zero \(\lambda_0=\rho_0-1/2\) of positive real part \(a_0\) as near the rightmost edge as desired, and take \(R=20\sqrt M\). Outside \(|\Im\rho|\le R\) the Gaussian gives \(e^{-100T+o(T)}\) even after allowing all real zero growth, by keeping part of the Gaussian for summability. The number \(N\) of competing distinct zero locations inside the band is \(O_\chi(\sqrt M\log(2+M))<M\) eventually. Put \(\delta=\log2/M\) and define
\[
 P(w)=\prod_{\substack{\lambda\ne\lambda_0\\|\Im\lambda|\le R}}
 \frac{w-e^{\delta\lambda}}{e^{\delta\lambda_0}-e^{\delta\lambda}}
 =\sum_{k=0}^{N} c_k w^k .
\]
The \(M+1\) time sites include all required \(k\). There is no alias in the band, since \(\delta R=o(1)\), and the distinct zero locations have a fixed positive minimum distance to the fixed target. Hence each denominator is \(\gg_\chi\delta\) (with the constant also allowed to depend on the target). The coefficient \(\ell^1\) norm is bounded by \(\exp(O_{\chi,\rho_0}(N\log M))=\exp(o(T))\); the same bound controls \(P(e^{\delta\lambda})\) for every zero outside the band since its argument has bounded modulus. Pair with the sampled normalized stream using \(c_k\): all competing modes inside the band vanish, the target contributes \(A_{\rho_0,b}e^{\lambda_0 T}\), and exterior, cutoff and rounding errors remain exponentially negligible; omitted prime powers cost only \(e^{o(T)}\). Consequently some observed sample has size at least \(\exp(a_0 T-o(T))\). This annihilator is solely a proof witness, not part of the arithmetic test. Supremize over fixed target locations, without assuming that the edge is attained. On GRH all sample magnitudes are at most \(e^{o(T)}\) by the total coefficient bound. Finite Fourier transformation on the reduced residue group gives the claimed rational residue-vector criterion (or project to the rational integer-contrast basis to test one conductor).

Reducing \(M\) improves the observation count but increases the prime cutoff \(Y=X^{1+O(1/\sqrt M)}\). Thus this does not dominate the compact ramp when the prime pass or certified weight evaluation is the scarce resource. The advantage is that even a fixed interval in log time and an arbitrarily slow number of unmodulated observations suffice when that range tradeoff is allowed.
