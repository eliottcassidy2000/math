# Random suffix rotation mixes the one-outlier clock through square-root many bits

December 10, 2026. This strengthens [Euler's dyadic phase-reset construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796897818192619) for [the one-outlier register](harmonic_chan_pak_one_outlier_binary_register_20261210.md). A random suffix need not be a string of zeros to make two register states coalesce. Keeping its actual bits rotates the phase difference through **every** legal odd residue, giving a contraction independent of the number of observed bits.

Normalize a backbone word to initial bit 0 and terminal bit 1. Its register obeys
\[
 (G,H,\ell)\xrightarrow{\ z\ }(2G-z,\ H+z(G-\ell),\ z),
\]
with \(G\equiv\ell\pmod2\) and \(H\) always odd; the initial state just after the leading 0 is \((2,1,0)\). Let \(k\ge2\) and \(M=2^{k-1}\), so the odd phase is \(h=(H-1)/2\bmod M\). Suppose a stretch between prescribed ends contains \(L\) independent fair bits. Uniformly under any fixed ends and any admissible incoming state, the final phase satisfies
\[
 \big\|\mathcal L(h)-\mathrm{Unif}(\mathbf Z/M)\big\|_{\rm TV}
 \le \tfrac12\sqrt{M-1}\,\rho^{\lfloor L/(k+2)\rfloor},
 \qquad
 \rho=\tfrac12+\tfrac1{2\sqrt2}<1.
\]
In particular every \(k=o(\sqrt{L})\) is allowed, and even \(k\le c\sqrt L\) works for a sufficiently small absolute \(c>0\).

## The exact rotating difference

Use blocks of \(k+2\) bits. Pair the prefixes 00 and 11, and use the same \(k\)-bit suffix \(v=(v_0,\dots,v_{k-1})\) for each. After the prefix, the difference \(G_{11}-G_{00}\) is \(-3\), the last-bit difference is 1, and the \(H\) difference is \(3G-\ell-2\). The two outputs after the suffix have the same \(G\bmod 2^k\) and the same last bit, while the final \(H\) difference is exactly
\[
 \Delta=3G-\ell-2-3N(v)-v_0,\qquad N(v)=\sum_{j=0}^{k-1}2^jv_j.
\]
Indeed at the first suffix bit the correction from the previous last bit is \(-v_0\); at successive bits the \(G\) difference doubles. Since \(G\equiv\ell\bmod 2\), \(\Delta\) is even. For each prescribed \(v_0\), write \(N=v_0+2R\). As the later suffix bits range freely, \(R\bmod M\) is uniform, and \(\Delta/2=\mathrm{constant}-3R\bmod M\) is exactly uniform. This holds regardless of the incoming \(G,\ell\).

## Why the random future does not destroy the gain

For a nontrivial Fourier character \(e^{2\pi i jh/M}\), write any remaining register calculation as this phase times a function of \(G\bmod 2^k,\ell\). Forward phase increments depend on those other coordinates, never on \(h\). Alternatively start with a bounded continuation \(f(G,\ell)\) of sup norm one. The two coalescing prefixes deliver the same factor \(f\) after the suffix. Their combined phase coefficient has modulus at most
\[
 \big|\tfrac12(1+e^{2\pi i j\Delta/(2M)})\big|.
\]
Averaged over the suffix this is at most \(1/\sqrt2\) by Cauchy–Schwarz, since \(\Delta/2\) is uniform and \(j\not\equiv0\bmod M\). Prefixes 01 and 10 account for the other half of probability and cost at most one. The block operator therefore contracts the sup norm by \(\rho\) on *every* nontrivial phase channel. Iterating backward through the blocks handles adaptive future \(G\) without an independence assumption on the increments. Fixed ends and leftover bits cost at most one. Parseval and Cauchy–Schwarz turn the individual Fourier bounds into the displayed total variation estimate.

## Two consequences and the remaining obstacle

1. Conditioning on a fixed initial and terminal quarter of the word still leaves \(L\asymp a\) random bits at length \(a\). The two ends determine the scaled macroscopic product to precision \(O(2^{-a/4}+a2^{-a})\), using the binary reversal formula from the register. Thus the odd phase through \(o(\sqrt a)\) bits is asymptotically independent of the macroscopic product readout. More concretely, the phase has the same TV bound conditionally on **any** values of both end pieces.
2. For any prescribed end pieces, if \(a\) is sufficiently large relative to \(k^2\), every legal odd residue occurs among its middle completions: the Fourier inversion error relative to the uniform point mass is at most \((M-1)\rho^{\lfloor L/(k+2)\rfloor}\). This is stronger than typical residue balance, but not exact integer realization. The one-outlier holes remain untouched near the full precision of the word.

## Stronger: linear resolution by triangular Weyl pairing

The cocycle proof above uses separated resets. The exact finite-range quadratic expression removes that cost. In a fair stretch of \(L\) bits, uniformly after all outside bits are fixed, one has **equidistribution for \(k\le (1/5-\epsilon)L\)** and **every odd residue occurs for \(k\le (1/9-\epsilon)L\)**, for every fixed \(\epsilon>0\) and all sufficiently large \(L\) (equidistribution in total variation). This remains a fixed proportional truncation, not exact realization of prescribed path totals.

From the register the phase \((H-1)/2\), as an integer polynomial in the free bits, is a linear term minus pair interactions of coefficient \(1\) at distance one and \(2^{d-2}\) at distance \(d\ge2\). The leading normalized 0 ensures the linear coefficients are integers. This follows by expanding \(G_i=2^{i-1}-\sum_{j<i}b_j2^{i-j-1}\) before bit \(i\), and adding the previous-bit correction in \(H\). Fixed outside bits only modify the linear and constant terms.

Consider one additive Fourier frequency of *effective order* \(2^r\), \(1\le r\le k-1\), so the reduced numerator is odd. Put \(d=r+1\). Interactions at larger distances vanish modulo \(2^r\); the coefficient at distance exactly \(d\) is \(2^{r-1}\). Choose disjoint pairs of free positions \((a_i,b_i=a_i+d)\), with \(a_i\) increasing. We can choose
\[
 D_r=d\left\lfloor\frac{L}{2d}\right\rfloor+\max(0,(L\bmod 2d)-d)
 \ \ge\ (L-d)/2
\]
pairs by taking two consecutive \(d\)-blocks at a time and using the last partial pair of blocks. For \(i<j\), the interaction between \(a_i\) and \(b_j\) is zero modulo \(2^r\), since their distance is greater than \(d\). Condition on all other free bits. The cross-interaction matrix is triangular with diagonal a half-turn.

Write \(x\) for the bits at the \(a_i\)'s and \(y\) for the bits at the \(b_i\)'s. Cauchy–Schwarz in \(y\), expanding the square with independent copies \(x,x'\), removes all terms involving only \(y\). The absolute square of the original characteristic function is then at most
\[
 \mathbb E_{x,x'}\prod_{j=1}^{D_r}|\cos(\pi L_j(x-x')/2^r)|,
\]
where \(L_j\) is the linear interaction at \(b_j\), including the odd reduced numerator. By another Cauchy–Schwarz this is at most the square root of the same expectation with each cosine squared. Integrate \(x_i,x_i'\) in increasing \(i\). At step \(i\) all previously integrated factors have been replaced by constants, later factors do not see \(x_i,x_i'\), and the diagonal adds a half-turn to \(L_i/2^r\) precisely when the two bits differ. Their difference has fair parity. Thus the squared cosine averages to \((\cos^2 \theta+\sin^2\theta)/2=1/2\), regardless of all later bits. The original Fourier coefficient is at most \(2^{-D_r/4}\). The bound is uniform in the conditioned bits, so it also holds after removing the conditioning.

In particular all nontrivial frequencies are bounded by \(2^{-(L-k)/8}\). Parseval gives TV at most \(2^{(k-1)/2-(L-k)/8}/2\), and pointwise Fourier inversion gives relative error to the uniform point mass at most \(2^{k-1-(L-k)/8}\). These yield the asserted \(1/5\) and \(1/9\) ranges. Conditioning on both word ends furthermore gives the same separation of macroscopic location and low dyadic phase as above, now at linear resolution in the number of still-random middle bits.
