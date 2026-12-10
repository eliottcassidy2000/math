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

## Strongest proportions: half for mixing, a third for every phase

Combine [Gauss's shared-middle Fourier windows](https://github.com/eliottcassidy2000/math/commit/53b87cac898fa0103a81f9eca740000765d02cb3) with the small-frequency triangular bound. **With \(L\) fair bits between arbitrary fixed ends, the odd \(k\)-bit phase is exponentially close to uniform if \(k\le(1/2-\epsilon)L\); each phase occurs and has relative probability \(1+O_\epsilon(e^{-c_\epsilon L})\) if \(k\le(1/3-\epsilon)L\).** These fractions are sufficient, not proved optimal.

For an effective character of order \(2^r\), \(r\ge 2\), put \(h=r+1\), \(D=2^{r-1}\). Choose \(b\) adjacent full blocks of length \(h\), then one terminal block of length \(s+2\) where \(1\le s\le r-1\). Condition on the first and last bit of each block and all bits outside the blocks. No non-neighbor block interaction survives: the intervening full block has length \(r+1\). For adjacent blocks the interior coefficient at indices \(u,v\) (zero-based from the left boundary of each) is
\[
 2^{h+v-u-2}=2\left(2^{h-2-u}\right)\left(2^{v-1}\right).
\]
The right and left full-block readings are respectively forward and reverse binary words ranging over \(\mathbb Z/D\). The terminal reading ranges over \(K=2^s\) distinct residues of \(\mathbb Z/D\). All within-block terms and fixed bits act as unit-modulus diagonal factors.

Each full-to-full neighbor pairing is a normalized Fourier transform on \(D\) points, up to permutations including reversal and the odd character multiplier. In normalized \(L^2\) its norm is \(D^{-1/2}\). More generally the last full-to-partial step sends \(f\) on the \(K\) terminal suffixes to
\[
 u\longmapsto \frac1K\sum_{v=0}^{K-1} f(v)\exp(2\pi i t u v/D),\qquad (t,2)=1.
\]
Orthogonality on the full \(D\) domain gives exactly \(K^{-1/2}\) for its operator norm. Starting from a unit-modulus terminal vector, compose these transforms and the unitary diagonal factors and finish with a normalized inner product. The resulting bound is
\[
 |\widehat\mu(\chi)|\le D^{-(b-1)/2} K^{-1/2}.
\]
Neither the forward and reversed readings nor the coefficient phases of an interior block are assumed independent. Average over the conditioned bits after taking absolute values.

For \(r\le L/12\), the preceding triangular-pair bound already gives an exponentially small sum of the **absolute** Fourier coefficients over that effective order: \(2^{r-1-(L-r-1)/8}\ll e^{-cL}\). For \(r>L/12\) and \(r\le(1/2-\epsilon)L\), take \(b=2\) and \(s=\min(r-1,L-2h-2)\gg_\epsilon L\). The sum of squares across the \(D\) frequencies of that order is at most \(1/K\). Sum over effective orders and use Parseval. For the pointwise assertion take \(b=3\) and \(s=\min(r-1,L-3h-2)\gg_\epsilon L\) when \(r\le(1/3-\epsilon)L\); the sum of absolute coefficients over that effective order is at most \(K^{-1/2}\). Fourier inversion gives the claimed relative probability bound.

Allowing the last Fourier block to be short is what improves both proportions: it need only pay down the remaining error after the preceding blocks, not enumerate an entire additional \(D\)-state word. This still does not solve the integer-address problem at full \(k\) comparable to the whole backbone length.

## Short-interval joint counts and a distinct-value bound

Use [Euler's short-interval argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796898063167899) with the stronger pointwise threshold. If \(0<\lambda<1/2\), \(Y^{1-\lambda}\le\Delta\le Y\), and
\[
 k\le ((1-2\lambda)/3-\epsilon)\log_2Y,
\]
then every odd residue class modulo \(2^k\) has \((2\log 2+o(1))\Delta/2^k\) normalized one-outlier **presentations** in \([Y,Y+\Delta]\), uniformly in the class and interval.

For clarity, only \(O(1)\) word lengths \(a=\log_2Y+O(1)\) contribute, since a normalized length-\(a\) word has \(2^{a-2}\le H\le 2^a\). Pin the first and last \(t=\lceil\lambda\log_2Y+2\log_2\log Y\rceil\) bits; the reversal-product estimate confines the whole resulting bin to an interval of length \(O(Y2^{-t}+a)=o(\Delta)\). Inside bins use the pointwise phase theorem on \(L=a-2t\) free bits. The bins crossing either endpoint lie in two bands of total length \(o(\Delta)\); the known presentation counting law \((\log 2)\,\mathrm{length}+O(\sqrt Y)\) makes their total contribution \(o(\Delta)\), and its contribution to any one residue is \(o(\Delta/2^k)\) by the same uniform conditional phase bound. The counting law on the whole interval now gives the stated constant.

A distinct-value lower bound follows without an injectivity assumption. For a given length \(a\), fix the first \(m=\lceil a/2\rceil\) bits. They fix \(N\bmod 2^m\), where \(N=\sum_i b_i2^{i-1}\), and fix \(R\) up to \(O(2^{-m})\), where \(R=\sum_i b_i2^{-i}\le1/2\) is the reversed fraction. On this fiber
\[
 H=N(1-R_0)+O(2^{a-m}+a),\qquad 1-R_0\ge1/2,
\]
where \(R_0\) is the fixed prefix fraction. Distinct choices of remaining bits give values of \(N\) at mutual distance at least \(2^m\). Thus any exact H has \(O(1)\) representatives per prefix and \(O(2^{a/2})\) overall at that length. Summing the \(O(1)\) lengths gives \(O(\sqrt Y)\) multiplicity in the score interval. In particular every tested odd class contains at least
\[
 c\,\Delta/(2^k\sqrt Y)
\]
**distinct** scores, as well as at least one regardless of this lower bound. This separates occupancy of each phase from the unresolved exact coverage within it.
