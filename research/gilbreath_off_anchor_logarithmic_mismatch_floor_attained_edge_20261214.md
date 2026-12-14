# A logarithmic floor for actual gap defects from compact prime-rank spectra

**Conditional on an attained mod-four zero supremum.** Let \(\beta\) be the supremum of the real parts of the nontrivial zeros of \(L(s,\chi_4)\). Suppose some zero attains \(\beta\). This includes mod-four RH and does not assume RH for \(\zeta\).

There are fixed \(C>1,c>0\) such that for all sufficiently large \(X\) the following hold. Put \(M=X/\log X\), \(K=X^\beta/\log X\).

* On the consecutive-prime block in \([X,CX]\), every sign template of period \(Q\le cM\) disagrees with the actual signs in at least \(cK\) positions.
* For every integer \(P\le cM/2\), that block contains a half-gap parity mismatch with shift \(P\), with both compared gaps wholly in the block.

Consequently, for each fixed \(0<\delta<1\), every \(P\le N^{1-\delta}\) has \(\gg_\delta\log N\) mismatches among the first \(N\) half-gaps. In particular this is a lower bound for defects in the actual gap bits, not just the Hamming distance of prime signs. It is conditional, unlike [the fixed power-band veto](https://github.com/eliottcassidy2000/math/blob/04a6155d578700636ddfa31c9a8b3b4f024cadb7/research/gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md), which gives an unbounded count without a rate.

## 1. Retain the finite spectral projection when sampling at primes

Let \(p_n\) be the odd primes, \(A(x)=\sum_{p\le x}\chi_4(p)\), and \(S(n)=A(p_n)\). Under the spectral assumption, [Weil's fixed-window explicit-formula argument](https://github.com/eliottcassidy2000/math/blob/013eb70123e491582fc708497c8efd88e4bd3f6e/research/weil_gilbreath_linear_mismatch_attained_rightmost_zero_20261214.md#1-a-uniformly-detectable-local-spectral-component) gives a uniform local \(L^2\) approximation by the rightmost-line modes. In detail, for fixed \(C\) and \(1\le t\le C+1\) the approximants for \(A(Xt)/K\) are
\[
F_{X,T}(t)=t^\beta\left(-{\bf1}_{\beta=1/2}-\sum_{\Re\rho=\beta,\,|\Im\rho|\le T}{X^{i\Im\rho}t^{i\Im\rho}\over\rho}\right).
\]
Zeros are counted with multiplicity. The limsup squared approximation error on this compact interval is \(o_{T\to\infty}(1)\). Indeed zero-frequency bin masses have square-summable norms, zeros strictly left of \(\beta\) go to zero after a fixed truncation, prime squares contribute the displayed constant, and ordinary partial summation replaces the weighted race by \(A\). Multiplying the normalized race by \(t^\beta\log X/\log(Xt)\) gives the displayed approximants; the extra logarithmic factor tends to one uniformly. For fixed \(T\) the approximants, including their first derivatives, are uniformly bounded in \(X\).

Transfer **these approximants**, not just the size of the race, to prime ranks. Thicken every prime \(p\in[X,CX]\) to \([p,p+H]\) for \(H=\lfloor X^{1/3}\rfloor\). At any \(x\) in such a piece, the change in \(A/K-F_{X,T}(\cdot/X)\) between \(p\) and \(x\) is \(O(H/K)+O_T(H/X)=o(1)\). By the [Brun–Titchmarsh upper bound](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED), each \(x\) is in \(O(H/\log X)\) pieces. Averaging the squared inequality over each piece gives
\[
 {1\over M}\sum_{X\le p\le CX}|A(p)/K-F_{X,T}(p/X)|^2
 \ll \int_1^{C+1}|A(Xt)/K-F_{X,T}(t)|^2dt+o_T(1).
\]
Only an upper multiplicity is needed, not an almost-all lower prime count in short intervals. The PNT gives \(p_{\lfloor Mt\rfloor}/X=t+o(1)\) uniformly on any fixed \(I\subset(1,C)\). By the derivative bound the same approximants therefore control the \(L^2(I)\) distance for
\[
f_X(t)=S(\lfloor Mt\rfloor)/K.
\]
Along any sequence \(X\to\infty\), extract a subsequence along which all \(X^{i\gamma}\) for the countably many rightmost-line frequencies converge to phases \(\omega_\gamma\). The uniform tail estimate makes \(f_X\) converge strongly in \(L^2(I)\) to the corresponding rightmost-line series \(F(t)\). This compactness retains a chosen modal coefficient rather than replacing it with the total \(L^2\) energy.

## 2. A short approximate period has only an affine macroscopic limit

Argue by contradiction along \(X\to\infty\) with a sign template of period \(Q=o(M)\) and \(E=o(K)\) exceptional signs on \([X,CX]\). On the ranks associated to \(I\), summing the template exactly and the errors absolutely gives
\[
 S(n)=m n+R(n\bmod Q)+O(E),
\]
where \(m\) is the template mean and \(R\) includes a constant intercept from the ranks before the observed interval. No estimate for that intercept or for the initial \(Q\) signs is assumed.

Compare \(S(n+D)\) and \(S(n)\) at a multiple \(D\) of \(Q\) comparable to a fixed fraction of \(M\), on an interior rank interval of length comparable to \(M\); both ranks lie in \(I\). The periodic terms cancel, so the \(L^2\) bound for \(f_X\) shows \(mM/K=O(1)\). Now \(R(n\bmod Q)/K\) has bounded normalized \(L^2\) over any full period: the fit on \(I\) bounds its total normalized \(L^2\), and \(I\) contains \(\asymp M/Q\) full repeats. Its period mean is bounded too. Subtract that mean; the zero-mean remainder converges weakly to zero on \(I\). For a Lipschitz test, replace it by a constant on each period: the error is \(O(Q/M)\) using the bounded average \(L^1\), including the two partial periods at the boundary. This applies to smooth test functions and hence to the \(L^2\) weak limit. After extracting convergent slope and mean subsequences, the strong spectral limit from §1 must be affine on \(I\).

## 3. No choice of spectral phases can make that limit affine

Choose \(I=[2,2e^L]\) and \(C>4e^L\), with \(L\) a sufficiently large *fixed* constant. Set \(t=2e^v\) and normalize the limit by \(t^{-\beta}\). An affine function becomes a linear combination of \(e^{-\beta v}\) and \(e^{(1-\beta)v}\). A rightmost-line zero instead contributes an oscillation with fixed coefficient modulus, independent of the subsequence phases. If \(\beta=1/2\), use the square constant \(-1\) as the selected mode of frequency zero; the alternating beta series gives \(L(1/2,\chi_4)>0\), so there is no central zero that could cancel it. If \(\beta>1/2\), select any rightmost zero and combine multiplicities at its frequency \(\gamma_0\). A fixed rightmost zero exists by hypothesis, and \(0<\beta<1\) by nonvanishing on the 1-line.

Take an integral-one smooth density \(w_L\) supported in \((0,L)\) scaled from a fixed density, modulate it by \(e^{-i\gamma_0v}\) and apply the differential polynomial to the density which has shifted roots \(-\beta-i\gamma_0\) and \(1-\beta-i\gamma_0\). In the transform convention of [the compact spectral filter](https://github.com/eliottcassidy2000/math/blob/8779933ad19c5c96b0cdc4d3f5f9145968ce24cc/research/gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md), this is the polynomial in \(-\partial_v\), followed by modulation. It kills both affine modes exactly. Its value at the selected shifted exponent \(0\) is nonzero. For the other spectral frequencies the multiplier contains the Fourier transform of the fixed density at \(L(\gamma-\gamma_0)\), multiplied by a fixed degree-two polynomial. The sum of their absolute contributions tends to zero as \(L\to\infty\): the zero count and smooth Fourier decay give a summable bound, and each distinct frequency tends to zero. This is uniform in all phases. Take \(L\) large enough that they cannot cancel the selected term. That contradicts the affine limit.

Thus there can be no sequence with \(Q/M\to0\) and \(E/K\to0\) simultaneously. The existence of a single \(c>0\) and threshold holding for both inequalities follows by otherwise choosing counterexamples with both ratios at most \(1/j\) and \(X_j\ge j\).

## 4. Read defects on the gap tape

If every compared pair of actual half-gap bits at shift \(P\) agrees inside the prime block, the prime signs in that block repeat at shift \(2P\): advancing by \(P\) multiplies a sign by the common product over one whole period of the gap bits. Advancing twice cancels the multiplier. This would have \(E=0\), contradicting the sign result for \(2P\le cM\). For \(P\le N^{1-\delta}\), pack disjoint intervals of ratio \(C\) between the prime at rank \(\lceil N^{1-\delta/2}\rceil\) and \(p_N\), allowing a fixed separating factor if needed. Their count is \(\gg_\delta\log N\) by the PNT, and \(P=o(M)\) uniformly on them. This provides distinct mismatches on their actual physical ranks.

**Boundary.** No such fixed-window compactness follows from an *unattained* zero supremum: the detectable frequencies might then drift. The unconditional power-window proof does not establish a logarithmic count. Nor does the conditional count bound the positive sibling heights on an arbitrary wall route. The underlying transfer is the [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) distinction: the same sampling operation preserves a finite modal projection, not just its squared mass.
