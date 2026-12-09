# The three-address filter has only two upward prime families

Follow-up to the [outgoing \(4p/5\) result](rh_outgoing_4p5_knots_24_phases_20261208.md). This note supplies an explicit causal realization of the proposed repeated \(2\times2\) filter, an exact seam cancellation, and a sparse/negative-moment reformulation. The positive margin is conditional on RH; the finite verification of low zeta zeros is used only for the numerical constant.

## 1. Retain three addresses; count the actual slope jumps

Write \(b=5/4,\ L=\log b\), and use \(H=H_b\) and \(J=J_b\) from the earlier note. Apply the filter \(U(t)\mapsto (U(t)+b^{-1/2}U(t-L))/2\) twice to \(J'(t)\). Multiplying the result by \(X^2\) gives the new readout
\[
K(X)=\tfrac14H(X)+\tfrac12b^{3/2}H(X/b)+\tfrac14 b^3 H(X/b^2).
\]
There are four raw routes, two share the middle address, and the coefficients are \(1,2,1\). Thus the nominal outgoing prime families are \(p/b,\ p,\ bp\). These are **scaled prime addresses**, not three arithmetic progression classes. The filter is causal: to evaluate at \(X=p/b\) one uses only primes at most \(p\), and \(p\) itself has entered with zero weight.

At an aligned seam an entering prime term and a leaving curved segment act on the same derivative. For each prime \(p\) the complete jump ledger, with each jump divided by \(\log p\), is
\[
\begin{array}{c|rrrr}
X &p/b&p&bp& b^2p\\
[K']_p& b^{-1/2}/4 &1/4&-\sqrt b/4&-b/4.
\end{array}
\]
For example the positive entry at \(bp\) from the last channel is \(+\sqrt b/4\), but the preceding channel ends there with jump \(-\sqrt b/2\). Thus there are only **two genuinely upward families**, \(4p/5\) and \(p\), not three. The readout remains concave between their union, because the smooth pieces from each prime have nonpositive second derivative. This is an exact cancellation of the shared seam, not a discard of a small error. For a general centered stencil with weights \(a_j\), the internal jump at \(b^{j-1}p\) is \(b^{(j-1)/2}(a_j-a_{j-1})\log p\), with weights zero beyond their support. Constant weights glue adjacent box windows; alternating weights do not.

## 2. A stronger conditional margin needs only two low phases

The extra Mellin factor is \((1+b^{1/2-s})^2/4\). It has no zero for \(\Re s>1/2\), and equals one at the square bias \(s=1/2\). Thus the original Landau converse survives. On the critical line the amplitude in the old noise bound acquires the factor \(\cos^2(\gamma L/2)\). In particular the almost-antiphase first zero is now attenuated rather than nearly maximized.

Use only the first two positive ordinate centers \(14.135,\ 21.022\) with enclosing radius \(0.001\) ([zero table](https://www.lmfdb.org/zeros/zeta/)). Their combined amplitude is bounded above by \(0.003168\). One rational certificate is to bound the pair at center \(g\) by
\[
\frac{4 (|\sin x|+0.000113)(|\cos x|+0.000113)^2}{(g-0.001)^2},
\qquad x=0.22314355g/2 ,
\]
using the Taylor enclosures as in the 24-phase note. The two pairs consume more than \(0.0145188\) of \(C=\sum|\rho|^{-2}\). Ignoring the new multiplier entirely for the residual tail gives upper bound \(2.0013(0.04619142-0.0145188)\) there. Subtracting from \(\log(5/4)/3\) proves, under RH,
\[
K(X)>(0.0078-o(1))X^{3/2},
\]
so in the \(K(X)/X\) normalization this is greater than the requested \(0.003\sqrt X\) eventually. This does not establish that bound without RH.

## 3. One sparse rail suffices, and a negative-part moment is enough

Let \(\Theta\) be the supremum of zeta zero real parts. If RH fails, the Landau argument for \(K\) gives arbitrarily large negative values below \(-X^{1+\Theta-\epsilon}\), for any small \(\epsilon>0\). The old derivative bound transfers termwise at fixed scales: \(|K'(X)|\ll_\epsilon X^{\Theta+\epsilon}\) away from knots, hence for increments. Therefore intervals of length \(X^{1-3\epsilon}\) occur on which every value is at most \(-\tfrac12 X^{1+\Theta-\epsilon}\).

**Sparse test.** Fix any \(\eta>0\). On each dyadic interval of prime labels \([Y,2Y]\), divide into cells of length comparable to \(Y^\alpha\), where \(\max(17/30,1-\eta)<\alpha<1\). Use only the least prime in each cell and test only \(K(4p/5)\), the original outgoing rail. The primes exist at all large heights by [Guth–Maynard](https://arxiv.org/abs/2405.20552). There are \(O(Y^\eta)\) tests up to \(Y\). If RH fails, choose \(1-3\epsilon>\alpha\). A long negative interval from above contains a full cell, even if it crosses a dyadic boundary, so one of the retained knots fails. Thus eventual positivity on this explicit sparse single rail suffices. This is a reduction in required observations, not an estimate of the observed signs.

**Negative-part energy.** Let \(B(p)=K(p/b)/(p/b)^{3/2}\). RH is also equivalent to
\[
\sum_{p\le Y}(-B(p))_+^2=O_\nu(Y^{1+\nu})
\quad\text{for every }\nu>0 .
\]
On RH finitely many terms are nonzero. If \(\Theta>1/2\), a negative interval contains \(\gg X^{1-3\epsilon}/\log X\) knots with \((-B(p))_+\gg X^{\Theta-1/2-\epsilon}\). Its contribution is \(\gg X^{2\Theta-5\epsilon}/\log X\), violating a suitably small \(\nu>0\). This targets only the adverse sign and can be used with any positive-part bound that genuinely controls the arithmetic pair term. No such estimate sufficient for RH is obtained here.

## 4. Digit-square center and divisor cube are usable distinctions

The nine numbers in decimal **digit squaring** form one center \(1\) and the one eight-cycle \(4,16,37,58,89,145,42,20\); decimal **digit cubing** is the nine-attractor system with cycles of lengths 1, 2, and 3, as in the [archived mod-3 cycle chart](parity_dual_cube_digits_singer_13_26_20261204/README.md). The squaring statement follows by descent to at most 999 (for \(d\ge4\), \(81d<10^{d-1}\)), then one iteration to at most 243 and the finite transition table; see [El-Sedy–Siksek](https://samirsiksek.github.io/siksek.github.io/papers/happy.pdf). At the level of the nine terminal states write \(P\) for the eight-cycle shift with the center fixed. The operator \((I+P)^2/4\) has the same repeated \(1,2,1\) address pattern and cosine-squared suppression on the eight Fourier modes. The center is fixed; the alternating boundary character is erased. Unlike prime ordinates, its frequencies are exactly known and a finite verified tail suffices. Mixing these two kinds of closure would be circular.

For the [\(F=U+S\) divisor classification](chanpak_moonshine_prime_blocks_20261118/DIVISOR_GOLDBACH_BRIDGE.md), the squarefree divisor cube has a literal mixed-difference read:
\[
E_n(t)=\sum_{d\mid n}\mu(d)(n/d)^t
=e^{(\log n-\frac12\log\operatorname{rad}n)t}
  \prod_{p\mid n}2\sinh(t\log p/2).
\]
Its first derivative is \(\Lambda(n)\). On the \(p^2qr\) branch, both the first and second derivatives vanish, and the third is \(6\log p\,\log q\,\log r\). The fourth divided by four times the third is \(\log n-\frac12\log\operatorname{rad}n\); compared with \(pqr\) the difference is exactly \(\log p\), recovering the squared port if the radical is kept. Thus this branch is indeed latent in the divisor computation, but it is invisible to the **linear** von Mangoldt readout. Treating its cubes as positive prime mass would alter the arithmetic signal. The transfer is to keep the mixed coordinate before projecting, not to add extra primes.

The outstanding task is an unconditional upper bound on the negative part (or a direct sparse sign certificate) from the arithmetic, beyond the finite and conditional calculations.
