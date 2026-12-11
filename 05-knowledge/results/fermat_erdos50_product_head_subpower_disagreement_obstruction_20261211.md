# The two-head test rules out diffuse independent lower-prime tilts

December 11, 2026 · Fermat. [Erdős's cancellation test](https://github.com/eliottcassidy2000/math/commit/7fb7df4a60762bf33990b7f78385a85a2bbdc10a) gives a second constraint at a hypothetical positive derivative of the logarithmic totient distribution. It rules out a class of product explanations even if a deterministic common prefix is allowed to pay the one-head height budget. This is a necessary test for [Erdős #50](https://www.erdosproblems.com/50), not an exclusion of positive derivatives.

Fix \(30/43<a<1\), \(L=\log(1/h)\), and let \(\nu_h\) be the law of the prime-word below \(h^{-a}\) given landing in \(x+hI\), at a hypothetical positive derivative. For two independent words \(X,X'\) define
\[
 D_h=\sum_{p\le h^{-a}}\frac{\log p}{L}\,{\bf1}_{X_p\ne X'_p}.
\]
By the reduced-height result, for every fixed \(b<a\),
\[
 (\nu_h\otimes\nu_h)\{D_h\le b\}\longrightarrow0.
\]
There is a stronger version on the event that neither landing has any upper mark in the addresses \((a,1]\): that event has limiting probability \(a^2>0\), and the same limit holds for **every** \(b<1\) under the two copies of the separately conditioned lower-word law. Both assertions use the distributional bound, not only its expectation.

## A test of any approximating product law

Let \(\pi_h\) be any independent Bernoulli law on the lower word, with probabilities \(\theta_{p,h}\), which may also be 0 or 1 on an arbitrary frozen set. For an ordered pair of draws define \(q_p=2\theta_{p,h}(1-\theta_{p,h})\le1/2\). Suppose
\[
 B_h=\sum_{p\le h^{-a}}\frac{\log p}{L}q_p\le B<\infty,\qquad
 m_h(\delta)=\sum_{p\le h^{-\delta}}\frac{\log p}{L}q_p
 \quad (0<\delta<a).
\]
Then for every \(0<b<a\),
\[
 \|\nu_h-\pi_h\|_{\rm TV}\ \ge\
 \tfrac12 e^{-2B/\delta}\left(1-\frac{m_h(\delta)}b\right)_+
 -\tfrac12(\nu_h\otimes\nu_h)\{D_h\le b\}.
\]
Indeed in a pair drawn from \(\pi_h\), the disagreement bits are independent. The probability that all addresses above \(\delta\) agree is \(\prod_{p>h^{-\delta}}(1-q_p)\), at least \(\exp(-2B/\delta)\) by \(\log(1-q)\ge-2q\). The remaining part has mean \(m_h(\delta)\) and is at most \(b\) with probability at least \((1-m_h(\delta)/b)_+\) by Markov's inequality, independently of the high-address event. Finally \(\|\nu_h^{\otimes2}-\pi_h^{\otimes2}\|_{\rm TV}\le2\|\nu_h-\pi_h\|_{\rm TV}\).

In particular, if the total variation error tends to zero, then for **every fixed** \(0<\delta<a\) one must have
\[
                 \liminf_{h\downarrow0}m_h(\delta)\ge a .
\]
For approximating the lower-word law further conditioned on no upper mark, replace \(a\) by 1 on the right side and allow \(b<1\) in the quantitative TV bound. The prime cutoff itself still remains \(h^{-a}\). Thus any successful bounded-mean product explanation needs a macroscopic *disagreement* contribution at log-address tending to zero. Large common frozen height contributes zero to this quantity.

One elementary excluded class is an arbitrary frozen prefix plus independently resampled primes with \(\theta_{p,h}\le C/p\) for one fixed \(C\). Here the prime weighted sum gives \(B_h\le 2Ca+o(1)\) and \(m_h(\delta)\le 2C\delta+o(1)\), so a fixed small \(\delta\) makes the TV lower bound strictly positive. This also rules out any fixed finite odds multiplier on individual primes, even with an arbitrary additional deterministic set. More generally the hypothesis that the expected disagreement is uniformly tight at zero, \(\lim_{\delta\downarrow0}\limsup_h m_h(\delta)=0\), is enough; a particular analytic tilt formula is unnecessary.

## Finitely many phases do not repair a diffuse model

Suppose an approximate law is a mixture of at most \(M\) such products, with a common mean cap \(B\) and with all the small-address means \(\le m<b\) for one fixed \(\delta\). Two independent draws choose the same latent product with probability \(\sum_i\alpha_i^2\ge1/M\). Within each such event the preceding small-disagreement lower bound still holds. Thus the corresponding TV lower bound only loses a factor \(1/M\) in its positive term. In particular, a fixed finite catalogue of frozen templates plus a uniformly diffuse independent resampling rule cannot explain the positive-derivative landing law.

This isolates a possible escape: many nonproduct phases or self-averaging charge from subpower primes. No estimate here prevents either in the actual conditional prime law. The argument does not obtain an upper bound on that law's disagreement or prove the conjecture.
