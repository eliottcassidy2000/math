# An anchored prime-sign tape needs power-many erasures to become periodic

This extends the [localized spectral mismatch](https://github.com/eliottcassidy2000/math/blob/4717f0a752d37fe7e8097e4412296709505f6c46/research/gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md) beyond exact periodicity. The [atlas Lucas veto](https://github.com/eliottcassidy2000/abstract-structures/blob/8410eda12489c793d92ada70be8b480516d6ff90/abstract-concepts/gilbreath-three-unit-odd-failure-two-universal-lucas-witnesses.md) uses the form of a terminal defect; this result instead gives a minimum total number of individual signs a coarse periodic chart must fail to retain. The marks are at prime **ranks**, not at all integer sites.

**Theorem.** Write \(s_i=\chi_4(p_i)\) for the odd primes in order and \(\beta=\sup_{\rho}\Re\rho\) for the nontrivial zeros of \(L(s,\chi_4)\). Fix \(\delta>0,\epsilon>0\). For all sufficiently large \(N\), uniformly over integer periods \(1\le Q\le N^{1-\delta}\), every \(Q\)-periodic binary sign word differs from \((s_1,\ldots,s_N)\) in more than \(N^{\beta-\epsilon}\) positions. In particular \(N^{1/2-\epsilon}\) is an unconditional bound with no need to know \(\beta\), since \(\beta\ge1/2\). It is also a lower bound on the number of erasures needed for a periodic filling.

**Elementary transfer.** Suppose the Hamming distance to a template \(w\) is \(E\le N^{\beta-\epsilon}\); we may assume \(0<\epsilon<\beta\) and \(0<\delta<1\). Let \(m=Q^{-1}\sum_{i\le Q}w_i\) and \(S(n)=\sum_{i\le n}s_i\). Then
\[
|m|\le |S(N)|/N+(2E+2Q)/N=o(1).
\]
Here it matters that the mean can be read at the far end, even if errors have corrupted every location in the template's first period. By the fixed-character explicit formula, \(S(r)\ll_\eta (r+1)^{\beta+\eta}\) for every \(\eta>0\), using \(p_r=O(r\log(2r))\) and absorbing logarithms. For \(\beta=1\) the bound is trivial. At the first complete period,
\(Q|m|\le |S(Q)|+2E\).
For \(r=n\bmod Q\), periodicity of the *template* then gives
\[
|S(n)-mn|
 \le 2E+\left|\sum_{i\le r}w_i-mr\right|
 \le 6E+O_\eta(Q^{\beta+\eta}),\qquad n\le N.
\]
No independence, and no condition on the placement of the errors, is used.

Choose \(\eta\) sufficiently small and \(d>0\) with \(d<\min(\epsilon,\beta\delta/2)\); the last bound is \(O(N^{\beta-d})\). Pass from prime rank to \(x\le N\), and partially sum with weight \(\log p\). It follows that
\[
|\theta(x,\chi_4)-m\theta_{\rm odd}(x)|\ll N^{\beta-d}\log(2N).
\]
Choose constants \(0<u<1\), \(0<\lambda<1/2\) such that
\(1-d/(2\beta)<u(1-\lambda)<u(1+\lambda)<1\).
Put \(a=u\log N\). On \(|y-a|\le\lambda a\), the normalized weighted discrepancy \(e^{-\beta y}(\theta(e^y,\chi_4)-m\theta_{\rm odd}(e^y))\) is \(O(e^{-ca})\) for a fixed \(c>0\).

**Spectral contradiction, including an unattained supremum.** The linked filter applies to exactly this last assertion, and needs only \(m=o(1)\) and fixed \(\lambda,c>0\). For completeness, if \(\beta>1/2\), passing to \(\psi(e^y,\chi_4)-m\psi(e^y)\) costs an exponentially decaying prime-power remainder after normalization. Decrease \(c\) to absorb that and the constant/trivial-zero terms. Select a fixed zero of real part \(\beta-\tau\), with \(\tau<c/2\), ordinate \(\gamma\). Pair the normalized formula with a Gaussian of variance \(c_1a\), cut off inside \(|y-a|\le\lambda a\), multiplied by \(e^{-i\gamma(y-a)}\). Apply a fixed polynomial in minus differentiation to the Gaussian before modulation: its roots are the shifted zeta pole and all nearby shifted zeros except the selected complex value. Pick \(c_1\) small enough that the cutoff tail, with weight \(e^{|y-a|}\) and any fixed number of derivatives, is \(O(e^{-4a})\). Then choose the fixed frequency cutoff large enough that the Gaussian controls the entire remaining zero tail, including auxiliary zeta zeros to the right of \(\beta\); repeated integration by parts controls the cutoff error against the usual zero count. The test has bounded \(L^1\) norm, kills each named unwanted mode exactly and reads the selected one with magnitude \(\gg e^{-\tau a}\). At a coincident zeta zero its coefficient remains nonzero since the zeta term is multiplied by \(m=o(1)\). This contradicts \(O(e^{-ca})\). If \(\beta=1/2\), use zero frequency and retain the square-removal term \(-1+m+o(1)\); the same test reads this constant and kills both formulas' nearby zeros and the zeta pole. Neither function has a zero at the real point \(1/2\) (alternating beta and eta series). This completes both cases.

**Physical chart interpretation.** In each column of the rank-modulo-\(Q\) chart, let \(n_+,n_-\) count its two signs. The least number of erasures is exactly \(\sum\min(n_+,n_-)\): keep one majority sign per column. A discordant column has at least one pair of consecutive chart entries that disagree, so
\[
\#\{i\le N-Q:s_i\ne s_{i+Q}\} >
N^{\beta-\epsilon}/\lceil N/Q\rceil.
\]
This latter bound is useful, for example, at \(Q\asymp N^\theta\) with \(\theta>1-\beta\). An exact periodic half-gap bit chart of period \(P\) gives a periodic sign chart of period \(2P\); accepting individual **sign** erasures does not repair it before the displayed budget. Individual gap-bit edits are different: one edited gap may flip a long sign interval, so the Hamming theorem alone is not a lower bound for repairing gap bits, nor does it exclude a terminal collar accompanied by an unrestricted sign edit pattern. No numerical cutoff or full Gilbreath proof follows.

Replay: the accompanying exhaustive finite checker verifies the two rank-transfer inequalities and the discordant-column versus adjacent-shift inequality; it is not a proof of the analytic step.
